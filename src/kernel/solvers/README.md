# Integration and mechanical results

## Simple solver and joint-space initialization

The `assemble` method of any [nonlinear solver](#nonlinear-solvers) builds
a planar model and consistent physical state from a revolute- and
prismatic-joint assembly:

```fortran
type(linkage_newton_solver) :: solver

call solver%assemble(assembly, model, guesses, joint_ids, angles, &
    speeds, q, v, status, time=t0)
if (status /= SOLVE_SUCCESS) error stop "initialization failed"
call solve_linkage(model, times, q, v, history, result)
if (result%code /= SOLVE_SUCCESS) then
    print *, result%code, result%backend_code
    error stop "solve failed"
end if
```

`guesses` supplies one relative angle in radians or signed slider displacement
per joint, in assembly
order. It seeds a spanning-tree pose; the initial estimate selects the
branch of a closed loop. `joint_ids`, `angles`, and `speeds` specify
joint coordinates and rates. For a grounded model with independent constraint
rows, normally supply the number of body coordinates minus the number of
constraints, including prescribed-motion rows. Angles use the same directed attachment-frame
convention as `history%joint_angle`. Prismatic coordinates measure B's
displacement along A's local z axis. The initial time defaults to zero
and must match the first solver output time when drives are present.
The initializer solves closure and velocity constraints, including
prescribed-motion rates. It returns unallocated `q` and `v` on failure;
`SOLVE_INVALID_INPUT`, `SOLVE_DISCONNECTED`, `SOLVE_SINGULAR`,
`SOLVE_NO_CONVERGENCE`, and `SOLVE_STOPPED` distinguish failures;
`SOLVE_INCONSISTENT` reports incompatible velocity requirements. It does not choose between assembly
branches. Redundant model constraints can still prevent integration.
As with `planar_mechanism%initialize`, incompatible planar geometry
terminates with an error. See the
[Watt example](../../examples/watt_linkage.f90).

### Spatial and floating initialization

Passing a `spatial_mechanism` to `assemble` accepts all seven joint kinds. Pack one guess for
each scalar coordinate in joint order, using the
[joint motion conventions](../kernel/README.md#joint-conventions); a fixed
joint contributes none. The `coordinates` array selects one-based **scalar
indices into that packed list**, not joint IDs. For example, a cylindrical
joint followed by a spherical joint has coordinates `[rz, z, rz, ry, rx]`.
`values` and `speeds` give the selected coordinates and their time derivatives.
For multi-axis rotations these are Euler-coordinate rates, **not** angular
velocity components.

The following complete example initializes a floating two-body linkage:

```fortran
program floating_linkage
    use iso_fortran_env, only : real64
    use linkage
    implicit none
    type(rigid_body) :: bodies(2)
    type(mechanism) :: assembly
    type(spatial_mechanism) :: model
    type(floating_base_state) :: base(1)
    type(linkage_results) :: history
    type(linkage_solve_status) :: result
    type(linkage_newton_solver) :: solver
    real(real64), allocatable :: q(:), v(:)
    integer :: status

    bodies(1)%frames = [rigid_pose([1.0d0,0.0d0,0.0d0])]
    bodies(2)%frames = [rigid_pose([-1.0d0,0.0d0,0.0d0])]
    call assembly%initialize(bodies, [joint(cylindrical_joint,1,2)], &
        [rigid_pose ::], [0.0d0,0.0d0,0.0d0])
    base(1)%body = 1
    base(1)%pose = rigid_pose([1.0d0,2.0d0,3.0d0], &
        quaternion(0.3d0,[0.0d0,1.0d0,0.0d0]))
    base(1)%linear_velocity = [0.2d0,-0.1d0,0.3d0]
    base(1)%angular_velocity = [0.1d0,0.2d0,-0.3d0]
    ! Cylindrical coordinates: rotation about z, translation along z.
    call solver%assemble(assembly, model, [0.3d0,0.25d0], &
        [1,2], [0.3d0,0.25d0], [0.4d0,0.1d0], q, v, status, bases=base)
    if (status /= SOLVE_SUCCESS) error stop "initialization failed"
    call solve_linkage(model, [0.0d0,0.01d0,0.02d0], q, v, history, result)
    if (result%code /= SOLVE_SUCCESS) error stop "solve failed"
    print *, history%body_position(2)
end program
```

The optional `bases` argument is also available for planar assembly.
Supply exactly one `floating_base_state` per component disconnected from
ground by joints. Its `body` identifies a body in that component; `pose`
is the **body-origin** pose in world coordinates, `linear_velocity` is the
world velocity of that origin, and `angular_velocity` is the world angular
velocity. The initializer converts these to mass-center coordinates and,
for spatial models, quaternion rates. For planar models the base must lie
in the xy plane with rotation and angular velocity about world +z.
Bases select the initial state; they do not anchor the bodies during the
subsequent simulation. Multiple disconnected components need separate bases.

With $B$ floating bases, normally provide $n-m-3B$ independent planar
coordinates or $n-m-6B$ independent spatial coordinates, where $n$ and $m$
are the analysis model's coordinate and constraint counts. This count assumes
that model, base, and selected-coordinate equations are independent. If, for
example, a prescribed linear motion constrains a base degree of freedom, more
joint coordinates may be needed. The combined equations must determine every
body coordinate, and redundant equations must have compatible values and rates.
Incompatible positions may report `SOLVE_NO_CONVERGENCE`; incompatible
rates report `SOLVE_INCONSISTENT`. Initializing a jointless planar body is
supported, but the current GGL solvers require at least one constraint; use a
spatial model to integrate a free body.

The guesses on the spanning forest select the assembly branch; guesses on
closing edges are not used to form that seed. Selected coordinates may
nevertheless belong to closing joints. Spatial rotational values are
compared modulo $2\pi$. For a spherical joint, the guess also selects the
intrinsic z-y-x Euler branch; a pitch of ±π/2 is singular. The initializer
reports `SOLVE_SINGULAR` for a singular coordinate chart or solve and
`SOLVE_DISCONNECTED` for a component without a base. Joint-coordinate and
constraint Jacobians are analytic. Position convergence uses the absolute
`solver%tolerance` (default `1e-11`), so choose consistent units and check
residuals for the application.

`solve_linkage` accepts a planar or spatial analysis model and physical
`q`, `v` vectors. It returns `linkage_results` on success and an empty
history on failure. Inspect `result%code` and `result%backend_code` for
the underlying DIFFEQ or variational error. Codes are `SOLVE_SUCCESS`,
`SOLVE_INVALID_INPUT`, `SOLVE_INCONSISTENT`,
`SOLVE_INITIALIZATION_FAILED`, and `SOLVE_INTEGRATION_FAILED`; a zero
backend code means no more specific backend error was returned. The default BDF method uses
absolute and relative tolerances of `1e-9`, configurable with the
`absolute_tolerance` and `relative_tolerance` arguments; it checks initial
position and velocity residuals against an absolute `1e-9`. Select
`method=LINKAGE_METHOD_VARIATIONAL` and optionally `substeps=` for fixed-step
integration; its output times must be uniformly spaced. Both methods return
exactly the requested samples, including for a two-point grid. They require
consistent initial states and independent constraints. For detailed tuning
and partial solver histories, use the advanced interfaces below.

## Planar dynamics

`configure_planar_dae` connects a `planar_mechanism` to diffeq's
`ggl_container`. This is a stabilized index-1 formulation for
holonomic constraints, with state `[q, v, lambda, mu]`. Each revolute or
prismatic joint contributes two constraints. Constraints must be independent
and the supplied initial `q` and `v` must satisfy position and velocity constraints.
Multipliers must be initialized before integration. Stabilization does not
project output onto the constraint manifold.

For a prismatic joint, the local z axes of both attachment frames lie in the
xy plane and their orientations must be made coincident by a rotation about
world z. Rotate the frames' local z onto the desired sliding axis (for
example, `quaternion(pi/2, [0.0d0,1.0d0,0.0d0])` for world x when the
body angle is zero). If $p_A$ and $p_B$ are world attachment positions and
$n_A$ is the in-plane normal to A's sliding axis, the two constraints are
$n_A^\mathsf{T}(p_B-p_A)=0$ and zero relative attachment-frame rotation.
The axis follows body A, including when both bodies move. The angular
residual uses the principal relative rotation; it is discontinuous at a
half turn away from the closed configuration.

The [slider-crank example](../../../examples/planar_slider_crank.f90) builds
three revolute joints and one prismatic joint. Direct planar initialization
also accepts `planar_prismatic_joint(body_a, body_b, point_a, point_b,
orientation_a, orientation_b)` in an array of the existing
`planar_revolute_joint` type.

Continuing the four-bar example in [kernel](../kernel/README.md), add these
declarations alongside the earlier `use` and declaration statements:

```fortran
use diffeq, only : bdf, ggl_container, ode_results, ode_callback_error
type(ggl_container) :: dae
type(bdf) :: integrator
type(ode_results) :: results
type(ode_callback_error) :: err
real(real64) :: state(34)
```

Then use a consistent initial configuration and velocity:

```fortran
q = [0.0d0, 0.5d0, pi/2.0d0, 1.0d0, 1.0d0, 0.0d0, &
    2.0d0, 0.5d0, pi/2.0d0]
state = 0.0d0
state(1:9) = q
state(10:18) = [-0.1d0, 0.0d0, 0.2d0, -0.2d0, 0.0d0, 0.0d0, &
    -0.1d0, 0.0d0, 0.2d0]
call configure_planar_dae(model, dae)
call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
if (err%error_flag /= 0) error stop "multiplier initialization failed"
if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-10, &
    args=model)) error stop "inconsistent initial conditions"
call integrator%set_absolute_tolerance(1.0d-9)
call integrator%set_relative_tolerance(1.0d-9)
call integrator%solve(dae, [0.0d0, 0.05d0, 0.1d0], state, &
    args=model, err=err)
if (err%error_flag /= 0) error stop "integration failed"
results = integrator%get_ode_results()
print *, results%count(), results%statistics%successful_steps
```

The model must remain unchanged and be passed as `args` on every call.
`configure_planar_dae` resets prior container settings. Use a diffeq integrator
that supports singular mass matrices, such as BDF. `ode_results` also exposes
solution points and rejected-step, evaluation, and factorization statistics.
Inspect solver status and verify constraint drift for the intended application.
The adapter supplies analytic constraint derivatives; diffeq's GGL container
does not accept its AD force callbacks and uses finite differences for the
augmented Jacobian unless a complete Jacobian is supplied.

## Spatial dynamics

`configure_spatial_dae` uses the same GGL interface with a state-dependent
mass matrix. For $B$ moving bodies, $C$ joint rows and $P$ prescribed-motion
rows (`model%motion_count()`), $n = 7B$ and $m = C+B+P$. The state is
`[q(n), v(n), lambda(m), mu(m)]`. In `q`, each
body contributes `[x_cm,y_cm,z_cm,w,x,y,z]`; in `v`, it contributes world
linear velocity and four quaternion rates. Use unit initial quaternions.
`quaternion_rate(p, omega)` takes **world** angular velocity and produces
a rate tangent to the normalized quaternion. `angular_velocity(p, rate)`
performs the reverse conversion.

This example has a one-kilogram body with identity central inertia and a
spherical pivot at the origin. The mass center is one meter from the pivot.
Gravity is 6.4 m/s² downward. The chosen speed and zero spin about the rod
give steady precession at 2 rad/s. The pivot does not drive the body.

```fortran
program conical_pendulum
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : bdf, ggl_container, ode_callback_error
    implicit none
    type(rigid_body) :: body(1)
    type(mechanism) :: assembly
    type(spatial_mechanism) :: model
    type(ggl_container) :: dae
    type(bdf) :: solver
    type(ode_callback_error) :: err
    type(linkage_results) :: history
    type(joint_reaction) :: support
    type(quaternion) :: p
    real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]
    real(real64) :: center(3), omega(3)
    real(real64), allocatable, dimension(:) :: state
    real(real64), allocatable, dimension(:,:) :: pose

    center = [0.6d0, 0.0d0, -0.8d0]
    p = quaternion([1.0d0, 0.0d0, 0.0d0, 0.0d0])
    body(1)%frames = [rigid_pose(-center)]
    call assembly%initialize( &
        body, &
        [joint(spherical_joint, 0, 1)], &
        [rigid_pose()], &
        -6.4d0*z &
    )
    call model%initialize(assembly)
    call configure_spatial_dae(model, dae)
    allocate(state(dae%get_state_count()))
    state = 0.0d0
    state(1:7) = [center, p%to_array()]
    omega = 2.0d0*z + 1.6d0*center
    state(8:10) = [0.0d0, 1.2d0, 0.0d0]
    state(11:14) = quaternion_rate(p, omega)
    call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
    if (err%error_flag /= 0) error stop "multiplier initialization failed"
    if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-10, &
        args=model)) error stop "inconsistent initial conditions"
    call solver%set_absolute_tolerance(1.0d-9)
    call solver%set_relative_tolerance(1.0d-9)
    call solver%solve(dae, [0.0d0, 0.05d0, 0.1d0], state, &
        args=model, err=err)
    if (err%error_flag /= 0) error stop "integration failed"
    call history%initialize(model, solver%get_ode_results())
    pose = history%body_position(1)
    support = history%joint_reaction(1, 1, on_a=.true.)
    print *, pose(3,1:3)
    print *, support%force
end program
```

At 0.1 s the mass center should be near `(0.58804, 0.11920, -0.80000)` m.
The initial force **on ground** is `(2.4, 0, -6.4)` N. The horizontal
component supplies the opposite of the body's centripetal force.

The spatial adapter assembles [all seven joint types](../dynamics/README.md#spatial-equations).
It requires consistent initial positions and tangent velocities, not just
correct array sizes. Initializing multipliers does not assemble a mechanism
or project inconsistent inputs. Use
[joint-space initialization](#spatial-and-floating-initialization) to
construct a consistent state. Constraint rows must be independent: a planar
four-bar represented with four full spatial hinges has redundant rows.
Use the planar reduction for that case; redundant constraint resolution
is not implemented.

## Nonlinear solvers

Assembly, closure and variational steps all solve their equations through
a `nonlinear_solver`. Each supplied type uses analytic Jacobians.

| Type | Method | When to use it |
| --- | --- | --- |
| `linkage_newton_solver` | Newton with line search (`use_line_search`) | The general choice. Uses Levenberg-Marquardt if there are more equations than unknowns. |
| `linkage_full_newton_solver` | Undamped Newton using equation structure | Good starting estimates, such as variational steps. |
| `linkage_least_squares_solver` | Levenberg-Marquardt | Redundant or nearly singular systems. |
| `linkage_continuation_solver` | Newton homotopy path following | Poor estimates or near-singular configurations. |

`solve` closes a planar or spatial model for the listed coordinates, and
`assemble` builds a consistent state as described above. Success requires
the largest absolute equation value to be at most `tolerance`; a stalled
iteration is not success. `q` changes only on success.

Continuation accepts `pseudo_arclength`, `initial_step` and `minimum_step`.
It does not guarantee which branch is followed through a singularity. With
more equations than unknowns it falls back to Levenberg-Marquardt.

Assign `monitor` to observe each iteration and set `stop` to abandon a solve
with `SOLVE_STOPPED`:

```fortran
subroutine report(iteration, x, residual_norm, stop, lambda)
    integer, intent(in) :: iteration
    real(real64), intent(in), dimension(:) :: x
    real(real64), intent(in) :: residual_norm
    logical, intent(inout) :: stop
    real(real64), intent(in), optional :: lambda

    print *, iteration, residual_norm
end subroutine
```

```fortran
solver%monitor => report
```

To write a custom solver, extend `nonlinear_solver` and implement
`iterate(this, x, status)`. Inside it use `equation_count`, `residual`,
`jacobian`, `solve_linear` and `report_progress`, and respect `tolerance`
and `max_iterations`. The base type validates inputs and verifies the
returned residual.

### Convergence information

After `solve` or `assemble`, `get_behavior` returns nonlin's
`iteration_behavior`: iteration, function and Jacobian counts, and the
convergence flags. `converge_on_fcn` and `stopped_by_monitor` agree with the
returned status. Set `record_history` to keep per-iteration residuals:

```fortran
type(iteration_behavior) :: info
type(convergence_history) :: history

solver%record_history = .true.
call solver%solve(model, q, free, status)
info = solver%get_behavior()
history = info%get_convergence_history()
print *, info%iter_count, info%converge_on_chng, history%log_residual
```

History values are base-10 logarithms. Step and gradient norms are NaN where
the method does not supply them. Custom solvers get counts and history from
the operations above; one that delegates to another library may call
`set_behavior` instead. `variational_integrator%get_behavior` describes the
stage solve which failed, and is zero if none did.

## Constraint diagnostics

`constraint_analysis` helps check a design or find a model construction error.
It takes the constraint Jacobian of a planar or spatial model at one
configuration and reports its rank. No solver runs it automatically.

```fortran
type(constraint_analysis) :: analysis
type(constraint_row), allocatable :: involved(:)
integer :: i

call analysis%evaluate(model, q, status)
print *, analysis%rank(), analysis%mobility(), analysis%redundancy()
involved = analysis%dependent_rows()
do i = 1, size(involved)
    print *, involved(i)%describe()
end do
```

| Query | Meaning |
| --- | --- |
| `mobility` | Coordinates the constraints leave undetermined: instantaneous degrees of freedom |
| `redundancy` | Equations in excess of the rank |
| `motion_modes` | Basis of the permitted coordinate rates |
| `dependency_modes` | Row combinations which cancel; the matching joint reactions aren't unique |
| `dependent_rows` | Joints, motions and norms taking part in a dependency |
| `condition_ratio`, `singular_values` | Closeness to a singularity |
| `rows`, `jacobian`, `residuals` | The source of each row, its derivatives and its error |

- Prescribed motions count as constraints, so a fully driven mechanism has
  zero mobility.
- Pass `free` to analyze only those coordinate columns. Zero mobility then
  means the held coordinates determine the free ones.
- Lengths are divided by `length_scale` (chosen from the model when zero) and
  rotations measured in radians, so results don't depend on units. Singular
  values at or below `tolerance` times the largest count as zero.
- The rank is first order. At a singular pose, `mobility` can exceed the number
  of finite motions.
- Check `residuals` first: the rank of an unassembled configuration may differ
  from that of the assembled mechanism.

A planar loop modeled spatially with revolute joints is a common source of
redundancy: a four-bar linkage has mobility one and redundancy three.

To examine a failed solve or assembly, ask the solver for the coordinates it
reached. The model returned by `assemble` can be analyzed with them.

```fortran
real(real64), allocatable :: estimate(:)

call solver%solve(model, q, free, status)  ! q is unchanged on failure
call solver%get_last_estimate(estimate)
if (allocated(estimate)) call analysis%evaluate(model, estimate, status)
```

`estimate` is unallocated when nothing was attempted, such as after invalid
input. It isn't kept for variational step equations.

## Sparse BDF

Use `configure_sparse_bdf` instead of `configure_planar_dae` or
`configure_spatial_dae` to opt into a graph-colored Jacobian and custom
direct Newton solver. The integrator is still DIFFEQ's adaptive `bdf`.
For example, with a compiled `model`, consistent `q`, `v` and an output
grid `times`:

```fortran
use iso_fortran_env, only : real64
use linkage, only : sparse_linkage_dae, configure_sparse_bdf
use diffeq, only : bdf, ode_callback_error, ode_results
type(sparse_linkage_dae) :: dae
type(bdf) :: solver
type(ode_callback_error) :: err
type(ode_results) :: raw
real(real64), allocatable :: state(:)

call configure_sparse_bdf(model, dae, solver)
allocate(state(dae%get_state_count()), source=0.0d0)
state(:2*size(q)) = [q,v]
call dae%initialize_multipliers(times(1), state, args=model, err=err)
if (err%error_flag /= 0) error stop "Initial load recovery failed"
if (.not.dae%validate_initial_conditions(times(1), state, 1.0d-10, &
    args=model)) error stop "Inconsistent initial conditions"
call solver%set_absolute_tolerance(1.0d-7)
call solver%set_relative_tolerance(1.0d-7)
call solver%solve(dae, times, state, args=model, err=err)
if (err%error_flag /= 0) error stop "Sparse BDF failed"
raw = solver%get_ode_results()
```

Keep the same unmodified model as `args`. Reconfigure both objects if
the model changes. `raw` retains the usual `[q,v,lambda,mu]` ordering and
works with `linkage_results` without any permutation by the caller.

The adapter colors columns of the **complete** stabilized GGL right-hand
side. Columns with disjoint affected rows share a central difference pair.
The pattern includes force elements, prescribed constraints and the
neighboring accelerations entering each constraint. Callback evaluations
must be repeatable at perturbed states. Internal differences are not
individual integrator steps. DIFFEQ assembles the augmented CSR mass,
including the changing quaternion inertia in spatial models.

DIFFEQ passes $cM-J$ to the custom solver. It interleaves body coordinates
and rates, then the paired multipliers, in graph order. Each new matrix
gets pivoted band LU when $3w+1 < N$ for its actual half-bandwidth $w$
and augmented order $N$; otherwise it gets dense LU. Repeated solves use
the retained factors and check the true residual in original order.
Wide graphs can still pay for many RHS evaluations even with dense LU.
Graph setup and the physical GGL calculations still use dense arrays.
Compare against standard dense BDF for small or highly connected systems.

This adapter targets BDF, **not Rosenbrock**. DIFFEQ 3.7.0 sparse
Rosenbrock requires constant mass and has no rank-revealing QR fallback.
Use the standard dense adapter for spatial Rosenbrock.

## Prescribed motion

Assign a `motion_constraint`'s `profile` to a function returning
`[position, speed, acceleration]`
at time $t$. Each profile adds one row $g = x(q) - \operatorname{target}(t)$ after the
joint and any quaternion norm rows, in motion input order. DIFFEQ uses the
negative target speed and acceleration as the partial time derivatives.
Choose initial conditions satisfying $g = 0$ and $Gv + g_t = 0$.
The planar configuration solver accepts `t=` (default zero); it solves
positions only. A spatial angle target can cross the principal angle cut:
the residual compares the nearest equivalent rotation. Keep initial guesses
close to the intended branch and prescribed frame separations positive.
Set `drive%joint_id` to a prismatic joint to prescribe its signed translation;
unlike frame separation, this coordinate may be zero or negative.

This rotor has unit inertia, no gravity, and a 3 N·m/rad spring in parallel
with a prescribed drive. At time zero its angle is 1 rad and its speed is
1 rad/s. To accelerate at 2 rad/s² while opposing 3 N·m of spring torque,
the actuator must initially deliver 5 N·m.

```fortran
program driven_rotor
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : ggl_container, kennedy_carpenter_4, ode_callback_error
    implicit none
    type(mechanism) :: assembly
    type(rigid_body) :: body(1)
    type(force_element) :: e(1)
    type(motion_constraint) :: drive(1)
    type(planar_mechanism) :: model
    type(ggl_container) :: dae
    type(kennedy_carpenter_4) :: solver
    type(ode_callback_error) :: err
    type(linkage_results) :: history
    real(real64), allocatable :: state(:)

    body(1)%frames = [rigid_pose()]
    e(1) = force_element(hinge=1, law=linear_spring(stiffness=3.0d0))
    drive(1)%hinge = 1
    drive(1)%profile => profile
    call assembly%initialize(body, [joint(revolute_joint,0,1)], &
        [rigid_pose()], [0.0d0,0.0d0,0.0d0], e, drive)
    call model%initialize(assembly)
    call configure_planar_dae(model, dae)
    allocate(state(dae%get_state_count()))
    state = 0.0d0
    state(3) = 1.0d0
    state(6) = 1.0d0
    call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
    if (err%error_flag /= 0) error stop "multiplier initialization failed"
    if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-9, &
        args=model)) error stop "inconsistent drive"
    call solver%set_maximum_step_size(0.005d0)
    call solver%solve(dae, [0.0d0,0.05d0,0.1d0], state, args=model, err=err)
    if (err%error_flag /= 0) error stop "integration failed"
    call history%initialize(model, solver%get_ode_results())
    print *, history%element_effort(2)
contains
    function profile(t) result(target)
        real(real64), intent(in) :: t
        real(real64) :: target(3)
        target = [1.0d0+t+t*t, 1.0d0+2.0d0*t, 2.0d0]
    end function
end program
```

The actuator effort is $-\lambda$ for its row, not the kinematic multiplier
`mu` or a bearing reaction. For a linear actuator, replace the hinge mount
with two [frame indices](../kernel/README.md#element-mounts) and supply a
length profile. Do not prescribe a coordinate already fixed by other rows.
Motion callbacks have the same [lifetime requirements](../dynamics/README.md#force-elements)
as motor commands.

## Fixed-step variational integration

Use `variational_integrator` with the same `planar_mechanism` or
`spatial_mechanism` as the DAE adapters. Pass the model directly; no DAE
setup or multiplier initialization is needed. The solver accepts `[q,v]`
or a full `[q,v,lambda,mu]` state. It recomputes the multiplier blocks and
does not modify the input. Positions and velocities must already satisfy
the joint, quaternion and prescribed-motion constraints.

The [pendulum comparison](../../examples/solver_comparison.f90) runs BDF
and the variational integrator on one model. Its
[results discussion](../../README.md#constraint-drift-and-phase-drift)
compares pin constraint residuals with the timing of successive swings.

This example releases a unit-inertia rotor from one radian with a torsional
spring of 4 N·m/rad. The analytical angle is $\cos(2t)$. The solver stores
three samples but takes 40 integration steps. At one second the angle
should be close to −0.416 rad and total energy close to 2 J.

```fortran
program spring_rotor
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : ode_results_statistics
    implicit none
    type(rigid_body) :: body(1)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(variational_integrator) :: solver
    type(linkage_results) :: history
    type(ode_results_statistics) :: stats
    real(real64), parameter :: zero(3) = 0.0d0
    real(real64) :: q(3), v(3)
    integer :: status

    ! Pin the mass center to ground. The spring is relaxed at zero angle.
    body(1)%frames = [rigid_pose()]
    call assembly%initialize( &
        body, &
        [joint(revolute_joint,0,1)], &
        [rigid_pose()], &
        zero, &
        [force_element(hinge=1, law=linear_spring(stiffness=4.0d0))] &
    )
    call model%initialize(assembly)
    q = [0.0d0,0.0d0,1.0d0]
    v = zero

    ! Each half-second interval contains twenty 0.025 s steps.
    solver%substeps = 20
    call solver%solve(model, [0.0d0,0.5d0,1.0d0], [q,v], status)
    if (status /= VI_SUCCESS) error stop "Variational step failed"
    call history%initialize(model, solver%get_ode_results())
    stats = history%statistics()
    print *, stats%successful_steps
    print *, history%joint_angle(1)
    print *, history%kinetic_energy() + history%potential_energy()
end program
```

### Compliant stops

All current solvers accept [compliant stops](../dynamics/README.md#compliant-joint-stops).
KC4 and dense Rosenbrock are reasonable methods to try for short, stiff
transients alongside BDF, but no one is guaranteed to resolve an impact at
the requested tolerances. Set and refine a maximum step appropriate to the
stop, and compare penetration, rebound, load and output sampling. A smooth
trajectory or small joint residual does not establish peak-load accuracy.
Spatial Rosenbrock requires the dense path described in the main README.

The fixed-step variational method remains available; it has no contact-aware
substepping, interpolation, adaptive retry or event detection. Its planar
position update is velocity Verlet with constraints, so implicit damping
does not remove stiffness-related step limits. A stop may operate on a much
shorter timescale than free motion; resolving it with a globally fixed step
can be expensive. Compare runs with increasing `substeps`, including stop
efforts and energy, and sample densely enough to observe peaks. Neither
successful Newton convergence nor small constraint errors establish impact
accuracy. Local contact-aware refinement is a possible future study, not a
current feature or a claim of preserved fixed-step geometric behavior.
See the [stop benchmark](../../../benchmarks/README.md#joint-stop-comparison)
for a limited comparison; it is not a general solver ranking.

### Choosing the grid

Use at least two strictly increasing, uniformly spaced output times.
`substeps` defaults to one. The fixed step is the output spacing divided
by `substeps`. There is no interpolation or automatic step rejection and
retry. Double `substeps` and compare trajectories and loads at the same
times. For smooth, resolved motion, halving the step should reduce the
leading error by about four. The Newton tolerance controls equation
residuals, not the integration error.

Choose steps small enough to resolve spring oscillations, motor commands
and rotations. Spatial steps with a body rotation of 90° or more on the
local quaternion branch are rejected. This check cannot detect a missed
full turn in a sampled drive. Avoid crossing a discontinuity or a singular
configuration in one step. The method does not guarantee exact energy
conservation, and forcing, damping or prescribed motion can change energy.

### Method and reactions

The implementation follows the maximal-coordinate approach of
[Brüdigam et al. (2023)](https://doi.org/10.1007/s11044-023-09949-x).
It uses a symmetric discrete kinetic action with half-step endpoint loads,
not the paper's graph factorization. In the planar case the update reduces
to constrained velocity Verlet (RATTLE). In space the
[quaternion momentum map](../dynamics/README.md#discrete-rotational-momentum)
replaces the constant rotational mass. Both use two Newton stages:

1. Find the chord velocity and starting constraint impulse that give a
   closed pose at the next time, including all prescribed targets.
2. Recover physical endpoint velocity and the ending impulse so that
   $Gv + g_t = 0$. Damping and speed-dependent motor loads are evaluated
   implicitly. Damper velocity derivatives are analytic; only a user motor
   command's speed slope uses a finite difference.

Step impulses are internal. At each stored sample, the solver uses the
continuous GGL equations to recover instantaneous
`lambda` and the kinematic correction `mu`. This makes the same joint and
actuator load queries available as for the DAE solvers. Neither multiplier
is fed into the next variational step.

### Linear solvers and profiling

Set `solver%linear_solver` before calling `solve`:

- `VI_DENSE` uses pivoted dense LU and DIFFEQ's multiplier initializer.
  Use this as a reference, particularly for small or highly connected models.
- `VI_BANDED` orders moving bodies by reverse Cuthill-McKee, places each
  constraint after its last endpoint and uses pivoted LAPACK band LU.
  The graph includes loop joints, prescribed rows, quaternion norms and
  speed-dependent load couplings. Ground adds no unknown. The ordering
  is built once per solve, not inferred from zeros in the starting pose.
- `VI_AUTO` (default) keeps dense LU below order $N = n + m = 40$.
  Otherwise it selects banded LU if $3w + 1 < N$, where $w$ is the
  reordered half-bandwidth. This counts pivot fill space. It is a storage
  heuristic, not a guarantee of faster execution.

The banded path also solves two systems at each output. With
$K(A) = \begin{bmatrix} A & G^\mathsf{T} \\ G & 0 \end{bmatrix}$
and $r = Gv + g_t$, they are

$$
K(I)
\begin{bmatrix} \dot q-v \\ -\mu \end{bmatrix}
= \begin{bmatrix} 0 \\ -r-g \end{bmatrix}, \qquad
K(M)
\begin{bmatrix} \dot v \\ \lambda \end{bmatrix}
= \begin{bmatrix} F \\ -\mathrm{D}G[\dot q]v-g_{tt}-r \end{bmatrix}.
$$

These use the adapter's
unit stabilization rates and continuous forces, including gyroscopic terms.
They avoid forming dense constraint products without dropping any samples.
Mass and Jacobian assembly are still dense. This is not a fully sparse
integrator or the paper's exact graph factorization.

For example, in the spring rotor above, add the declaration alongside
`solver` and replace the solve call with:

```fortran
type(variational_profile) :: timing

solver%linear_solver = VI_BANDED
call solver%solve(model, [0.0d0,0.5d0,1.0d0], [q,v], status, timing)
if (status /= VI_SUCCESS) error stop "Variational step failed"
print *, "Method and half-bandwidth:", timing%method, timing%bandwidth
print *, "Total, setup, recovery (s):", timing%total, timing%setup, &
    timing%recovery
print *, "Newton linear algebra, other step work (s):", timing%linear, &
    timing%steps - timing%linear
print *, "Inertia, constraints, forces, residuals (s):", timing%inertia, &
    timing%constraints, timing%forces, timing%residuals
```

`total` includes validation and storage. `setup` covers ordering and
workspace allocation. `linear` is **inside** `steps` and measures packing,
factorization and solution, not derivative evaluation. `recovery` covers
both output balances. Four non-overlapping timers break down the rest
of `steps`:

- `inertia`: mass assembly, discrete momenta and tangent preparation.
- `constraints`: constraint values, Jacobians and prescribed derivatives.
- `forces`: external loads and their velocity derivatives.
- `residuals`: initial momentum and Newton right-hand sides, including
  matrix-vector products.

Updates, convergence checks and overhead remain in `steps` but outside
these categories. Without ordering, `bandwidth` reports the dense
bound $N-1$. Omit `profile` to skip timing. For concurrent simulations use
separate integrators and thread-safe callbacks. See the
[timing and threading study](../../benchmarks/baseline.md).

### Diagnostics and failures

`solver%tolerance` defaults to `1e-11` (absolute maximum residual of
momentum and unscaled constraints); `solver%max_iterations` defaults to
15 Newton updates per stage. Use consistent units and well-scaled models.
By default each stage uses `linkage_full_newton_solver`. Allocate
`solver%solver` with any [nonlinear solver](#nonlinear-solvers) to change
the iteration or attach a monitor; the integrator's tolerance and iteration
limit override the solver's own.
With the optional `status` argument, inspect the return code before using
the result. Without it, a failed solve issues `error stop`.

| Status | Meaning |
| --- | --- |
| `VI_SUCCESS` | All requested samples were stored. |
| `VI_INVALID_INPUT` | Invalid model dimensions, grid, settings or state layout. |
| `VI_INCONSISTENT_STATE` | Initial position or velocity constraints failed. |
| `VI_SINGULAR` | A Newton system could not be solved. Check constraint independence. |
| `VI_NO_CONVERGENCE` | A step failed to converge or left the local rotation branch. Try more substeps. |
| `VI_LOAD_FAILURE` | Instantaneous multiplier recovery failed. Check constraint rank. |

Each solve clears the preceding result. On failure `get_ode_results()`
retains only completed output samples, possibly none. Model validation
errors such as coincident axial mounts still follow the model's `error stop`
contract. Statistics count completed and failed internal steps, external
load evaluations (including finite differences), Newton matrices and LU
factorizations. They exclude initial validation and sample load recovery.

## Mechanical results

`linkage_results` takes a snapshot of the same planar or spatial model and the
`ode_results` returned by either integration method. Add these declarations to
the planar four-bar example:

```fortran
type(linkage_results) :: history
type(joint_reaction) :: pin
real(real64), allocatable, dimension(:,:) :: forces, moments, drift
real(real64), allocatable, dimension(:) :: energy
```

After checking the solver status:

```fortran
call history%initialize(model, results)
pin = history%joint_reaction(2, 1)
forces = history%joint_force_history(2)
moments = history%joint_moment_history(2, about_com=.true.)
energy = history%kinetic_energy() + history%potential_energy()
drift = history%constraint_error()
print *, history%time()
print *, pin%force, pin%moment
print *, maxval(drift, dim=1)
```

Indices start at one. Each history row corresponds to one **stored output
time**, not necessarily an internal step. The model and raw result are
copied, so the integrator and original arrays may be reused.

| Query | Output |
| --- | --- |
| `count()`, `time()` | Sample count and vector of sample times |
| `statistics()`, `get_ode_results()` | Original diffeq counters or a copy of the full numerical result |
| `body_position(id)` | Rows of `[x_cm, y_cm, theta]` (length, length, radians) |
| `body_velocity(id)` | Physical `[vx_cm, vy_cm, omega_z]`, not the GGL-corrected coordinate rates |
| `body_acceleration(id)` | `[ax_cm, ay_cm, alpha_z]` from applied loads and constraint reactions |
| `element_effort(id)` | Signed effort: applied elements in input order, followed by prescribed motions in input order |
| `joint_angle(id)` | B relative to A about A's local z axis, in radians, retaining body turns and including the principal frame offset |
| `joint_slide(id)` | Signed displacement of B along A's prismatic axis |
| `joint_reaction(id, sample)` | Force and moment at one output point |
| `joint_force_history(id)`, `joint_moment_history(id)` | Three Cartesian components per sample; see [sides, axes and references](../dynamics/README.md) |
| `kinetic_energy()`, `potential_energy()` | Kinetic energy and combined gravitational and elastic potential per sample |
| `constraint_error()` | Maximum absolute $g$ and $Gv + g_t$ at each sample |

Constraint-row metadata identifies a prescribed motion by its index in the
`motions` input, not by its combined `element_effort` index.

The table gives the planar motion layout. For spatial results,
`body_position` has seven columns (world mass center and quaternion);
`body_velocity` and `body_acceleration` each have six (world linear then
world angular components). `joint_angle` returns a principal angle in
$[-\pi,\pi]$ for spatial revolute joints only. Spatial `constraint_error`
reports unscaled maxima across translation, orientation and norm rows,
which have different units. Inspect individual rows when scaling matters.

Dimensions and finiteness are
checked, but the model identity and numerical accuracy cannot be inferred
from the state vector. Reactions use the stored force multipliers, including
any interpolation error. Check drift and load convergence under tighter
solver tolerances before using peak loads. Motor work and damping can
change mechanical energy; neither is included in the stored potential.
An energy query fails explicitly if a custom force law does not supply its
potential; kinetic energy remains available.