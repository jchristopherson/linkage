# DAE adapters

## Planar dynamics

`configure_planar_dae` connects a `planar_mechanism` to diffeq's
`ggl_container`. This is a stabilized index-1 formulation for autonomous
holonomic constraints, with state `[q, v, lambda, mu]`. Each revolute joint
contributes two constraints. Constraints must be independent and the supplied
initial `q` and `v` must satisfy both position and velocity constraints.
Multipliers must be initialized before integration. Stabilization does not
project output onto the constraint manifold.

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
augmented Jacobian unless a complete Jacobian is supplied. A variational solver
and adaptive variational stepping remain future work.

## Spatial dynamics

`configure_spatial_dae` uses the same GGL interface with a state-dependent
mass matrix. For `B` moving bodies and `C` joint rows, `n = 7 B` and
`m = C + B`. The state is `[q(n), v(n), lambda(m), mu(m)]`. In `q`, each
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
or project inconsistent inputs. Use independent constraints: a planar
four-bar represented with four full spatial hinges has redundant rows.
Use the planar reduction for that case. General spatial position assembly,
redundant constraint resolution and prescribed motion are not implemented.

## Mechanical results

`linkage_results` takes a snapshot of the same planar or spatial model and the
`ode_results` returned by a successful solve. Add these declarations to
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
| `body_acceleration(id)` | `[ax_cm, ay_cm, alpha_z]` from the gravity and constraint force balance |
| `joint_angle(id)` | B relative to A about A's local z axis, in radians, retaining body turns and including the principal frame offset |
| `joint_reaction(id, sample)` | Force and moment at one output point |
| `joint_force_history(id)`, `joint_moment_history(id)` | Three Cartesian components per sample; see [sides, axes and references](../dynamics/README.md) |
| `kinetic_energy()`, `potential_energy()` | Total kinetic and gravitational energy per sample, with potential zero at the world origin |
| `constraint_error()` | Columns of maximum absolute position and velocity residuals, in length and length/time |

The table gives the planar motion layout. For spatial results,
`body_position` has seven columns (world mass center and quaternion);
`body_velocity` and `body_acceleration` each have six (world linear then
world angular components). `joint_angle` returns a principal angle in
`[-pi,pi]` for spatial revolute joints only. Spatial `constraint_error`
reports unscaled maxima across translation, orientation and norm rows,
which have different units. Inspect individual rows when scaling matters.

Dimensions and finiteness are
checked, but the model identity and numerical accuracy cannot be inferred
from the state vector. Reactions use the stored force multipliers, including
any interpolation error. Check drift and load convergence under tighter
solver tolerances before using peak loads. Acceleration and potential
energy assume the adapter's unmodified gravity model.