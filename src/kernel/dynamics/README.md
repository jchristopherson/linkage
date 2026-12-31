# Multibody dynamics and joint reactions

## Force elements

Each `force_element` owns one polymorphic `force_law`. The supplied
`linear_spring`, `viscous_damper` and `effort_motor` laws produce the
following efforts, respectively:

$$
f_{\mathrm{spring}} = -k(x-x_0), \qquad
f_{\mathrm{damper}} = -cv, \qquad
f_{\mathrm{motor}} = m + C(t,x,v).
$$

Here $k$ is `stiffness`, $x_0$ is `rest`, $c$ is `damping`, $m$ is
`motor`, and $C$ is `command`. The position $x$ is the frame separation,
signed prismatic translation or revolute angle, and $v$ is its rate. Place
separate elements on the same mount to combine laws and recover each
contribution independently. Positive effort increases the mounted
coordinate: it pushes distance-mounted frames apart, translates B along A's
local z axis at a prismatic joint, or rotates B about that axis at a
revolute joint. With SI inputs, outputs are N and N·m respectively. Use
radians for angles.

```fortran
type(force_element) :: elements(3)
type(effort_motor) :: motor

elements(1) = force_element(body_a=0, body_b=1, frame_a=2, frame_b=1, &
    law=linear_spring(stiffness=100.0d0, rest=0.5d0))
elements(2) = force_element(body_a=0, body_b=1, frame_a=2, frame_b=1, &
    law=viscous_damper(damping=2.0d0))
motor%motor = 1.0d0
motor%command => feedback
elements(3) = force_element(hinge=1, law=motor)
call assembly%initialize(bodies, joints, ground, gravity, elements)
```

For example, define `feedback` after the program's `contains` statement:

```fortran
function feedback(t, position, speed) result(torque)
    real(real64), intent(in) :: t, position, speed
    real(real64) :: torque
    torque = 3.0d0*(sin(t)-position) - 0.1d0*speed
end function
```

The command is added to the constant bias. Use deterministic, thread-safe
callbacks: the solver can repeat trial times, and result queries reevaluate
commands. Keep callbacks and their enclosing data alive and unchanged for
the lifetime of the model and results. Nonfinite outputs are invalid.

The element gradient maps effort into generalized forces by virtual work,
including the moments from offset frames. Frame-distance mounts must remain
separated; coincident origins have no defined line of action. Planar torsion retains
full turns. Spatial commands receive the principal joint angle, and spatial
springs use the shortest angular difference from rest. Avoid passing through
the half-turn ambiguity with a loaded spatial spring. Stiffness, damping
and natural lengths must be nonnegative. Elastic energy is $\frac12 k(x-x_0)^2$
using the same deflection as the force law.

### Compliant joint stops

`compliant_stop` is a one-sided stop. Mount one element for each enabled
side, using `hinge=` for a revolute joint or `joint_id=` for the signed
translation of a prismatic joint. The latter is attachment B's
displacement along attachment A's local z axis, not the unsigned distance
between the frames. Both planar and spatial models support prismatic joints.

```fortran
type(force_element) :: limits(2)

limits(1) = force_element(hinge=1, &
    law=compliant_stop(limit=-0.5d0, stiffness=1000.0d0, &
        damping=10.0d0, upper=.false.))
limits(2) = force_element(hinge=1, &
    law=compliant_stop(limit=0.8d0, stiffness=2000.0d0, damping=15.0d0))
! For a prismatic joint, replace hinge=1 with joint_id=1 on both elements.
```

For either side let $s=+1$ for an upper stop and $s=-1$ for a lower
stop, $x=\max(0,s(q-q_{\rm limit}))$, and $u=s\dot q$. The signed effort
and stored elastic energy are

$$
f=-s\left(kx+\operatorname{clip}(cu,-kx,kx)\right), \qquad
U=\tfrac12 kx^2.
$$

The bounded damping is dissipative, gives zero force at engagement, and
prevents the stop from pulling the joint. The force is continuous at
engagement, but its derivatives have corners at activation and damping
saturation. During fast rebound the force can reach zero while $x>0$.
Stiffness and damping must be finite and nonnegative; the limit must be
finite. Stiffness zero produces no stop force. The velocity derivative is
provided analytically, with zero used at the saturation corner.
Each side's `element_effort` is reported separately from the ideal bearing
reaction. These stops do not constrain motion: penetration and peak loads
depend on the model, integration and impact speed.

Planar revolute stops use the unwrapped angle. Spatial revolute stops use
the principal angle in $[-\pi,\pi]$, and their limits must lie strictly
inside that interval. **Do not cross the principal-angle cut** when a
spatial revolute stop is enabled: the coordinate jumps and the stop force
can change abruptly, even if the stop was inactive before the crossing.
Spatial multi-turn stops are not supported. Start with a consistent initial
state and do not prescribe a motion that is intended to obey a stop: a
prescribed motion overrides dynamics and can drive through it.

Stiff stops introduce short timescales. Neither tighter adaptive tolerances
nor fixed-step convergence by themselves prove that peak impact loads were
resolved. Check smaller steps, output spacing, penetration, force and
rebound; see [joint-stop solver guidance](../solvers/README.md#compliant-stops)
and the [comparison benchmark](../../../benchmarks/README.md#joint-stop-comparison).

Use a separate [motion profile](../solvers/README.md#prescribed-motion)
when displacement, rather than effort, is known. Prescribed motions are
specified separately from force elements. Effort histories list force
elements first, followed by prescribed motions.

### Custom force laws

Extend `force_law` and override `effort(this,t,position,speed,periodic)`.
The signed result is positive toward increasing position. `periodic` is
true for spatial hinge mounts: their position is a principal angle, so a
law that measures angular deflection from a reference must handle the
angle cut. Planar hinge angles retain full turns.

For example, the following cubic spring supplies its stored potential:

```fortran
module custom_springs
    !! A nonlinear spring example.
    use iso_fortran_env, only : real64
    use linkage, only : force_law
    implicit none
    private
    public :: cubic_spring

    type, extends(force_law) :: cubic_spring
        !! Restoring effort proportional to the cubed deflection.
        real(real64) :: stiffness = 0.0d0
            !! Cubic stiffness.
        real(real64) :: rest = 0.0d0
            !! Natural length or reference angle.
    contains
        procedure :: effort => cubic_effort
        procedure :: potential => cubic_potential
    end type
contains
! ------------------------------------------------------------------------------
    function cubic_effort(this, t, position, speed, periodic) result(effort)
        !! Return signed restoring effort.
        class(cubic_spring), intent(in) :: this
            !! Spring parameters.
        real(real64), intent(in) :: t
            !! Evaluation time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! Whether the position is a spatial hinge angle.
        real(real64) :: effort, dx
            !! Signed effort and deflection.
        dx = position - this%rest
        if (periodic) dx = atan2(sin(dx),cos(dx))
        effort = -this%stiffness*dx**3
    end function

! ------------------------------------------------------------------------------
    function cubic_potential(this, t, position, periodic) result(energy)
        !! Return the potential associated with the restoring effort.
        class(cubic_spring), intent(in) :: this
            !! Spring parameters.
        real(real64), intent(in) :: t
            !! Evaluation time.
        real(real64), intent(in) :: position
            !! Element position.
        logical, intent(in) :: periodic
            !! Whether the position is a spatial hinge angle.
        real(real64) :: energy, dx
            !! Stored potential and deflection.
        dx = position - this%rest
        if (periodic) dx = atan2(sin(dx),cos(dx))
        energy = this%stiffness*dx**4/4
    end function
end module
```

Construct a mounted instance with
`force_element(hinge=1, law=cubic_spring(stiffness=5.0d0))`, or
replace a wrapper's law using `element%set_law(law)`. Laws are copied into
the wrapper and into model and result snapshots. Allocatable components
are copied; pointer components retain normal Fortran association semantics,
so any pointed-to data and procedure callbacks must remain alive and
unchanged. Implementations must be deterministic and safe for repeated,
out-of-order evaluations, including result queries. Stateful hysteresis
is not supported by this interface.

`speed_slope(this,t,position,speed,periodic)` defaults to a central
finite difference of `effort`; override it with an analytic or
AD-based derivative when appropriate. `velocity_dependent()` defaults
to true; override it to return false only when effort never depends on
speed, so the implicit solver's tangent and sparse graph remain correct.
Override `validate(this,is_length)` to reject invalid law parameters.

`potential(this,t,position,periodic)` must return the law's stored
potential, including an explicit zero for a law that stores none.
The default reports unavailable energy with `error stop` rather than
returning a misleading total. Time-dependent potentials receive the
actual result sample time. Built-in motors are treated as external work.
Custom energy and effort outputs and speed slopes must be finite.

## Spatial equations

`spatial_mechanism` takes an independent snapshot of a `mechanism`. The
seven coordinates per body are its world mass center and the scalar-first
quaternion $p = [w,x,y,z]$ mapping body vectors to world axes. Velocities
use the same ordering, with four quaternion rates rather than three angular
velocity components. The [solver example](../solvers/README.md#spatial-dynamics)
shows the conversion and initialization.

Joint rows follow input order. Let $d$ be attachment A's position minus B's,
expressed in A's axes, and $r = \operatorname{conj}(p_A)\,p_B$ the orientation of
attachment B relative to A. Here $p_A$ and $p_B$ include the fixed local
frame orientations. The following residuals must vanish:

| Joint | Translation rows | Rotation rows |
| --- | --- | --- |
| Fixed | $d_x, d_y, d_z$ | $r_x, r_y, r_z$ |
| Revolute | $d_x, d_y, d_z$ | $r_x, r_y$ |
| Prismatic | $d_x, d_y$ | $r_x, r_y, r_z$ |
| Cylindrical | $d_x, d_y$ | $r_x, r_y$ |
| Universal | $d_x, d_y, d_z$ | A's x axis dotted with B's y axis |
| Spherical | $d_x, d_y, d_z$ | None |
| Planar | $d_z$ | $r_x, r_y$ |

One row $(p\cdot p - 1)/2$ per moving body follows the joint rows. Geometry uses
normalized quaternions even at trial states, but the normalization rows use
the original values. The Jacobian and mixed curvature $\mathrm{D}G(q)[\mathrm{direction}]v$
come from the same joint equations using `autodiff` hyper-dual numbers.
Only the two adjacent bodies are differentiated. The assembled matrices
are dense. For an initialized spatial `model` and pose vector `q`:

```fortran
real(real64), allocatable, dimension(:) :: g
real(real64), allocatable, dimension(:,:) :: jac

allocate(g(model%constraint_count()))
allocate(jac(size(g),model%coordinate_count()))
call model%constraints(q, g)
call model%jacobian(q, jac)
```

For $p = [w,u]$, define $E = [-u,\,wI-\operatorname{skew}(u)]$. On the unit sphere,
body angular velocity is $2E\dot p$. The rotational mass block is
$4(E^\mathsf{T}JE+kpp^\mathsf{T})$, with central body inertia $J$ and
$k = \operatorname{tr}(J)/3$.
The second term makes the radial direction invertible for GGL; it is zero
on tangent velocities. Its contribution to acceleration is balanced by
the norm multiplier, not by a joint. The rotational right-hand side includes
$-2E^\mathsf{T}(\omega \times J\omega)$ in body coordinates. Physical energy excludes the
auxiliary radial term.

### Discrete rotational momentum

The [variational integrator](../solvers/README.md#fixed-step-variational-integration)
uses the same unit quaternions and central inertias. For successive
quaternions $p$ and $r$, let $w = (r-p)/h$ be the chord velocity. The
rotational kinetic action over the step is $2h(E(p)w)^\mathsf{T}J(E(p)w)$.
Since $E(p)r = -E(r)p$, its negative starting derivative and positive
ending derivative are respectively $4E(r)^\mathsf{T}JE(p)w$ and
$4E(p)^\mathsf{T}JE(p)w$. `discrete_momentum` evaluates these expressions and
the starting momentum's derivative with respect to `w` for Newton's method.
The rotational action has no radial inertia. Its derivatives already account
for gyroscopic motion, so the endpoint loads use `external_force` (gravity
and elements), **not** the GGL force with its additional Euler term.

## Joint reactions

Spatial reactions come from virtual work on the selected side using that
joint's rows of $-G^\mathsf{T}\lambda$. A virtual displacement of ground recovers a
support load without assigning ground a mass. The quaternion contribution
is converted to a physical moment; the normalization rows are excluded.
A spherical joint transmits no couple. A spatial hinge can transmit bending
moments, but no torque about its free axis. For a slider, the two attachment
origins can differ: shift both moments to the same point before comparing them.

An ideal **planar** revolute joint transmits a force at its pin but no couple.
A planar slider transmits transverse force and a couple but no axial force.
Its attachment points can be separated; compare moments after shifting them
to the same point.
`joint_reaction` stores `force(3)` and `moment(3)` in a consistent unit system
(for example, N and N m). The planar model resolves only in-plane force and
out-of-plane moment. Zeros in the other components do not predict bearing
loads perpendicular to the plane.

## Load conventions

The default is the reaction **on body B**, at its attachment, in world axes.
Joint IDs and sides follow the model definition, not a solver's traversal.
The following options are independent:

- `on_a=.true.` selects the opposite side. Ground may be A or B.
- `local=.true.` expresses vectors in the selected attachment's axes,
  including its orientation relative to the body. Compare equal and opposite
  forces in a **common** frame.
- `about_com=.true.` shifts the moment reference to the selected moving
  body's center of mass. Add $r \times \mathrm{force}$ to the attachment moment, where $r$
  points from that center to the attachment. Ground has no mass center;
  requesting one causes `error stop`.

For the [four-bar results](../solvers/README.md#mechanical-results), the
coupler is on the B side of joint 2 and the A side of joint 3. With
`type(joint_reaction) :: left, right`, compute the total pin force and
moment on the coupler at the first stored sample:

```fortran
left = history%joint_reaction(2, 1, about_com=.true.)
right = history%joint_reaction(3, 1, on_a=.true., about_com=.true.)
print *, left%force + right%force
print *, left%moment + right%moment
```

Both moments now use the same reference. Add gravity to the summed forces
to obtain the net external force. Gravity acts through the mass center and
adds no moment there.

## Recovering a single state

For planar pins the residual is $g = p_A - p_B$. With $G = \partial g/\partial q$,
the generalized reaction is $-G^\mathsf{T}\lambda$, so joint $j$ applies the force
$[\lambda_{2j-1},\lambda_{2j}]$ on B and its negative on A. The GGL kinematic correction
`mu` is **not** a physical force. For example, after multiplier initialization
in the solver guide, with `integer :: n, m`:

```fortran
n = model%coordinate_count()
m = model%constraint_count()
left = recover_joint_reaction(model, 2, state(:n), state(2*n+1:2*n+m))
```

The same call works for spatial models. Include norm and prescribed rows
in `lambda`; do not interpret individual spatial multipliers as Cartesian
loads. Use consistent, independent constraints. Kinematic positions alone do not
determine joint loads. Redundant constraints may not have unique reactions;
this API neither resolves redundancy nor reconstructs missing multipliers.
