# Multibody dynamics and joint reactions

## Force elements

`force_element` combines a spring, a viscous damper and an effort motor
in parallel. Unspecified terms are zero. With `x` the frame separation or
revolute angle and `v` its rate, the net effort is
`motor + command(t,x,v) - stiffness*(x-rest) - damping*v`.
Use separate elements on the same mount to recover each term independently.
Positive linear effort pushes the frames apart; positive torque rotates B
relative to A around A's local z axis. With SI inputs, the outputs are N
and N·m respectively. Use radians for angles.

```fortran
type(force_element) :: strut, rotor

strut = force_element(body_a=0, body_b=1, frame_a=2, frame_b=1, &
    stiffness=100.0d0, rest=0.5d0, damping=2.0d0, motor=5.0d0)
rotor = force_element(hinge=1, motor=1.0d0)
rotor%command => feedback
call assembly%initialize(bodies, joints, ground, gravity, [strut,rotor])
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
including the moments from offset frames. Linear mounts must remain separated;
coincident origins have no defined line of action. Planar torsion retains
full turns. Spatial commands receive the principal joint angle, and spatial
springs use the shortest angular difference from rest. Avoid passing through
the half-turn ambiguity with a loaded spatial spring. Stiffness, damping
and natural lengths must be nonnegative. Elastic energy is `k*(x-rest)^2/2`
using the same deflection as the force law.

Use a separate [motion profile](../solvers/README.md#prescribed-motion)
when displacement, rather than effort, is known. A single element cannot
be both a prescribed actuator and a force law.

## Spatial equations

`spatial_mechanism` takes an independent snapshot of a `mechanism`. The
seven coordinates per body are its world mass center and the scalar-first
quaternion `p = [w,x,y,z]` mapping body vectors to world axes. Velocities
use the same ordering, with four quaternion rates rather than three angular
velocity components. The [solver example](../solvers/README.md#spatial-dynamics)
shows the conversion and initialization.

Joint rows follow input order. Let `d` be attachment A's position minus B's,
expressed in A's axes, and `r = conjugate(p_A) * p_B` the orientation of
attachment B relative to A. Here `p_A` and `p_B` include the fixed local
frame orientations. The following residuals must vanish:

| Joint | Translation rows | Rotation rows |
| --- | --- | --- |
| Fixed | `dx, dy, dz` | `rx, ry, rz` |
| Revolute | `dx, dy, dz` | `rx, ry` |
| Prismatic | `dx, dy` | `rx, ry, rz` |
| Cylindrical | `dx, dy` | `rx, ry` |
| Universal | `dx, dy, dz` | A's x axis dotted with B's y axis |
| Spherical | `dx, dy, dz` | None |
| Planar | `dz` | `rx, ry` |

One row `(p.p - 1)/2` per moving body follows the joint rows. Geometry uses
normalized quaternions even at trial states, but the normalization rows use
the original values. The Jacobian and mixed curvature `DG(q)[direction]v`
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

For `p = [w,u]`, define `E = [-u, w I - skew(u)]`. On the unit sphere,
body angular velocity is `2 E pdot`. The rotational mass block is
`4 (E^T J E + k p p^T)`, with central body inertia `J` and `k = trace(J)/3`.
The second term makes the radial direction invertible for GGL; it is zero
on tangent velocities. Its contribution to acceleration is balanced by
the norm multiplier, not by a joint. The rotational right-hand side includes
`-2 E^T (omega x J omega)` in body coordinates. Physical energy excludes the
auxiliary radial term.

### Discrete rotational momentum

The [variational integrator](../solvers/README.md#fixed-step-variational-integration)
uses the same unit quaternions and central inertias. For successive
quaternions `p` and `r`, let `w = (r-p)/h` be the chord velocity. The
rotational kinetic action over the step is `2 h (E(p)w)^T J (E(p)w)`.
Since `E(p)r = -E(r)p`, its negative starting derivative and positive
ending derivative are respectively `4 E(r)^T J E(p)w` and
`4 E(p)^T J E(p)w`. `discrete_momentum` evaluates these expressions and
the starting momentum's derivative with respect to `w` for Newton's method.
The rotational action has no radial inertia. Its derivatives already account
for gyroscopic motion, so the endpoint loads use `external_force` (gravity
and elements), **not** the GGL force with its additional Euler term.

## Joint reactions

Spatial reactions come from virtual work on the selected side using that
joint's rows of `-G^T lambda`. A virtual displacement of ground recovers a
support load without assigning ground a mass. The quaternion contribution
is converted to a physical moment; the normalization rows are excluded.
A spherical joint transmits no couple. A spatial hinge can transmit bending
moments, but no torque about its free axis. For a slider, the two attachment
origins can differ: shift both moments to the same point before comparing them.

An ideal **planar** revolute joint transmits a force at its pin but no couple.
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
  body's center of mass. Add `r x force` to the attachment moment, where `r`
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

For planar pins the residual is `g = p_A - p_B`. With `G = dg/dq`, the generalized
reaction is `-transpose(G) * lambda`, so joint `j` applies the force
`lambda(2*j-1:2*j)` on B and its negative on A. The GGL kinematic correction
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
