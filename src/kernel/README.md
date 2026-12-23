# Rigid bodies and planar mechanisms

`rigid_body` stores mass, center of mass in the body frame, and the 3D inertia
tensor about that center. `rigid_pose` transforms body-frame points into world
coordinates. The initial `planar_mechanism` specializes this spatial description
to xy motion and z-axis revolute joints. Its coordinates are
`[x_cm, y_cm, theta]` for each moving body. Ground has index zero. Joint points
are specified in body coordinates, or in world coordinates for ground; each
moving-body attachment must lie in its center-of-mass plane.

For example, the following describes a four-bar parallelogram and solves a
nearby configuration with the first body angle prescribed:

```fortran
use iso_fortran_env, only : real64
use linkage
type(rigid_body) :: bodies(3)
type(planar_revolute_joint) :: joints(4)
type(planar_mechanism) :: model
real(real64), parameter :: pi = acos(-1.0d0)
real(real64) :: q(9)
integer :: status

bodies(1)%inertia(3,3) = 1.0d0 / 12.0d0
bodies(2)%inertia(3,3) = 4.0d0 / 12.0d0
bodies(3)%inertia(3,3) = 1.0d0 / 12.0d0
joints(1) = planar_revolute_joint(0, 1, &
    [0.0d0, 0.0d0, 0.0d0], [-0.5d0, 0.0d0, 0.0d0])
joints(2) = planar_revolute_joint(1, 2, &
    [0.5d0, 0.0d0, 0.0d0], [-1.0d0, 0.0d0, 0.0d0])
joints(3) = planar_revolute_joint(2, 3, &
    [1.0d0, 0.0d0, 0.0d0], [0.5d0, 0.0d0, 0.0d0])
joints(4) = planar_revolute_joint(3, 0, &
    [-0.5d0, 0.0d0, 0.0d0], [2.0d0, 0.0d0, 0.0d0])
call model%initialize(bodies, joints, [0.0d0, -9.81d0])

q = [0.0d0, 0.5d0, pi/2.0d0 + 0.15d0, 1.0d0, 1.0d0, 0.0d0, &
    2.0d0, 0.5d0, pi/2.0d0]
call model%solve_configuration(q, [1,2,4,5,6,7,8,9], &
    1.0d-12, 30, status)
if (status /= PLANAR_SOLVE_SUCCESS) error stop "closure failed"
```

The unknown indices must be distinct and equal in number to the scalar
constraints. Other coordinates remain fixed. The initial estimate selects the
assembly branch; singular configurations or nonconvergence are reported by
status and leave `q` unchanged. The model also evaluates closure, its Jacobian
and curvature, which are useful for velocity/acceleration analysis.
The closure tolerance is an absolute distance in the model's length units;
choose it accordingly. Constraint independence is not checked automatically.
Only positive mass and z-axis inertia are checked and used by this planar
reduction; the full spatial inertia is not yet validated or used in dynamics.