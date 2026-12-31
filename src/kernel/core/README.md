# Rigid bodies, joints and mechanisms

## Build the physical model once

A `mechanism` owns a copy of its bodies, joints, ground frames, gravity
and optional element definitions. Procedure pointers still refer to the
caller's callbacks.
Body zero denotes ground. Moving bodies, joints and frames use one-based
indices. Frame indices are local to their owner: frame 1 on body 2 is
independent of frame 1 on ground. A frame can be referenced by multiple
joints. Reinitialize the mechanism to apply changes to the input arrays.

`rigid_pose` maps local points into a parent frame. For a moving attachment
the parent is the body frame, **not** the center of mass. For ground the
parent is the world. `a%compose(b)` applies `b` first; `a%inverse()` reverses
the transformation. Positions use consistent length units and orientations
use nonzero quaternions. The spatial model requires finite properties,
positive mass and a symmetric positive-definite inertia about the mass center.

`rigid_pose%point_position(p)` transforms a local point to parent coordinates.
`rigid_pose%validate()` rejects nonfinite positions and invalid quaternion
norms. For a moving body, `rigid_body%frames(i)` is attachment frame `i`
relative to the body origin; it is not an offset from the center of mass.

After initialization, `mechanism` exposes immutable copies of the model:

| Query | Meaning |
| --- | --- |
| `body_count()`, `joint_count()` | Counts of moving bodies and joints. |
| `constraint_count()` | Nominal spatial joint-row count; it is not a rank. |
| `get_body(id)`, `get_joint(id)` | Copies of a moving body or joint. |
| `get_frame(body,id)` | A copied attachment frame; use body 0 for ground. |
| `get_gravity()` | A copy of the world acceleration vector. |
| `get_elements()` | Compiled force elements and prescribed motions. |
| `closure_joints()` | Joint IDs excluded from the input-order spanning forest. |
| `relative_pose(joint_id,q)` | Body-B-in-body-A pose including both frame offsets. |

### Serial example: a rotating arm with a slider

The hinge rotates about world z. The second attachment on the arm is one
meter out along its x axis. Rotating that frame about y aligns the slider's
local z axis with the arm. At a quarter turn and 0.25 m extension, the
slider origin is at (0, 1.25, 0) m.

```fortran
use iso_fortran_env, only : real64
use linkage
implicit none
real(real64), parameter :: turn = acos(0.0d0)
type(rigid_body) :: bodies(2)
type(rigid_pose) :: ground(1), guide, arm, slider
type(joint) :: joints(2)
type(mechanism) :: assembly

guide%position = [1.0d0, 0.0d0, 0.0d0]
guide%orientation = quaternion(turn, [0.0d0, 1.0d0, 0.0d0])
bodies(1)%frames = [rigid_pose(), guide]
bodies(2)%frames = [rigid_pose()]
joints(1) = joint(revolute_joint, 0, 1, 1, 1)
joints(2) = joint(prismatic_joint, 1, 2, 2, 1)
call assembly%initialize(bodies, joints, ground, [0.0d0, -9.81d0, 0.0d0])
arm = assembly%relative_pose(1, [turn])
slider = arm%compose(assembly%relative_pose(2, [0.25d0]))
print *, slider%position
```

## Joint conventions

`joint(kind, body_a, body_b, frame_a, frame_b)` defines a directed
connection. Both frame indices default to 1. At zero displacement the
attachment frames coincide. `joint%motion(q)` gives attachment B's pose
in attachment A. `assembly%relative_pose(id, q)` includes the attachment
offsets and gives **body B's pose in body A**. In matrix notation this is
$T_A\,M(q)\,T_B^{-1}$, where $T_A$ and $T_B$ are the respective attachment
poses and $M(q)$ is the joint motion. Use the inverse for reverse travel.

| Kind | Local coordinates in order | Spatial constraint rows |
| --- | --- | ---: |
| `fixed_joint` | Empty array `[real(real64) ::]` | 6 |
| `revolute_joint` | Rotation about z | 5 |
| `prismatic_joint` | Translation along z | 5 |
| `cylindrical_joint` | Rotation about z, translation along z | 4 |
| `universal_joint` | Rotations about x, then moving y | 4 |
| `spherical_joint` | Intrinsic z, y, x rotations | 3 |
| `planar_joint` | Translation along x, y, rotation about z | 3 |

Angles are in radians. These local motion maps define the allowed motions
for the [spatial constraint assembler](../dynamics/README.md#spatial-equations).
A `planar_joint` permits three relative motions in space; it is
not the same as reducing an entire mechanism to an xy analysis.

`assembly%closure_joints()` returns the joint IDs that close independent
graph cycles when connections are added in input order. It is empty for a
serial chain. Floating components are allowed. Neither the number of cycles
nor `assembly%constraint_count()` determines the rank of the assembled
constraint Jacobian. The latter counts nominal spatial **joint** rows only.

For [3D dynamics](../solvers/README.md#spatial-dynamics), pass the same
assembly to `type(spatial_mechanism) :: model` with `call model%initialize(assembly)`.
The spatial model adds one quaternion normalization constraint per body.
The kinematic poses above describe **body origins**. Use
`pose%point_position(bodies(i)%center_of_mass)` to obtain the world mass
center needed in the DAE when the two origins differ.

## Element mounts

Pass `elements=` to `assembly%initialize` before reducing the model.
Linear elements join two distinct bodies (including ground) through any
two indexed frames. Their line of action runs between the frame origins;
they need not follow a joint. Rotary elements take their frames and sign
from a revolute joint. A `joint_id=` mount instead uses the signed axial
coordinate of a prismatic joint. For example, with a second ground frame and a
second frame on body 1:

```fortran
type(force_element) :: elements(2)

elements(1) = force_element(body_b=1, frame_a=2, frame_b=2, &
    law=linear_spring(rest=0.5d0, stiffness=100.0d0))
elements(2) = force_element(hinge=1, law=viscous_damper(damping=0.2d0))
call assembly%initialize(bodies, joints, ground, gravity, elements)
```

Elements do not renumber joints or change the spanning forest. Use the
reduced model's `constraint_count()` for DAE sizing: it also includes
[prescribed motion](../solvers/README.md#prescribed-motion). Reinitializing
without elements removes them. The direct planar overload is for bare pins;
use the shared assembly to include elements.
For unilateral joint limits, see [compliant stops](../dynamics/README.md#compliant-joint-stops).

## Planar reduction

`rigid_body` stores mass, center of mass in the body frame, and the 3D inertia
tensor about that center. `planar_mechanism` specializes this spatial description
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
type(rigid_pose) :: ground(2)
type(joint) :: joints(4)
type(mechanism) :: assembly
type(planar_mechanism) :: model
real(real64), parameter :: pi = acos(-1.0d0)
real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]
real(real64) :: q(9)
integer :: status

bodies(1)%inertia(3,3) = 1.0d0 / 12.0d0
bodies(2)%inertia(3,3) = 4.0d0 / 12.0d0
bodies(3)%inertia(3,3) = 1.0d0 / 12.0d0
ground(2)%position = 2.0d0*x
bodies(1)%frames = [rigid_pose(-0.5d0*x), rigid_pose(0.5d0*x)]
bodies(2)%frames = [rigid_pose(-x), rigid_pose(x)]
bodies(3)%frames = bodies(1)%frames
joints(1) = joint(revolute_joint, 0, 1, 1, 1)
joints(2) = joint(revolute_joint, 1, 2, 2, 1)
joints(3) = joint(revolute_joint, 2, 3, 2, 2)
joints(4) = joint(revolute_joint, 3, 0, 1, 2)
call assembly%initialize(bodies, joints, ground, [0.0d0, -9.81d0, 0.0d0])
call model%initialize(assembly)

q = [0.0d0, 0.5d0, pi/2.0d0 + 0.15d0, 1.0d0, 1.0d0, 0.0d0, &
    2.0d0, 0.5d0, pi/2.0d0]
call solver%solve(model, q, [1,2,4,5,6,7,8,9], status)
if (status /= SOLVE_SUCCESS) error stop "closure failed"
```

Here `solver` is a `type(linkage_newton_solver)` or another
[nonlinear solver](../solvers/README.md#nonlinear-solvers). The unknown
indices must be distinct and no more than the number of scalar constraints.
Other coordinates remain fixed. The initial estimate selects the assembly
branch; singular configurations or nonconvergence are reported by status and
leave `q` unchanged. The model also evaluates closure, its Jacobian and
curvature, which are useful for velocity/acceleration analysis.
`solver%tolerance` is an absolute residual in the model's units; choose it
accordingly. Constraint independence is not checked automatically.

Reduction preserves joint order and attachment orientation for
[local reaction loads](../dynamics/README.md). It contributes two rows per joint. Both
attachment z axes must point in the same direction normal to the xy plane.
Ground attachments have $z = 0$; moving ones have the body's local mass-center
z coordinate. Only in-plane gravity, mass and z inertia enter the equations.
The earlier `model%initialize(bodies, joints, gravity)` overload still accepts
`planar_revolute_joint` arrays and two-component gravity without requiring
frames or positive inertia about the unused axes. Its optional `orientation_a`
and `orientation_b` quaternions default to the identity, so local axes follow
the selected body (or world axes on ground). See the
[DAE example](../solvers/README.md) for integration of this four-bar.