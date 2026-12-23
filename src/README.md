# Source organization

- [kernel](kernel/README.md) defines bodies, attachment frames, joints and
  topology, and reduces compatible mechanisms to planar equations.
- [kinematics](kinematics/README.md) contains quaternion and rotation utilities.
- [dynamics](dynamics/README.md) recovers joint reactions in world or
  attachment axes, at the pin or about a moving body's mass center.
- [solvers](solvers/README.md) adapts the planar model to diffeq's
  stabilized index-1 GGL formulation and exposes mechanical results.

All public linkage facilities are also available through `use linkage`:

```fortran
use iso_fortran_env, only : real64
use linkage, only : rigid_pose, quaternion
type(rigid_pose) :: pose
real(real64) :: point(3)

pose%orientation = quaternion(0.5d0, [0.0d0, 0.0d0, 1.0d0])
point = pose%point_position([1.0d0, 0.0d0, 0.0d0])
```

The current dynamic adapter supports planar revolute joints and gravity only;
spatial mechanism dynamics and the variational integrator are not implemented.