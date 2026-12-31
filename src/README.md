# Source organization

- [application](application/README.md) provides higher-level modeling,
  including [planar linkage construction](application/creation/README.md) and
  [DH robotics](application/robotics/README.md).
- [kernel](kernel/README.md) defines bodies, attachment frames, joints and
  topology, and reduces compatible mechanisms to planar equations.
- [kinematics](kernel/kinematics/README.md) contains quaternion and rotation utilities.
- [dynamics](kernel/dynamics/README.md) assembles spatial constraints and inertia,
  evaluates shared force elements and motion profiles, and recovers reactions.
- [solvers](kernel/solvers/README.md) provides DIFFEQ GGL adapters, including
  [sparse BDF](kernel/solvers/README.md#sparse-bdf), a fixed-step
  variational integrator, joint-space initialization, a simple solver and
  a common mechanical results interface.

All public linkage facilities are also available through `use linkage`:

```fortran
use iso_fortran_env, only : real64
use linkage, only : rigid_pose, quaternion
type(rigid_pose) :: pose
real(real64) :: point(3)

pose%orientation = quaternion(0.5d0, [0.0d0, 0.0d0, 1.0d0])
point = pose%point_position([1.0d0, 0.0d0, 0.0d0])
```

Use the planar reduction for planar pin and slider linkages, especially where the full
spatial constraints would be redundant. Use the spatial adapter for general
3D joints with independent rows. Both accept the same optional `elements`
array on the physical mechanism, regardless of the integration method.