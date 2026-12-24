# Source organization

- [kernel](kernel/README.md) defines bodies, attachment frames, joints and
  topology, and reduces compatible mechanisms to planar equations.
- [kinematics](kinematics/README.md) contains quaternion and rotation utilities.
- [dynamics](dynamics/README.md) assembles spatial constraints and inertia,
  evaluates shared force elements and motion profiles, and recovers reactions.
- [solvers](solvers/README.md) adapts planar and spatial models to diffeq's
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

Use the planar reduction for planar pin linkages, especially where the full
spatial constraints would be redundant. Use the spatial adapter for general
3D joints with independent rows. Both accept the same optional `elements`
array on the physical mechanism. The variational integrator remains future work.