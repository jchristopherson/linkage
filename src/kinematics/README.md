# Spatial rotations and quaternions

`linkage_quaternions` supplies quaternion arithmetic and conversions;
`linkage_rotation` supplies rotation and homogeneous transformation matrices.
Rotations operate on column vectors. The following rotates a body vector about
the world z axis:

```fortran
use iso_fortran_env, only : real64
use linkage, only : quaternion
type(quaternion) :: rotation
real(real64) :: point(3), rotated(3)

rotation = quaternion(0.5d0, [0.0d0, 0.0d0, 1.0d0])
point = [1.0d0, 0.0d0, 0.0d0]
rotated = matmul(rotation%to_matrix(), point)
```

The angle is in radians and the supplied axis must be a unit vector. See
[kernel](../kernel/README.md) for body poses and planar mechanisms.