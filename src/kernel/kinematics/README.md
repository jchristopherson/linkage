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
[body poses and planar mechanisms](../core/README.md) for attachment frames.

## Quaternion API

A scalar-first quaternion has constructors for a four-component array or an
angle and axis:

```fortran
q = quaternion([w,x,y,z])
q = quaternion(angle, axis)
q = quaternion(rotation_matrix)
```

The public operations include `+`, `-`, scalar and quaternion `*`, scalar
`/`, `conjg`, `inverse`, `exp`, `log`, `dot_product`, `abs`, `real` and
`aimag`. `q%normalize()` normalizes the stored quaternion. `q%to_matrix()`
returns an active $3\times3$ rotation, `q%to_array()` returns
`[w,x,y,z]`, `q%to_angle_axis(angle,axis)` returns an angle and axis, and
`q%to_roll_pitch_yaw(roll,pitch,yaw)` returns an intrinsic z-y-x
roll-pitch-yaw triplet. Use finite, nonzero components for every constructor
and normalize before converting a quaternion intended to represent a pose.

Use `q%rotate(point)` for direct active rotation of a 3-component vector.
It normalizes a copy of the quaternion internally and performs the quaternion
vector rotation without allocating or constructing a $3\times3$ matrix:

```fortran
point = q%rotate(point)
```

For a quaternion $p=[w,u]$, [spatial dynamics](../solvers/README.md)
converts angular velocity to four quaternion rates with `quaternion_rate(p,
omega)` and converts rates back with `angular_velocity(p, rate)`.

## Rotation-matrix API

| Call | Result |
| --- | --- |
| `rotate_x(a)`, `rotate_y(a)`, `rotate_z(a)` | Active $3\times3$ rotations by angle `a` about the named axis. |
| `homogeneous_rotation_x(a)`, etc. | $4\times4$ homogeneous rotation matrices. |
| `rotate(i,j,k,Ip,Jp,Kp)` | Rotation between two orthonormal frames from the three frame axes. |
| `rotate(i,j,k)` | Build a frame with the supplied orthonormal axes. |
| `translate(x,y,z)`, `translate(d)` | $4\times4$ homogeneous translations. |
| `to_angle_axis(r,angle,axis)` | Convert a rotation matrix to an angle-axis representation. |
| `to_skew_symmetric(x)` | The $3\times3$ matrix $[x]_\times$. |
| `acceleration_transform(alpha,omega,a,x)` | Acceleration of a point in a rotating frame. |
| `velocity_transform(omega,v,x)` | Velocity of a point in a rotating frame. |

The rotation matrices follow the column-vector convention
$r_2=Rr_1$. The frame-building overloads do not validate unit length or
orthogonality; callers must supply a valid right-handed orthonormal frame.