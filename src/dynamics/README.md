# Planar joint reactions

An ideal revolute joint transmits a force at its pin but no couple.
`joint_reaction` stores `force(3)` and `moment(3)` in a consistent unit system
(for example, N and N m). The planar model resolves only in-plane force and
out-of-plane moment. Zeros in the other components do not predict bearing
loads perpendicular to the plane.

## Load conventions

The default is the reaction **on body B**, at its pin, in world axes.
Joint IDs and sides follow the model definition, not a solver's traversal.
The following options are independent:

- `on_a=.true.` selects the opposite side. Ground may be A or B.
- `local=.true.` expresses vectors in the selected attachment's axes,
  including its orientation relative to the body. Compare equal and opposite
  forces in a **common** frame.
- `about_com=.true.` shifts the moment reference to the selected moving
  body's center of mass. The moment is `r x force`, where `r` points from
  that center to the pin. Ground has no mass center; requesting one causes
  `error stop`. This is not a motor torque or a couple transmitted by the pin.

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

The constraint residual is `g = p_A - p_B`. With `G = dg/dq`, the generalized
reaction is `-transpose(G) * lambda`, so joint `j` applies the force
`lambda(2*j-1:2*j)` on B and its negative on A. The GGL kinematic correction
`mu` is **not** a physical force. For example, after multiplier initialization
in the solver guide, with `integer :: n, m`:

```fortran
n = model%coordinate_count()
m = model%constraint_count()
left = recover_joint_reaction(model, 2, state(:n), state(2*n+1:2*n+m))
```

Use consistent, independent constraints. Kinematic positions alone do not
determine joint loads. Redundant constraints may not have unique reactions;
this API neither resolves redundancy nor reconstructs missing multipliers.
