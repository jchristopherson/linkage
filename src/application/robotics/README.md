# Robotics: standard Denavit-Hartenberg chains

`dh_chain` describes a fixed-base, serial robot using **standard**
Denavit-Hartenberg (DH) parameters. It computes forward kinematics without
requiring mass properties. Given physical bodies, it can also construct a
regular LINKAGE `mechanism` for spatial initialization, dynamics and joint
load recovery. The lower-level kernel remains available for more general
topologies.

## Conventions and frame assignment

![Spatial standard DH geometry showing both frames and all four parameters](dh-geometry.svg)

For joint $i$, $z_{i-1}$ is its positive motion axis. Choose $x_i$ along an
oriented common normal to $z_{i-1}$ and $z_i$, with origin $O_i$ on $z_i$.
Complete every frame with a right-handed $y_i$. The diagram shows one spatial
link at $q_i = 0$; $P$ is where the common normal meets $z_{i-1}$. Dashed
axes are translated without rotation for comparing angles. Angles are
defined about the named 3D axes, not by their apparent screen angles. The
standard DH row is:

| Member | Meaning | Units |
| --- | --- | --- |
| `a` | Signed distance along $x_i$ between the two z axes | length |
| `alpha` | Signed angle from $z_{i-1}$ to $z_i$, about $+x_i$ | radians |
| `d` | Signed distance from $O_{i-1}$ along $z_{i-1}$ to the common normal | length |
| `theta` | Signed angle from $x_{i-1}$ to $x_i$, about $+z_{i-1}$ | radians |
| `kind` | `revolute_joint` or `prismatic_joint` | — |

Angles follow the right-hand rule. For intersecting axes `a` may be zero;
parallel or coincident axes permit multiple valid frame assignments. Pick a
consistent assignment, including the base and final frame, rather than
assuming the parameters are unique. A negative `a` or `d` is allowed.

Using column vectors and active local-to-parent poses, the transform from DH
frame $i$ to frame $i-1$ is

$$
A_i(q_i) = R_z(\theta_i + \delta\theta_i)\,T_z(d_i + \delta d_i)\,
           T_x(a_i)\,R_x(\alpha_i),
$$

where

$$
(\delta\theta_i,\delta d_i) =
\begin{cases}
(q_i,0), & \text{revolute},\\
(0,q_i), & \text{prismatic}.
\end{cases}
$$

In particular, `theta` and `d` are **zero-coordinate offsets**, not
replacements for the supplied coordinate. Positive revolute coordinates
rotate about $+z_{i-1}$; positive prismatic coordinates translate along it.
$q_i$ is an angle in radians or a displacement in the model's length units.
With $c_\theta = \cos(\theta_i + \delta\theta_i)$,
$s_\theta = \sin(\theta_i + \delta\theta_i)$,
$c_\alpha = \cos\alpha_i$, $s_\alpha = \sin\alpha_i$ and
$D = d_i + \delta d_i$, the standard DH matrix is

$$
A_i =
\begin{bmatrix}
c_\theta & -s_\theta c_\alpha & s_\theta s_\alpha & a_i c_\theta \\
s_\theta & c_\theta c_\alpha & -c_\theta s_\alpha & a_i s_\theta \\
0 & s_\alpha & c_\alpha & D \\
0 & 0 & 0 & 1
\end{bmatrix}.
$$

This is **not modified DH**: the order and parameter indexing differ.

## Base, tool and physical frames

![Base-to-tool transforms and body-frame mapping](dh-transforms.svg)

`base` is DH frame 0 in world coordinates; `tool` is the tool frame in DH
frame $n$. Both are optional `rigid_pose` values and default to identity.
Writing their transforms as $B$ and $H$, respectively, they are fixed
transforms, not additional moving bodies:

$$
{}^WT_i = B A_1(q_1)\cdots A_i(q_i), \qquad
{}^WT_{\mathrm{tool}} = {}^WT_n H.
$$

`chain%forward(q)` returns an allocatable array of $n+1$ world poses:
entries `1:n` are the DH frames and entry $n+1$ is the tool. A pose maps
local coordinates into its parent, consistent with `rigid_pose%compose`.

DH frames do not specify physical mass properties. For dynamics, supply one
`rigid_body` per row. Its mass, center of mass and inertia are expressed in
its **body frame**; inertia is about the center of mass. By default, each
body frame equals its DH frame. Alternatively, `body_poses(i)` is the pose of
body frame $i$ **in DH frame $i$**. With $X_i$ denoting that pose,
${}^WT_{\mathrm{body},i} = {}^WT_i X_i$. It does not change forward
kinematics. Supply actual mass properties in a consistent unit system; DH
dimensions do not determine them. The kernel validates positive mass and
positive-definite inertia.

## Example: forward kinematics and dynamics

```fortran
program dh_robot
    use iso_fortran_env, only : real64
    use linkage
    implicit none
    type(dh_link) :: links(2)
    type(dh_chain) :: robot
    type(rigid_body) :: bodies(2)
    type(rigid_pose) :: body_poses(2)
    type(rigid_pose), allocatable :: poses(:)
    type(mechanism) :: assembly
    type(spatial_mechanism) :: model
    type(linkage_newton_solver) :: solver
    type(linkage_results) :: history
    type(linkage_solve_status) :: result
    real(real64), allocatable :: state(:), velocity(:), force(:,:)
    real(real64) :: joint_q(2), joint_speed(2)
    integer :: status

    links(1) = dh_link(a=1.0d0, kind=revolute_joint)
    links(2) = dh_link(d=0.2d0, kind=prismatic_joint)
    call robot%initialize(links, tool=rigid_pose([0.1d0,0.0d0,0.0d0]))
    joint_q = [0.3d0, 0.1d0]       ! radians, then meters
    joint_speed = [0.0d0, 0.0d0]
    poses = robot%forward(joint_q)
    print *, "Tool position:", poses(3)%position

    ! Illustrative mass properties: inertia about each center of mass.
    bodies(1)%mass = 2.0d0
    bodies(2)%mass = 1.0d0
    bodies(1)%inertia = reshape([0.2d0,0.0d0,0.0d0, &
        0.0d0,0.3d0,0.0d0, 0.0d0,0.0d0,0.3d0], [3,3])
    bodies(2)%inertia = reshape([0.1d0,0.0d0,0.0d0, &
        0.0d0,0.1d0,0.0d0, 0.0d0,0.0d0,0.1d0], [3,3])
    body_poses(1)%position = [-0.5d0,0.0d0,0.0d0]
    ! body_poses(2) is identity: body 2 uses DH frame 2.
    call robot%build_mechanism(bodies, [0.0d0,0.0d0,-9.81d0], &
        assembly, body_poses)

    ! Each DH joint contributes one scalar coordinate, in row order.
    call solver%assemble(assembly, model, joint_q, [1,2], joint_q, &
        joint_speed, state, velocity, status)
    if (status /= SOLVE_SUCCESS) error stop "initialization failed"
    call solve_linkage(model, [0.0d0,0.01d0,0.02d0], &
        state, velocity, history, result)
    if (result%code /= SOLVE_SUCCESS) error stop "dynamics solve failed"
    force = history%joint_force_history(1)
    print *, "Initial joint 1 force:", force(1,:)
end program
```

`build_mechanism` also accepts optional `elements` and `motions` arrays with
the same meanings as `mechanism%initialize`. Joint and body IDs are the DH
row numbers; ground is body 0 and its base attachment is frame 1. Existing
attachment frames supplied in each `rigid_body` are preserved. If body $i$
had $m$ frames, the builder appends its incoming joint frame at $m+1$ and
its outgoing DH frame at $m+2$; these IDs can be used by distance-mounted
elements. The tool pose is not automatically added as a body attachment; add
one to the input body's frames if a load needs it. Torsional elements can use
a revolute joint's row number as their `hinge` ID. Existing kernel limitations
on force-element and prescribed-motion mounts still apply.

For the kernel mapping, let $X_i$ be `body_poses(i)` (identity by default) and
$C_i = A_i(0)$. The parent attachment is DH frame $i-1$ expressed in the
parent body ($X_{i-1}^{-1}$), except that the first parent attachment is
`base` in ground. The child attachment is $X_i^{-1} C_i^{-1}$. The kernel
inserts its local-z joint motion between these attachments, yielding the same
body poses as DH forward kinematics. This also makes zero joint displacement
correspond to $q_i = 0$, including nonzero DH offsets.
As with other spatial revolute joints in the kernel, reported hinge angles
and hinge-mounted laws use a periodic angle; they do not track full turns.

## Scope and validation

The chain must contain at least one row and only revolute or prismatic joints.
Inputs must be finite; pose orientations must be valid; array lengths must
match the chain. Invalid inputs terminate with `error stop`, following the
kernel construction API. Reinitializing a chain resets omitted base and tool
poses to identity. A built mechanism is an independent snapshot; rebuild it
after changing the chain or body properties.

This first interface models fixed-base serial chains only. It does not yet
provide modified DH, inverse kinematics, a robotics Jacobian, joint limits,
branching or closed-loop construction. Use the existing kernel interfaces for
more general mechanisms and see the [solver guide](../../kernel/solvers/README.md)
for initialization, integration and reaction conventions.