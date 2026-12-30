# Robotics: Denavit-Hartenberg chains

`dh_chain` describes a fixed-base, serial robot using **standard or modified**
Denavit-Hartenberg (DH) parameters. It computes forward kinematics without
requiring mass properties. Given physical bodies, it can also construct a
regular LINKAGE `mechanism` for spatial initialization, dynamics and joint
load recovery. The lower-level kernel remains available for more general
topologies.

## Choosing a convention

The convention applies to the **whole chain**. Standard DH is the default;
select modified DH explicitly with `convention=DH_MODIFIED` when initializing
the chain. `DH_STANDARD` is also available for an explicit standard selection.
The same `dh_link` fields are used in both cases, but their frame indices and
transform order differ. A table written for one convention must not simply be
relabelled as the other: describe the same hardware using frames and base/tool
transforms consistent with the chosen convention.

| Row `i` | Standard DH | Modified DH |
| --- | --- | --- |
| `a`, `alpha` | $a_i$, $\alpha_i$, along and about $x_i$ | $a_{i-1}$, $\alpha_{i-1}$, along and about $x_{i-1}$ |
| `d`, `theta` | $d_i$, $\theta_i$, along and about $z_{i-1}$ | $d_i$, $\theta_i$, along and about $z_i$ |
| Transform order | z rotation, z translation, x translation, x rotation | x translation, x rotation, z rotation, z translation |

Both use right-handed frames, signed lengths and right-hand angles. The
coordinate $q_i$ adds to `theta` for a revolute row or to `d` for a
prismatic row; both fields otherwise describe the zero-coordinate offsets.

For example, with $a=L$, $\theta=\pi/2$, and the other row parameters zero,
the standard row's origin is $(0,L,0)$ while the modified row's is $(L,0,0)$.
The rows have the same orientation but different frame origins.

## Standard DH frame assignment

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

## Modified DH frame assignment

![Spatial modified DH geometry showing both frames and all four parameters](dh-modified-geometry.svg)

In this convention, $x_{i-1}$ lies along the common normal from
$z_{i-1}$ to $z_i$. Point $P$ is its intersection with $z_i$. The diagram
shows one row at $q_i=0$; dashed or translated axes compare directions
without changing their orientations.

| Member | Modified-DH meaning in row `i` | Units |
| --- | --- | --- |
| `a` | $a_{i-1}$: signed distance from $O_{i-1}$ to $P$ along $x_{i-1}$ | length |
| `alpha` | $\alpha_{i-1}$: signed angle from $z_{i-1}$ to $z_i$ about $+x_{i-1}$ | radians |
| `d` | $d_i$: signed distance from $P$ to $O_i$ along $z_i$ | length |
| `theta` | $\theta_i$: signed angle from $x_{i-1}$ to $x_i$ about $+z_i$ | radians |
| `kind` | `revolute_joint` or `prismatic_joint` | — |

The transform from frame $i$ to frame $i-1$ is

$$
A_i(q_i) = T_x(a_{i-1})\,R_x(\alpha_{i-1})\,
           R_z(\theta_i+\delta\theta_i)\,T_z(d_i+\delta d_i).
$$

The coordinate offsets $(\delta\theta_i,\delta d_i)$ follow the same
revolute/prismatic rule as standard DH. With $c_\theta$, $s_\theta$ and
$D$ defined above, and $c_\alpha=\cos\alpha_{i-1}$,
$s_\alpha=\sin\alpha_{i-1}$, the matrix is

$$
A_i =
\begin{bmatrix}
c_\theta & -s_\theta & 0 & a_{i-1} \\
c_\alpha s_\theta & c_\alpha c_\theta & -s_\alpha & -D s_\alpha \\
s_\alpha s_\theta & s_\alpha c_\theta & c_\alpha & D c_\alpha \\
0 & 0 & 0 & 1
\end{bmatrix}.
$$

The first row's $a_0$ and $\alpha_0$ may be nonzero. For example:

```fortran
type(dh_link) :: links(2)
type(dh_chain) :: robot

links(1) = dh_link(a=0.25d0, alpha=0.4d0, d=0.1d0, &
    theta=0.3d0, kind=revolute_joint)
links(2) = dh_link(a=0.5d0, alpha=-0.2d0, kind=prismatic_joint)
call robot%initialize(links, convention=DH_MODIFIED)
```

In row 1, `a` and `alpha` are $a_0$ and $\alpha_0$; in row 2 they are
$a_1$ and $\alpha_1$. `base` remains frame 0 in world coordinates and
`tool` remains relative to the final DH frame.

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
attachment frames supplied in each `rigid_body` are preserved. For either
convention, if body $i$ had $m$ frames, the builder appends its incoming
joint frame at $m+1$ and its DH frame at $m+2$; these IDs can be used by
distance-mounted elements. For modified DH, each body except the last also
gets the next joint's parent attachment at $m+3$. Ground frame 1 remains the
base pose; modified DH appends the first joint's parent attachment as ground
frame 2. Standard DH still connects joint 1 to ground frame 1. The tool pose
is not automatically added as a body attachment; add
one to the input body's frames if a load needs it. Torsional elements can use
a revolute joint's row number as their `hinge` ID. Existing kernel limitations
on force-element and prescribed-motion mounts still apply.

## Inverse kinematics

`solve_ik` finds a **local** solution from a supplied seed for the tool pose in
world coordinates. It works with either DH convention, including base and tool
offsets. Full-pose and position-only tasks can be underdetermined or
overdetermined. Revolute coordinates remain unwrapped, and different seeds may
converge to different solutions.

The residual combines world position error and the shortest rotation vector
between current and target orientations. The angular component is weighted by
the ratio of the two tolerances; convergence requires each enabled error norm
to satisfy its own tolerance. Quaternion signs represent the same orientation.
The numerical damped least-squares iteration enforces bounds at each trial; it
does not merely clip the final answer. It is local and can stagnate at a
singularity, a bound, or a non-solution. Failure does **not** prove that the
target is globally unreachable or that no other branch exists.

Pass the same kernel force elements used by `build_mechanism` to `solve_ik`.
Each joint-mounted `compliant_stop` contact threshold is treated as a hard IK
bound; other force laws are ignored. Multiple stops on one side intersect.
Stiffness and damping affect dynamics, not the IK bound: even a zero-stiffness
stop supplies a threshold when passed to IK. A seed outside any bound is
rejected, not projected. Stop mounts and parameters must be valid; a
distance-mounted stop cannot define a DH coordinate bound.

These are **planning bounds**, not rigid dynamical constraints. The compliant
stops allow penetration during simulation. Moreover, spatial revolute stops
measure a principal angle in $[-\pi,\pi]$, while IK uses unwrapped coordinates.
Revolute stop thresholds must lie strictly inside that interval, and users
must choose coordinates and trajectories on the same principal branch without
crossing its cut. IK does not enforce the branch cut itself.

```fortran
type(dh_chain) :: robot
type(dh_link) :: links(2)
type(force_element) :: stops(2)
type(rigid_pose), allocatable :: poses(:)
type(ik_options) :: settings
type(ik_result) :: solution

links(1) = dh_link(a=1.0d0)
links(2) = dh_link(a=0.5d0)
call robot%initialize(links)
stops(1) = force_element(hinge=1, &
    law=compliant_stop(limit=-1.0d0, stiffness=1000.0d0, upper=.false.))
stops(2) = force_element(hinge=1, &
    law=compliant_stop(limit=1.0d0, stiffness=1000.0d0))
poses = robot%forward([0.3d0,-0.5d0])
settings%position_only = .true.
solution = solve_ik(robot, poses(3), [0.0d0,0.0d0], settings, stops)
if (solution%status /= SOLVE_SUCCESS) error stop "IK did not converge"
print *, solution%coordinates, solution%position_error
```

`ik_options` defaults to full-pose, position and orientation tolerances of
$10^{-8}$ in model length units and radians, and 200 iterations. `ik_result`
reports `status`, `iterations`, `position_error`, `orientation_error` and the
last feasible `coordinates`. Invalid inputs return `SOLVE_INVALID_INPUT` and
leave coordinates unallocated. Iteration failure returns
`SOLVE_NO_CONVERGENCE`; a failed linear solve returns `SOLVE_SINGULAR`.
For position-only solves, the orientation error is reported but not used for
convergence. The target pose must still contain a valid orientation.

For the **standard** kernel mapping, let $X_i$ be `body_poses(i)` (identity
by default) and $C_i = A_i(0)$. The parent attachment is DH frame $i-1$ expressed in the
parent body ($X_{i-1}^{-1}$), except that the first parent attachment is
`base` in ground. The child attachment is $X_i^{-1} C_i^{-1}$. The kernel
inserts its local-z joint motion between these attachments.

For **modified** DH, define $N_i=T_x(a_{i-1})R_x(\alpha_{i-1})$ and
$Z_i=R_z(\theta_i)T_z(d_i)$. The parent attachment on body $i-1$ is
$X_{i-1}^{-1}N_i$ and the child attachment is $X_i^{-1}Z_i^{-1}$. The first
parent attachment is $BN_1$ in ground, where $B$ is `base`. Thus the kernel
places joint motion $M_i(q_i)$ between the fixed factors:

$$
A_i(q_i) = N_i M_i(q_i) Z_i.
$$

Both mappings yield the same body poses as their DH forward kinematics, and
zero joint displacement corresponds to $q_i = 0$, including nonzero offsets.
As with other spatial revolute joints in the kernel, reported hinge angles
and hinge-mounted laws use a periodic angle; they do not track full turns.

## Scope and validation

The chain must contain at least one row and only revolute or prismatic joints.
Inputs must be finite; pose orientations must be valid; array lengths must
match the chain. Invalid inputs or an unknown convention terminate with
`error stop`, following the kernel construction API. Reinitializing a chain
resets omitted base and tool poses to identity and the omitted convention to
`DH_STANDARD`. A built mechanism is an independent snapshot; rebuild it after
changing the chain or body properties.

This interface models fixed-base serial chains only. It does not yet
provide a public robotics Jacobian, branching or closed-loop construction.
Use the existing kernel interfaces for
more general mechanisms and see the [solver guide](../../kernel/solvers/README.md)
for initialization, integration and reaction conventions.