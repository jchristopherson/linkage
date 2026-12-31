! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_dh
    !! Standard and modified Denavit-Hartenberg serial chains.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_quaternions, only : quaternion
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_joints, only : joint, revolute_joint, prismatic_joint
    use linkage_elements, only : force_element, motion_constraint
    use linkage_mechanism, only : mechanism
    implicit none
    private
    public :: dh_link, dh_chain, DH_STANDARD, DH_MODIFIED

    integer, parameter :: DH_STANDARD = 1
        !! Standard DH: Rz(theta) Tz(d) Tx(a) Rx(alpha).
    integer, parameter :: DH_MODIFIED = 2
        !! Modified DH: Tx(a) Rx(alpha) Rz(theta) Tz(d).

    type :: dh_link
        !! One DH row; q adds to theta for a revolute joint or d for a
        !! prismatic joint. The chain selects standard or modified order.
        real(real64) :: a = 0.0d0
            !! Signed common-normal distance: a_i standard, a_(i-1) modified.
        real(real64) :: alpha = 0.0d0
            !! Link twist in radians: alpha_i standard, alpha_(i-1) modified.
        real(real64) :: d = 0.0d0
            !! Zero-coordinate offset along the joint z axis, in length units.
        real(real64) :: theta = 0.0d0
            !! Zero-coordinate rotation about the joint z axis, in radians.
        integer :: kind = revolute_joint
            !! Either revolute_joint or prismatic_joint.
    end type

    type :: dh_chain
        !! Fixed-base serial chain. Initialization copies the DH rows.
        private
        type(dh_link), allocatable :: links(:)
            !! Rows in base-to-tool order.
        type(rigid_pose) :: base, tool
            !! Base in world and tool in the final DH frame, respectively.
        integer :: convention = DH_STANDARD
            !! Chain-wide DH convention.
    contains
        procedure :: initialize => dh_initialize
        procedure :: count => dh_count
        procedure :: get_link => dh_get_link
        procedure :: forward => dh_forward
        procedure :: build_mechanism => dh_build_mechanism
    end type

contains
    function dh_get_link(this, index) result(link)
        !! Return a copy of one DH row; an invalid index causes error stop.
        class(dh_chain), intent(in) :: this
            !! Initialized chain.
        integer, intent(in) :: index
            !! One-based row index.
        type(dh_link) :: link
            !! Copied row.

        if (index < 1 .or. index > this%count()) error stop "DH chain: invalid row"
        link = this%links(index)
    end function

    subroutine dh_initialize(this, links, base, tool, convention)
        !! Replace the chain. Angles are radians; lengths use consistent units.
        !! Empty rows, invalid joint kinds, nonfinite parameters or invalid
        !! base and tool poses or an unknown convention cause error stop.
        class(dh_chain), intent(inout) :: this
            !! Chain to initialize or replace.
        type(dh_link), intent(in) :: links(:)
            !! Nonempty DH rows in base-to-tool order.
        type(rigid_pose), intent(in), optional :: base, tool
            !! Base pose in world and tool pose in the final DH frame.
            !! Absent arguments default to identity, including on reinitialization.
        integer, intent(in), optional :: convention
            !! DH_STANDARD or DH_MODIFIED; absent defaults to DH_STANDARD,
            !! including on reinitialization.
        integer :: i

        if (size(links) == 0) error stop "DH chain: no links"
        do i = 1, size(links)
            if (links(i)%kind /= revolute_joint .and. &
                links(i)%kind /= prismatic_joint) &
                error stop "DH chain: invalid joint kind"
            if (.not.all(ieee_is_finite([links(i)%a, links(i)%alpha, &
                links(i)%d, links(i)%theta]))) &
                error stop "DH chain: nonfinite parameters"
        end do
        if (present(base)) call base%validate()
        if (present(tool)) call tool%validate()
        if (present(convention)) then
            if (convention /= DH_STANDARD .and. convention /= DH_MODIFIED) &
                error stop "DH chain: invalid convention"
        end if
        this%links = links
        this%base = rigid_pose()
        this%tool = rigid_pose()
        this%convention = DH_STANDARD
        if (present(base)) this%base = base
        if (present(tool)) this%tool = tool
        if (present(convention)) this%convention = convention
    end subroutine

    function dh_count(this) result(n)
        !! Number of links, or zero before initialization.
        class(dh_chain), intent(in) :: this
            !! Chain to inspect.
        integer :: n
            !! Number of DH rows.
        n = 0
        if (allocated(this%links)) n = size(this%links)
    end function

    function dh_forward(this, coordinates) result(poses)
        !! World poses of DH frames 1..n followed by the tool frame.
        !! Uninitialized chains, incorrect coordinate counts, nonfinite input
        !! or unrepresentable resulting poses cause error stop.
        class(dh_chain), intent(in) :: this
            !! Initialized chain.
        real(real64), intent(in) :: coordinates(:)
            !! One signed coordinate per row, in radians or length units.
        type(rigid_pose), allocatable :: poses(:)
            !! n+1 poses in world coordinates, with the tool last.
        type(rigid_pose) :: previous, step
        integer :: i, n

        n = this%count()
        if (n == 0) error stop "DH chain: not initialized"
        if (size(coordinates) /= n) error stop "DH chain: incorrect coordinate count"
        if (.not.all(ieee_is_finite(coordinates))) &
            error stop "DH chain: nonfinite coordinates"
        allocate(poses(n+1))
        previous = this%base
        do i = 1, n
            step = dh_transform(this%links(i), coordinates(i), this%convention)
            poses(i) = previous%compose(step)
            previous = poses(i)
        end do
        poses(n+1) = previous%compose(this%tool)
    end function

    function dh_transform(link, coordinate, convention) result(pose)
        !! Construct one DH transform at the given coordinate.
        type(dh_link), intent(in) :: link
            !! Constant parameters and joint kind.
        real(real64), intent(in) :: coordinate
            !! Revolute angle or prismatic displacement added to the offset.
        integer, intent(in) :: convention
            !! Validated chain-wide convention.
        type(rigid_pose) :: pose
            !! DH frame i relative to frame i-1.
        type(rigid_pose) :: axial, normal

        axial = dh_axial(link, coordinate)
        normal = dh_normal(link)
        if (convention == DH_STANDARD) then
            pose = axial%compose(normal)
        else
            pose = normal%compose(axial)
        end if
    end function

    function dh_axial(link, coordinate) result(pose)
        !! Construct the transform about and along the joint z axis.
        type(dh_link), intent(in) :: link
            !! Constant joint offsets and kind.
        real(real64), intent(in) :: coordinate
            !! Revolute angle or prismatic displacement added to the offset.
        type(rigid_pose) :: pose
            !! Rotation and translation about and along z.
        real(real64) :: theta, d
        real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]

        theta = link%theta
        d = link%d
        if (link%kind == revolute_joint) theta = theta + coordinate
        if (link%kind == prismatic_joint) d = d + coordinate
        if (.not.ieee_is_finite(theta) .or. .not.ieee_is_finite(d)) &
            error stop "DH chain: coordinate overflow"
        pose%position = [0.0d0, 0.0d0, d]
        pose%orientation = quaternion(theta, z)
        call pose%validate()
    end function

    function dh_normal(link) result(pose)
        !! Construct the fixed transform along and about the common normal.
        type(dh_link), intent(in) :: link
            !! Constant link length and twist.
        type(rigid_pose) :: pose
            !! Translation and rotation along and about x.
        real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]

        pose%position = [link%a, 0.0d0, 0.0d0]
        pose%orientation = quaternion(link%alpha, x)
        call pose%validate()
    end function

    subroutine dh_build_mechanism(this, bodies, gravity, assembly, &
        body_poses, elements, motions)
        !! Copy physical properties and append incoming/outgoing attachments.
        !! body_poses(i) maps body coordinates to DH frame i; identity if absent.
        !! Existing body attachment IDs are preserved. For a body with m
        !! existing frames, incoming and DH-frame IDs are m+1 and m+2.
        !! Modified DH appends the next joint's parent attachment at m+3
        !! on each body except the last, and uses ground frame 2 for joint 1.
        !! Invalid input or an uninitialized chain causes error stop.
        class(dh_chain), intent(in) :: this
            !! Initialized chain.
        type(rigid_body), intent(in) :: bodies(:)
            !! One physical body per link; mass properties are in body axes.
        real(real64), intent(in) :: gravity(3)
            !! Uniform acceleration in world axes.
        type(mechanism), intent(inout) :: assembly
            !! Physical mechanism to replace, with joints in DH row order.
        type(rigid_pose), intent(in), optional :: body_poses(:)
            !! Body origins and axes relative to their corresponding DH frames.
        type(force_element), intent(in), optional :: elements(:)
            !! Existing kernel force elements, indexed in the resulting model.
        type(motion_constraint), intent(in), optional :: motions(:)
            !! Existing kernel prescribed motions, indexed in the resulting model.
        type(rigid_body), allocatable :: physical(:)
        type(rigid_pose), allocatable :: offsets(:)
        type(rigid_pose) :: incoming, outgoing, zero, parent, ground(2)
        type(joint), allocatable :: joints(:)
        integer, allocatable :: incoming_id(:), parent_id(:)
        integer :: i, n, m, ground_joint

        n = this%count()
        if (n == 0) error stop "DH chain: not initialized"
        if (size(bodies) /= n) error stop "DH chain: incorrect body count"
        allocate(offsets(n), physical(n), joints(n), incoming_id(n), parent_id(n))
        if (present(body_poses)) then
            if (size(body_poses) /= n) error stop "DH chain: incorrect body pose count"
            offsets = body_poses
        end if
        physical = bodies
        ground(1) = this%base
        ground_joint = 1
        if (this%convention == DH_MODIFIED) then
            parent = dh_normal(this%links(1))
            ground(2) = this%base%compose(parent)
            ground_joint = 2
        end if
        joints(1) = joint(this%links(1)%kind, 0, 1, ground_joint, 1)
        do i = 1, n
            call offsets(i)%validate()
            outgoing = offsets(i)%inverse()
            if (this%convention == DH_STANDARD) then
                zero = dh_transform(this%links(i), 0.0d0, DH_STANDARD)
            else
                zero = dh_axial(this%links(i), 0.0d0)
            end if
            incoming = outgoing%compose(zero%inverse())
            m = 0
            if (allocated(physical(i)%frames)) then
                if (lbound(physical(i)%frames, 1) /= 1) &
                    error stop "DH chain: attachment indices must start at one"
                m = size(physical(i)%frames)
                physical(i)%frames = [physical(i)%frames, incoming, outgoing]
            else
                physical(i)%frames = [incoming, outgoing]
            end if
            incoming_id(i) = m + 1
            parent_id(i) = m + 2
            if (this%convention == DH_MODIFIED .and. i < n) then
                parent = dh_normal(this%links(i+1))
                parent = outgoing%compose(parent)
                physical(i)%frames = [physical(i)%frames, parent]
                parent_id(i) = m + 3
            end if
        end do
        joints(1)%frame_b = incoming_id(1)
        do i = 2, n
            joints(i) = joint(this%links(i)%kind, i-1, i, &
                parent_id(i-1), incoming_id(i))
        end do
        call assembly%initialize(physical, joints, ground(:ground_joint), gravity, &
            elements, motions)
    end subroutine
end module
