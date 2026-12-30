! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_dh
    !! Standard Denavit-Hartenberg serial chains and kernel conversion.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_quaternions, only : quaternion, operator(*)
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_joints, only : joint, revolute_joint, prismatic_joint
    use linkage_elements, only : force_element, motion_constraint
    use linkage_mechanism, only : mechanism
    implicit none
    private
    public :: dh_link, dh_chain

    type :: dh_link
        !! A_i(q) = Rz(theta) Tz(d) Tx(a) Rx(alpha), with q added to
        !! theta for a revolute joint or d for a prismatic joint.
        real(real64) :: a = 0.0d0
            !! Signed common-normal distance, in length units.
        real(real64) :: alpha = 0.0d0
            !! Rotation about x_i from z_(i-1) to z_i, in radians.
        real(real64) :: d = 0.0d0
            !! Zero-coordinate offset along z_(i-1), in length units.
        real(real64) :: theta = 0.0d0
            !! Zero-coordinate rotation about z_(i-1), in radians.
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
    contains
        procedure :: initialize => dh_initialize
        procedure :: count => dh_count
        procedure :: forward => dh_forward
        procedure :: build_mechanism => dh_build_mechanism
    end type

contains
    subroutine dh_initialize(this, links, base, tool)
        !! Replace the chain. Angles are radians; lengths use consistent units.
        !! Empty rows, invalid joint kinds, nonfinite parameters or invalid
        !! base and tool poses cause error stop.
        class(dh_chain), intent(inout) :: this
            !! Chain to initialize or replace.
        type(dh_link), intent(in) :: links(:)
            !! Nonempty standard-DH rows in base-to-tool order.
        type(rigid_pose), intent(in), optional :: base, tool
            !! Base pose in world and tool pose in the final DH frame.
            !! Absent arguments default to identity, including on reinitialization.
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
        this%links = links
        this%base = rigid_pose()
        this%tool = rigid_pose()
        if (present(base)) this%base = base
        if (present(tool)) this%tool = tool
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
            step = dh_transform(this%links(i), coordinates(i))
            poses(i) = previous%compose(step)
            previous = poses(i)
        end do
        poses(n+1) = previous%compose(this%tool)
    end function

    function dh_transform(link, coordinate) result(pose)
        !! Construct one standard-DH transform at the given coordinate.
        type(dh_link), intent(in) :: link
            !! Constant parameters and joint kind.
        real(real64), intent(in) :: coordinate
            !! Revolute angle or prismatic displacement added to the offset.
        type(rigid_pose) :: pose
            !! DH frame i relative to frame i-1.
        real(real64) :: theta, d
        real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]
        real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]

        theta = link%theta
        d = link%d
        if (link%kind == revolute_joint) theta = theta + coordinate
        if (link%kind == prismatic_joint) d = d + coordinate
        if (.not.ieee_is_finite(theta) .or. .not.ieee_is_finite(d)) &
            error stop "DH chain: coordinate overflow"
        pose%position = [link%a*cos(theta), link%a*sin(theta), d]
        pose%orientation = quaternion(theta, z) * quaternion(link%alpha, x)
        call pose%validate()
    end function

    subroutine dh_build_mechanism(this, bodies, gravity, assembly, &
        body_poses, elements, motions)
        !! Copy physical properties and append incoming/outgoing attachments.
        !! body_poses(i) maps body coordinates to DH frame i; identity if absent.
        !! Existing body attachment IDs are preserved. For a body with m
        !! existing frames, incoming and outgoing IDs are m+1 and m+2.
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
        type(rigid_pose) :: incoming, outgoing, zero
        type(joint), allocatable :: joints(:)
        integer, allocatable :: incoming_id(:), outgoing_id(:)
        integer :: i, n, m

        n = this%count()
        if (n == 0) error stop "DH chain: not initialized"
        if (size(bodies) /= n) error stop "DH chain: incorrect body count"
        allocate(offsets(n), physical(n), joints(n), incoming_id(n), outgoing_id(n))
        if (present(body_poses)) then
            if (size(body_poses) /= n) error stop "DH chain: incorrect body pose count"
            offsets = body_poses
        end if
        physical = bodies
        do i = 1, n
            call offsets(i)%validate()
            outgoing = offsets(i)%inverse()
            zero = dh_transform(this%links(i), 0.0d0)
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
            outgoing_id(i) = m + 2
        end do
        joints(1) = joint(this%links(1)%kind, 0, 1, 1, incoming_id(1))
        do i = 2, n
            joints(i) = joint(this%links(i)%kind, i-1, i, &
                outgoing_id(i-1), incoming_id(i))
        end do
        call assembly%initialize(physical, joints, [this%base], gravity, &
            elements, motions)
    end subroutine
end module
