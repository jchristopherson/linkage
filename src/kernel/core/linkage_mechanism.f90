! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_mechanism
    !! Solver-independent multibody topology. Vertices are moving bodies
    !! plus ground (zero); edges retain their original joint identifiers.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_joints, only : joint
    use linkage_elements, only : force_element, motion_constraint, element_set
    implicit none
    private
    public :: mechanism

    type :: mechanism
        !! An owned snapshot of the physical model. Reinitialize to change
        !! geometry; integration state and solver workspaces live elsewhere.
        private
        type(rigid_body), allocatable, dimension(:) :: bodies
        type(rigid_pose), allocatable, dimension(:) :: ground
        type(joint), allocatable, dimension(:) :: joints
        real(real64) :: gravity(3) = 0.0d0
        integer, allocatable, dimension(:) :: cuts
        integer :: rows = 0
        type(element_set) :: elements
    contains
        procedure :: initialize
        procedure :: body_count
        procedure :: joint_count
        procedure :: constraint_count
        procedure :: get_body
        procedure :: get_joint
        procedure :: get_frame
        procedure :: get_gravity
        procedure :: get_elements
        procedure :: closure_joints
        procedure :: relative_pose
    end type

contains
! ------------------------------------------------------------------------------
    subroutine initialize(this, bodies, joints, ground, gravity, elements, &
        motions)
        !! Copy the model in input order. Invalid body properties, poses,
        !! joint kinds, indices, self-connections or gravity cause error stop.
        !! Floating components are permitted. No assembly state is assumed.
        class(mechanism), intent(inout) :: this
            !! Model to replace, including its previous topology.
        type(rigid_body), intent(in), dimension(:) :: bodies
            !! Nonempty moving-body list with body-local attachment poses.
        type(joint), intent(in), dimension(:) :: joints
            !! Directed connections. An empty list denotes free bodies.
        type(rigid_pose), intent(in), dimension(:) :: ground
            !! Fixed attachment poses in world coordinates; may be empty.
        real(real64), intent(in) :: gravity(3)
            !! Uniform world acceleration in model length/time squared.
        type(force_element), intent(in), optional, dimension(:) :: elements
            !! Applied loads in output order.
        type(motion_constraint), intent(in), optional, dimension(:) :: motions
            !! Prescribed motions, reported after the applied loads.
        integer :: i, a, b, count, parent(0:size(bodies))
        integer :: cut(size(joints)), frames(0:size(bodies))

        if (size(bodies) == 0) error stop "mechanism: no moving bodies"
        if (.not.all(ieee_is_finite(gravity))) &
            error stop "mechanism: nonfinite gravity"
        do i = 1, size(ground)
            call ground(i)%validate()
        end do
        frames = 0
        frames(0) = size(ground)
        do i = 1, size(bodies)
            call bodies(i)%validate()
            if (allocated(bodies(i)%frames)) frames(i) = size(bodies(i)%frames)
        end do

        ! Grow a spanning forest in joint order. An edge within an existing
        ! component closes one independent graph cycle, not necessarily an
        ! independent set of mechanical constraints.
        parent = [(i, i = 0, size(bodies))]
        count = 0
        this%rows = 0
        do i = 1, size(joints)
            a = joints(i)%body_a
            b = joints(i)%body_b
            if (min(a,b) < 0 .or. max(a,b) > size(bodies) .or. a == b) &
                error stop "mechanism: invalid joint bodies"
            if (joints(i)%frame_a < 1 .or. joints(i)%frame_a > frames(a) &
                .or. joints(i)%frame_b < 1 .or. &
                joints(i)%frame_b > frames(b)) &
                error stop "mechanism: invalid attachment index"
            this%rows = this%rows + joints(i)%constraint_count()
            a = root(parent, a)
            b = root(parent, b)
            if (a == b) then
                count = count + 1
                cut(count) = i
            else
                parent(b) = a
            end if
        end do
        this%cuts = cut(:count)
        this%bodies = bodies
        this%ground = ground
        this%joints = joints
        this%gravity = gravity
        this%elements = element_set()
        call this%elements%compile_elements( &
            elements, motions, bodies, ground, joints, this%rows)
    end subroutine

! ------------------------------------------------------------------------------
    function get_elements(this) result(elements)
        !! Copy the compiled element equations without changing topology.
        class(mechanism), intent(in) :: this
            !! Source assembly.
        type(element_set) :: elements
        elements = this%elements
    end function

! ------------------------------------------------------------------------------
    integer function root(parent, vertex) result(id)
        !! Find a component representative, shortening the path on each visit.
        integer, intent(inout), dimension(0:) :: parent
            !! Forest links including ground. Each root is its own parent.
        integer, intent(in) :: vertex
            !! Valid body identifier, including zero.

        id = vertex
        do while (parent(id) /= id)
            parent(id) = parent(parent(id))
            id = parent(id)
        end do
    end function

! ------------------------------------------------------------------------------
    integer function body_count(this) result(n)
        !! Return the moving-body count, or zero before initialization.
        class(mechanism), intent(in) :: this
            !! Model to inspect.
        n = 0
        if (allocated(this%bodies)) n = size(this%bodies)
    end function

! ------------------------------------------------------------------------------
    integer function joint_count(this) result(n)
        !! Return the joint count, or zero before initialization.
        class(mechanism), intent(in) :: this
            !! Model to inspect.
        n = 0
        if (allocated(this%joints)) n = size(this%joints)
    end function

! ------------------------------------------------------------------------------
    integer function constraint_count(this) result(n)
        !! Nominal spatial constraint rows, not the Jacobian rank.
        class(mechanism), intent(in) :: this
            !! Model to inspect; zero rows before initialization.
        n = this%rows
    end function

! ------------------------------------------------------------------------------
    function closure_joints(this) result(ids)
        !! Return the joint indices excluded from the spanning forest.
        !! An uninitialized model causes error stop.
        class(mechanism), intent(in) :: this
            !! Initialized mechanism.
        integer, allocatable, dimension(:) :: ids
            !! One index per independent graph cycle, empty for a tree.
        if (.not.allocated(this%cuts)) error stop "mechanism: not initialized"
        ids = this%cuts
    end function

! ------------------------------------------------------------------------------
    function get_body(this, id) result(body)
        !! Copy a moving body. Ground or an invalid index causes error stop.
        class(mechanism), intent(in) :: this
            !! Initialized mechanism.
        integer, intent(in) :: id
            !! One-based moving-body index.
        type(rigid_body) :: body
            !! Mass properties and a copy of all attachment frames.
        if (id < 1 .or. id > this%body_count()) &
            error stop "mechanism: invalid moving body"
        body = this%bodies(id)
    end function

! ------------------------------------------------------------------------------
    function get_joint(this, id) result(connection)
        !! Copy a joint. An invalid index causes error stop.
        class(mechanism), intent(in) :: this
            !! Initialized mechanism.
        integer, intent(in) :: id
            !! One-based joint index in input order.
        type(joint) :: connection
            !! Joint with its original A-to-B direction.
        if (id < 1 .or. id > this%joint_count()) &
            error stop "mechanism: invalid joint"
        connection = this%joints(id)
    end function

! ------------------------------------------------------------------------------
    function get_frame(this, body, id) result(frame)
        !! Look up an attachment. Invalid references cause error stop.
        class(mechanism), intent(in) :: this
            !! Initialized mechanism.
        integer, intent(in) :: body
            !! Moving-body index or zero for ground.
        integer, intent(in) :: id
            !! One-based frame index on the selected body.
        type(rigid_pose) :: frame
            !! Body-local pose, or world pose on ground.
        if (body < 0 .or. body > this%body_count() .or. id < 1) &
            error stop "mechanism: invalid frame reference"
        if (body == 0) then
            if (.not.allocated(this%ground)) &
                error stop "mechanism: not initialized"
            if (id > size(this%ground)) error stop "mechanism: ground index"
            frame = this%ground(id)
        else
            if (.not.allocated(this%bodies(body)%frames)) &
                error stop "mechanism: body has no frames"
            if (id > size(this%bodies(body)%frames)) &
                error stop "mechanism: body frame index"
            frame = this%bodies(body)%frames(id)
        end if
    end function

! ------------------------------------------------------------------------------
    function get_gravity(this) result(g)
        !! Return world gravity. Uninitialized mechanisms cause error stop.
        class(mechanism), intent(in) :: this
            !! Initialized mechanism.
        real(real64) :: g(3)
            !! Acceleration in model length/time squared.
        if (.not.allocated(this%bodies)) error stop "mechanism: not initialized"
        g = this%gravity
    end function

! ------------------------------------------------------------------------------
    function relative_pose(this, id, q) result(pose)
        !! Transform body B into body A through one joint, not a loop solve.
        !! Invalid indices or joint coordinates cause error stop.
        class(mechanism), intent(in) :: this
            !! Initialized mechanism.
        integer, intent(in) :: id
            !! One-based joint index.
        real(real64), intent(in), dimension(:) :: q
            !! Local joint coordinates in the order defined by joint%motion.
        type(rigid_pose) :: pose
            !! Pose of B's body origin and axes in A's body frame.
        type(joint) :: edge
        type(rigid_pose) :: a, b, moved

        edge = this%get_joint(id)
        a = this%get_frame(edge%body_a, edge%frame_a)
        b = this%get_frame(edge%body_b, edge%frame_b)
        moved = a%compose(edge%motion(q))
        pose = moved%compose(b%inverse())
    end function
! ------------------------------------------------------------------------------
end module
