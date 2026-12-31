! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_planar_builder
    !! The topology shared by planar linkage builders. Points, links, joints
    !! and loads are described in the world xy plane, then compiled into a
    !! physical mechanism. Derived types decide where the points finally lie.
    use iso_fortran_env, only : real64
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_quaternions, only : quaternion, operator(*)
    use linkage_joints, only : joint, revolute_joint, prismatic_joint
    use linkage_elements, only : force_element, force_law, linear_spring, &
        motion_constraint, motion_profile
    use linkage_mechanism, only : mechanism
    use linkage_planar, only : planar_mechanism
    use linkage_nonlin_solvers, only : linkage_newton_solver
    use linkage_equations, only : SOLVE_SUCCESS, SOLVE_INVALID_INPUT
    implicit none
    private
    public :: planar_builder
    public :: PLANAR_GROUND

    integer, parameter :: PLANAR_GROUND = 0
        !! Link identifier of the fixed frame.

    type :: link_record
        integer, allocatable, dimension(:) :: points
        real(real64) :: mass = 0.0d0
        real(real64), allocatable :: inertia
        real(real64), allocatable, dimension(:) :: center
    end type

    type :: joint_record
        integer :: kind = revolute_joint
        integer :: link_a = 0
        integer :: link_b = 0
        integer :: point = 0
        real(real64) :: angle = 0.0d0
        logical :: from_link = .false.
    end type

    type :: load_record
        !! For point mounts, the frame indices hold point IDs until compiled.
        type(force_element) :: element
        logical :: drawn_rest = .false.
        real(real64) :: stiffness = 0.0d0
    end type

    type, abstract :: planar_builder
        !! Identifiers are returned in the order items are added. Joint IDs
        !! are the joint indices of the compiled mechanism, and link IDs are
        !! its body indices. Invalid identifiers cause error stop.
        private
        real(real64), allocatable, dimension(:,:) :: points
        type(link_record), allocatable, dimension(:) :: links
        type(joint_record), allocatable, dimension(:) :: joints
        type(load_record), allocatable, dimension(:) :: loads
        type(motion_constraint), allocatable, dimension(:) :: drivers
        real(real64) :: gravity(2) = 0.0d0
    contains
        procedure :: add_point
        procedure :: set_point
        procedure :: get_points
        procedure :: add_link
        procedure :: add_revolute
        procedure :: add_slider
        procedure :: add_spring
        procedure :: add_force
        procedure :: add_joint_force
        procedure :: add_driver
        procedure :: add_actuator
        procedure :: driver_element
        procedure :: set_gravity
        procedure :: build
        procedure(point_resolver), deferred :: resolve_points
    end type

    abstract interface
        subroutine point_resolver(this, points, status)
            !! Supply the assembled point positions used by build.
            import :: planar_builder, real64
            class(planar_builder), intent(in) :: this
                !! Builder holding the specified points.
            real(real64), allocatable, intent(out), dimension(:,:) :: points
                !! World xy position of every point, 2 by point count.
            integer, intent(out) :: status
                !! SOLVE_SUCCESS or a SOLVE_* failure.
        end subroutine
    end interface

contains
! ------------------------------------------------------------------------------
    integer function add_point(this, position) result(id)
        !! Add a world point, such as a pivot or a link end.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        real(real64), intent(in) :: position(2)
            !! World xy coordinates in model length units.

        if (.not.allocated(this%points)) allocate(this%points(2,0))
        id = size(this%points, 2) + 1
        this%points = reshape([this%points, position], [2, id])
    end function

! ------------------------------------------------------------------------------
    subroutine set_point(this, id, position)
        !! Move an existing point; the next build uses the new position.
        class(planar_builder), intent(inout) :: this
            !! Builder to change.
        integer, intent(in) :: id
            !! Point identifier.
        real(real64), intent(in) :: position(2)
            !! New world xy coordinates.

        call check_point(this, id)
        this%points(:,id) = position
    end subroutine

! ------------------------------------------------------------------------------
    function get_points(this) result(points)
        !! Copy the specified point positions, 2 by point count.
        class(planar_builder), intent(in) :: this
            !! Builder to inspect.
        real(real64), allocatable, dimension(:,:) :: points

        allocate(points(2,0))
        if (allocated(this%points)) points = this%points
    end function

! ------------------------------------------------------------------------------
    integer function add_link( &
        this, points, mass, inertia, center_of_mass, local_center) result(id)
        !! Add a moving rigid link. Its body frame has the origin at the mass
        !! center and x directed from the first point toward the second.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in), dimension(:) :: points
            !! At least one point ID describing the link's shape.
        real(real64), intent(in) :: mass
            !! Positive mass.
        real(real64), intent(in), optional :: inertia
            !! Moment of inertia about z at the mass center. Required unless
            !! the link has two points, which default to a uniform slender bar.
        real(real64), intent(in), optional :: center_of_mass(2)
            !! World position of the mass center with the points as specified.
            !! Defaults to the mean of the points. It stays fixed in the link
            !! if the points are later moved by a resolver.
        real(real64), intent(in), optional :: local_center(2)
            !! Mass center in link axes, measured from the first point with x
            !! toward the second. Independent of where the points are
            !! specified; do not give it with center_of_mass.
        type(link_record) :: record
        integer :: i

        if (size(points) == 0) error stop "planar builder: link without points"
        do i = 1, size(points)
            call check_point(this, points(i))
        end do
        if (size(points) /= 2 .and. .not.present(inertia)) &
            error stop "planar builder: link inertia required"
        if (present(center_of_mass) .and. present(local_center)) &
            error stop "planar builder: two mass centers given"
        record%points = points
        record%mass = mass
        if (present(local_center)) record%center = local_center
        if (present(inertia)) record%inertia = inertia
        if (present(center_of_mass)) then
            ! Kept in link coordinates so it follows the link.
            record%center = to_local( &
                center_of_mass - this%points(:,points(1)), &
                link_angle(this%points, points) &
            )
        end if
        if (.not.allocated(this%links)) allocate(this%links(0))
        this%links = [this%links, record]
        id = size(this%links)
    end function

! ------------------------------------------------------------------------------
    integer function add_revolute(this, link_a, link_b, point) result(id)
        !! Pin two links together. The joint angle is the rotation of B
        !! relative to A, measured from the built pose.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: link_a
            !! Reference link, or PLANAR_GROUND.
        integer, intent(in) :: link_b
            !! Other link, or PLANAR_GROUND.
        integer, intent(in) :: point
            !! Pin location.

        id = append_joint(this, &
            joint_record(revolute_joint, link_a, link_b, point))
    end function

! ------------------------------------------------------------------------------
    integer function add_slider( &
        this, link_a, link_b, point, angle, from_link) result(id)
        !! Add a prismatic joint. The slide is the displacement of B relative
        !! to A along the axis, measured from the built pose. The links keep
        !! their relative orientation.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: link_a
            !! Guide link, or PLANAR_GROUND. The axis turns with this link.
        integer, intent(in) :: link_b
            !! Sliding link, or PLANAR_GROUND.
        integer, intent(in) :: point
            !! A location on the slide axis.
        real(real64), intent(in) :: angle
            !! Direction of positive slide, radians from world x as built.
        logical, intent(in), optional :: from_link
            !! If true, measure angle from the x axis of link_a instead.
        logical :: relative

        relative = .false.
        if (present(from_link)) relative = from_link
        id = append_joint(this, joint_record( &
            prismatic_joint, link_a, link_b, point, angle, relative))
    end function

! ------------------------------------------------------------------------------
    integer function append_joint(this, record) result(id)
        !! Validate the identifiers and store a joint.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        type(joint_record), intent(in) :: record
            !! Joint description.

        call check_link(this, record%link_a)
        call check_link(this, record%link_b)
        call check_point(this, record%point)
        if (record%link_a == record%link_b) &
            error stop "planar builder: joint connects a link to itself"
        if (.not.allocated(this%joints)) allocate(this%joints(0))
        this%joints = [this%joints, record]
        id = size(this%joints)
    end function

! ------------------------------------------------------------------------------
    integer function add_spring( &
        this, link_a, point_a, link_b, point_b, stiffness, rest) result(id)
        !! Add a linear spring between points on two different links.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: link_a
            !! First link, or PLANAR_GROUND.
        integer, intent(in) :: point_a
            !! Attachment on the first link.
        integer, intent(in) :: link_b
            !! Second link, or PLANAR_GROUND.
        integer, intent(in) :: point_b
            !! Attachment on the second link.
        real(real64), intent(in) :: stiffness
            !! Force per unit length.
        real(real64), intent(in), optional :: rest
            !! Free length; defaults to the built distance, so no preload.
        type(load_record) :: record

        call check_mount(this, link_a, point_a, link_b, point_b)
        record%element = force_element(body_a=link_a, body_b=link_b, &
            frame_a=point_a, frame_b=point_b)
        record%stiffness = stiffness
        record%drawn_rest = .not.present(rest)
        if (present(rest)) call record%element%set_law( &
            linear_spring(stiffness=stiffness, rest=rest))
        id = append_load(this, record)
    end function

! ------------------------------------------------------------------------------
    integer function add_force(this, link_a, point_a, link_b, point_b, law) &
        result(id)
        !! Add any scalar force law acting along the line between two points.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: link_a
            !! First link, or PLANAR_GROUND.
        integer, intent(in) :: point_a
            !! Attachment on the first link.
        integer, intent(in) :: link_b
            !! Second link, or PLANAR_GROUND.
        integer, intent(in) :: point_b
            !! Attachment on the second link.
        class(force_law), intent(in) :: law
            !! Law copied into the builder.
        type(load_record) :: record

        call check_mount(this, link_a, point_a, link_b, point_b)
        record%element = force_element(body_a=link_a, body_b=link_b, &
            frame_a=point_a, frame_b=point_b)
        call record%element%set_law(law)
        id = append_load(this, record)
    end function

! ------------------------------------------------------------------------------
    integer function add_joint_force(this, joint_id, law) result(id)
        !! Add a scalar law to a joint angle or slide, which is zero in the
        !! built pose.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: joint_id
            !! Revolute or slider joint.
        class(force_law), intent(in) :: law
            !! Law copied into the builder.
        type(load_record) :: record

        call check_joint(this, joint_id)
        if (this%joints(joint_id)%kind == revolute_joint) then
            record%element%hinge = joint_id
        else
            record%element%joint_id = joint_id
        end if
        call record%element%set_law(law)
        id = append_load(this, record)
    end function

! ------------------------------------------------------------------------------
    integer function append_load(this, record) result(id)
        !! Store a force element.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        type(load_record), intent(in) :: record
            !! Element description.

        if (.not.allocated(this%loads)) allocate(this%loads(0))
        this%loads = [this%loads, record]
        id = size(this%loads)
    end function

! ------------------------------------------------------------------------------
    integer function add_driver(this, joint_id, profile) result(id)
        !! Prescribe a joint angle or slide relative to the built pose.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: joint_id
            !! Revolute or slider joint.
        procedure(motion_profile) :: profile
            !! Value, rate and acceleration; must outlive the mechanism.
        type(motion_constraint) :: drive

        call check_joint(this, joint_id)
        if (this%joints(joint_id)%kind == revolute_joint) then
            drive%hinge = joint_id
        else
            drive%joint_id = joint_id
        end if
        drive%profile => profile
        id = append_driver(this, drive)
    end function

! ------------------------------------------------------------------------------
    integer function add_actuator( &
        this, link_a, point_a, link_b, point_b, profile) result(id)
        !! Prescribe the distance between points on two different links.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: link_a
            !! First link, or PLANAR_GROUND.
        integer, intent(in) :: point_a
            !! Attachment on the first link.
        integer, intent(in) :: link_b
            !! Second link, or PLANAR_GROUND.
        integer, intent(in) :: point_b
            !! Attachment on the second link.
        procedure(motion_profile) :: profile
            !! Length, rate and acceleration; must outlive the mechanism.
        type(motion_constraint) :: drive

        call check_mount(this, link_a, point_a, link_b, point_b)
        drive%body_a = link_a
        drive%body_b = link_b
        drive%frame_a = point_a
        drive%frame_b = point_b
        drive%profile => profile
        id = append_driver(this, drive)
    end function

! ------------------------------------------------------------------------------
    integer function append_driver(this, drive) result(id)
        !! Store a prescribed motion.
        class(planar_builder), intent(inout) :: this
            !! Builder to extend.
        type(motion_constraint), intent(in) :: drive
            !! Motion, with point IDs in place of frame indices.

        if (.not.allocated(this%drivers)) allocate(this%drivers(0))
        this%drivers = [this%drivers, drive]
        id = size(this%drivers)
    end function

! ------------------------------------------------------------------------------
    integer function driver_element(this, driver) result(id)
        !! Element index of a driver in results. Drivers follow all forces.
        class(planar_builder), intent(in) :: this
            !! Builder to inspect.
        integer, intent(in) :: driver
            !! Identifier from add_driver or add_actuator.

        id = 0
        if (allocated(this%drivers)) id = size(this%drivers)
        if (driver < 1 .or. driver > id) &
            error stop "planar builder: invalid driver"
        id = driver
        if (allocated(this%loads)) id = id + size(this%loads)
    end function

! ------------------------------------------------------------------------------
    subroutine set_gravity(this, gravity)
        !! Set the uniform acceleration; the default is zero.
        class(planar_builder), intent(inout) :: this
            !! Builder to change.
        real(real64), intent(in) :: gravity(2)
            !! World xy acceleration.

        this%gravity = gravity
    end subroutine

! ------------------------------------------------------------------------------
    subroutine build(this, assembly, model, q, v, status, joints, speeds)
        !! Compile the mechanism and its initial state. Without drivers or
        !! joint rates, q is the resolved pose and v is zero. Otherwise the
        !! positions and velocities are solved, holding each listed joint at
        !! zero; drivers may move the linkage if their initial value is not
        !! the built one. Invalid model data causes error stop.
        class(planar_builder), intent(in) :: this
            !! Description to compile; it is not modified.
        type(mechanism), intent(inout) :: assembly
            !! Physical mechanism to replace.
        type(planar_mechanism), intent(out) :: model
            !! Planar analysis model of the mechanism.
        real(real64), allocatable, intent(out), dimension(:) :: q
            !! [x, y, angle] of each link's mass center; unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:) :: v
            !! Coordinate rates; unallocated on failure.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        integer, intent(in), optional, dimension(:) :: joints
            !! Independent joints given an initial rate.
        real(real64), intent(in), optional, dimension(:) :: speeds
            !! Rate of each listed joint; required with joints.
        type(linkage_newton_solver) :: solver
        real(real64), allocatable, dimension(:,:) :: points
        real(real64), allocatable, dimension(:) :: pose, zero, rates
        integer, allocatable, dimension(:) :: independent
        integer :: n

        call this%resolve_points(points, status)
        if (status /= SOLVE_SUCCESS) return
        status = SOLVE_INVALID_INPUT
        if (present(joints) .neqv. present(speeds)) return
        allocate(independent(0), rates(0))
        if (present(joints)) then
            if (size(joints) /= size(speeds)) return
            independent = joints
            rates = speeds
        end if

        call compile(this, points, assembly, pose)
        n = assembly%joint_count()
        if (size(independent) == 0 .and. .not.allocated(this%drivers)) then
            call model%initialize(assembly)
            q = pose
            allocate(v(size(q)), source=0.0d0)
            status = SOLVE_SUCCESS
            return
        end if
        allocate(zero(n), source=0.0d0)
        call solver%assemble(assembly, model, zero, independent, &
            zero(:size(independent)), rates, q, v, status)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine compile(this, points, assembly, q)
        !! Create bodies, attachment frames and elements from the description.
        class(planar_builder), intent(in) :: this
            !! Source description.
        real(real64), intent(in), dimension(:,:) :: points
            !! Resolved point positions.
        type(mechanism), intent(inout) :: assembly
            !! Mechanism to initialize.
        real(real64), allocatable, intent(out), dimension(:) :: q
            !! Planar coordinates matching the points.
        real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]
        real(real64), parameter :: half_pi = 0.5d0*acos(-1.0d0)
        type(rigid_body), allocatable, dimension(:) :: bodies
        type(rigid_pose), allocatable, dimension(:) :: ground
        type(joint), allocatable, dimension(:) :: edges
        type(force_element), allocatable, dimension(:) :: forces
        type(motion_constraint), allocatable, dimension(:) :: motions
        type(quaternion) :: axis
        real(real64) :: center(2), inertia, length, direction
        integer :: i, nb, nj, nf, nm

        nb = 0
        nj = 0
        nf = 0
        nm = 0
        if (allocated(this%links)) nb = size(this%links)
        if (allocated(this%joints)) nj = size(this%joints)
        if (allocated(this%loads)) nf = size(this%loads)
        if (allocated(this%drivers)) nm = size(this%drivers)
        allocate(bodies(nb), ground(0), edges(nj), forces(nf), motions(nm))
        allocate(q(3*nb))

        do i = 1, nb
            associate (link => this%links(i))
                q(3*i) = link_angle(points, link%points)
                if (allocated(link%center)) then
                    center = points(:,link%points(1)) + &
                        to_local(link%center, -q(3*i))
                else
                    center = sum(points(:,link%points), dim=2) / &
                        size(link%points)
                end if
                q(3*i-2:3*i-1) = center
                if (allocated(link%inertia)) then
                    inertia = link%inertia
                else
                    length = norm2(points(:,link%points(2)) - &
                        points(:,link%points(1)))
                    inertia = link%mass*length**2/12.0d0
                end if
                bodies(i)%mass = link%mass
                ! Only the z moment acts in the plane.
                bodies(i)%inertia = 0.0d0
                bodies(i)%inertia(1,1) = 0.5d0*inertia
                bodies(i)%inertia(2,2) = 0.5d0*inertia
                bodies(i)%inertia(3,3) = inertia
                allocate(bodies(i)%frames(0))
            end associate
        end do

        do i = 1, nj
            associate (c => this%joints(i))
                axis = quaternion(0.0d0, z)
                ! A slider frame's local z lies along the slide direction.
                if (c%kind == prismatic_joint) then
                    direction = c%angle
                    if (c%from_link .and. c%link_a /= PLANAR_GROUND) &
                        direction = direction + q(3*c%link_a)
                    axis = quaternion(half_pi, &
                        [-sin(direction), cos(direction), 0.0d0])
                end if
                edges(i)%kind = c%kind
                edges(i)%body_a = c%link_a
                edges(i)%body_b = c%link_b
                edges(i)%frame_a = attach(c%link_a, c%point, axis)
                edges(i)%frame_b = attach(c%link_b, c%point, axis)
            end associate
        end do

        axis = quaternion(0.0d0, z)
        do i = 1, nf
            forces(i) = this%loads(i)%element
            associate (f => forces(i))
                if (f%hinge /= 0 .or. f%joint_id /= 0) cycle
                if (this%loads(i)%drawn_rest) call f%set_law(linear_spring( &
                    stiffness=this%loads(i)%stiffness, &
                    rest=norm2(points(:,f%frame_b) - points(:,f%frame_a))))
                f%frame_a = attach(f%body_a, f%frame_a, axis)
                f%frame_b = attach(f%body_b, f%frame_b, axis)
            end associate
        end do
        do i = 1, nm
            motions(i) = this%drivers(i)
            associate (m => motions(i))
                if (m%hinge /= 0 .or. m%joint_id /= 0) cycle
                m%frame_a = attach(m%body_a, m%frame_a, axis)
                m%frame_b = attach(m%body_b, m%frame_b, axis)
            end associate
        end do

        call assembly%initialize(bodies, edges, ground, &
            [this%gravity, 0.0d0], forces, motions)
    contains
        integer function attach(link, point, orientation) result(frame)
            !! Append a frame at the point and return its index.
            integer, intent(in) :: link
                !! Link receiving the frame, or PLANAR_GROUND.
            integer, intent(in) :: point
                !! Point locating the frame origin.
            type(quaternion), intent(in) :: orientation
                !! World orientation of the frame.
            type(rigid_pose) :: pose
            real(real64) :: offset(2)

            if (link == PLANAR_GROUND) then
                pose = rigid_pose([points(:,point), 0.0d0], orientation)
                ground = [ground, pose]
                frame = size(ground)
            else
                offset = to_local(points(:,point) - q(3*link-2:3*link-1), &
                    q(3*link))
                pose = rigid_pose([offset, 0.0d0], &
                    quaternion(-q(3*link), z)*orientation)
                bodies(link)%frames = [bodies(link)%frames, pose]
                frame = size(bodies(link)%frames)
            end if
        end function
    end subroutine

! ------------------------------------------------------------------------------
    pure real(real64) function link_angle(points, ids) result(angle)
        !! Direction from the first link point to the second, or zero.
        real(real64), intent(in), dimension(:,:) :: points
        integer, intent(in), dimension(:) :: ids
        real(real64) :: d(2)

        angle = 0.0d0
        if (size(ids) < 2) return
        d = points(:,ids(2)) - points(:,ids(1))
        if (any(d /= 0.0d0)) angle = atan2(d(2), d(1))
    end function

! ------------------------------------------------------------------------------
    pure function to_local(vector, angle) result(local)
        !! Express a world vector in axes rotated by angle.
        real(real64), intent(in) :: vector(2)
        real(real64), intent(in) :: angle
        real(real64) :: local(2)

        local = [cos(angle)*vector(1) + sin(angle)*vector(2), &
            cos(angle)*vector(2) - sin(angle)*vector(1)]
    end function

! ------------------------------------------------------------------------------
    subroutine check_point(this, id)
        !! Reject an unknown point.
        class(planar_builder), intent(in) :: this
        integer, intent(in) :: id
        integer :: n

        n = 0
        if (allocated(this%points)) n = size(this%points, 2)
        if (id < 1 .or. id > n) error stop "planar builder: invalid point"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_link(this, id)
        !! Reject an unknown link; ground is valid.
        class(planar_builder), intent(in) :: this
        integer, intent(in) :: id
        integer :: n

        n = 0
        if (allocated(this%links)) n = size(this%links)
        if (id < 0 .or. id > n) error stop "planar builder: invalid link"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_joint(this, id)
        !! Reject an unknown joint.
        class(planar_builder), intent(in) :: this
        integer, intent(in) :: id
        integer :: n

        n = 0
        if (allocated(this%joints)) n = size(this%joints)
        if (id < 1 .or. id > n) error stop "planar builder: invalid joint"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_mount(this, link_a, point_a, link_b, point_b)
        !! Reject invalid point-to-point mounts.
        class(planar_builder), intent(in) :: this
        integer, intent(in) :: link_a
        integer, intent(in) :: point_a
        integer, intent(in) :: link_b
        integer, intent(in) :: point_b

        call check_link(this, link_a)
        call check_link(this, link_b)
        call check_point(this, point_a)
        call check_point(this, point_b)
        if (link_a == link_b) &
            error stop "planar builder: mount connects a link to itself"
    end subroutine
! ------------------------------------------------------------------------------
end module
