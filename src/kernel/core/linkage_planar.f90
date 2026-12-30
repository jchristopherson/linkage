! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The Software is provided "as is", without warranty of any kind, express or
! implied, including but not limited to the warranties of merchantability,
! fitness for a particular purpose and noninfringement.
module linkage_planar
    !! Planar revolute and prismatic mechanisms.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_quaternions, only : quaternion
    use linkage_joints, only : joint, revolute_joint, prismatic_joint
    use linkage_constraint_rows, only : constraint_row, CONSTRAINT_JOINT
    use linkage_mechanism, only : mechanism
    use linkage_elements, only : element_set, planar_projection
    use linkage_rotation, only : rotate_z
    implicit none
    private
    public :: planar_revolute_joint
    public :: planar_prismatic_joint
    public :: planar_mechanism

    type :: planar_revolute_joint
        !! Planar joint definition. The historical name is retained for
        !! compatibility; planar_prismatic_joint constructs a slider.
        !! Body zero is ground. Attachment points use body or world axes.
        integer :: body_a = 0
            !! One-based index of the first body, or zero for ground.
        integer :: body_b = 0
            !! One-based index of the second body, or zero for ground.
        real(real64) :: point_a(3) = 0.0d0
            !! Attachment on the first body, in its frame or the world frame.
        real(real64) :: point_b(3) = 0.0d0
            !! Attachment on the second body, in its frame or the world frame.
        type(quaternion) :: orientation_a = quaternion(1.0d0, 0.0d0, &
            0.0d0, 0.0d0)
            !! Attachment axes in A, or world axes for a ground attachment.
        type(quaternion) :: orientation_b = quaternion(1.0d0, 0.0d0, &
            0.0d0, 0.0d0)
            !! Attachment axes in B.
        integer :: kind = revolute_joint
            !! Joint kind; use planar_prismatic_joint for a slider.
    end type

    type, extends(element_set) :: planar_mechanism
        !! Bodies move in parallel xy planes with rotation about z. Coordinates
        !! are [x_cm,y_cm,theta] for each body; velocities are their time
        !! derivatives. Every attachment lies in its body's center-of-mass
        !! plane. Optional motion rows follow all joint rows.
        type(rigid_body), allocatable, private :: bodies(:)
        type(planar_revolute_joint), allocatable, private :: joints(:)
        real(real64), private :: gravity(2) = 0.0d0
    contains
        procedure, private :: planar_initialize
        procedure, private :: reduce_mechanism
        generic :: initialize => planar_initialize, reduce_mechanism
        procedure :: coordinate_count => planar_coordinate_count
        procedure :: constraint_count => planar_constraint_count
        procedure :: constraint_map => planar_constraint_map
        procedure :: characteristic_length => planar_characteristic_length
        procedure :: get_joint => planar_get_joint
        procedure :: moment_arm => planar_moment_arm
        procedure :: slide_geometry => planar_slide_geometry
        procedure :: joint_coordinate => planar_joint_coordinate
        procedure :: mass_diagonal => planar_mass_diagonal
        procedure :: constraints => planar_constraints
        procedure :: jacobian => planar_jacobian
        procedure :: curvature => planar_curvature
        procedure :: mass_matrix => planar_mass
        procedure :: applied_force => planar_force
        procedure :: gravity_force
    end type

contains
! ------------------------------------------------------------------------------
    subroutine reduce_mechanism(this, model)
        !! Reduce a spatial model to xy motion with mass centers at world
        !! z = 0. Revolute and in-plane prismatic joints are supported.
        !! Incompatible geometry causes error stop.
        class(planar_mechanism), intent(inout) :: this
            !! Independent planar snapshot in the original body/joint order.
        type(mechanism), intent(in) :: model
            !! Spatial model. Only the in-plane gravity components do work.
        type(rigid_body), allocatable, dimension(:) :: bodies
        type(planar_revolute_joint), allocatable, dimension(:) :: joints
        type(joint) :: edge
        type(rigid_pose) :: a, b
        real(real64) :: gravity(3)
        integer :: i

        allocate(bodies(model%body_count()), joints(model%joint_count()))
        do i = 1, size(bodies)
            bodies(i) = model%get_body(i)
        end do
        do i = 1, size(joints)
            edge = model%get_joint(i)
            if (edge%kind /= revolute_joint .and. edge%kind /= prismatic_joint) &
                error stop "planar reduction: unsupported joint"
            a = model%get_frame(edge%body_a, edge%frame_a)
            b = model%get_frame(edge%body_b, edge%frame_b)
            joints(i) = planar_revolute_joint( &
                edge%body_a, &
                edge%body_b, &
                a%position, &
                b%position, &
                a%orientation, &
                b%orientation, &
                edge%kind &
            )
        end do
        gravity = model%get_gravity()
        call this%planar_initialize(bodies, joints, gravity(1:2))
        this%element_set = model%get_elements()
        call this%reduce_elements(size(joints))
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_initialize(this, bodies, joints, gravity)
        !! Copy and validate a mechanism. Invalid body indices, attachment
        !! planes, mass properties, or nonfinite inputs cause error stop.
        class(planar_mechanism), intent(inout) :: this
            !! Mechanism to initialize.
        type(rigid_body), intent(in) :: bodies(:)
            !! At least one moving body. Mass and z inertia must be positive.
        type(planar_revolute_joint), intent(in) :: joints(:)
            !! At least one joint; each connects two distinct bodies.
        real(real64), intent(in) :: gravity(2)
            !! Uniform world acceleration in the xy plane.
        real(real64), parameter :: tol = 64.0d0 * epsilon(1.0d0)
        real(real64) :: ra(3,3), rb(3,3), relative(3,3)
        integer :: i

        if (size(bodies) == 0) error stop "planar mechanism: empty bodies"
        if (.not.all(ieee_is_finite(gravity))) &
            error stop "planar mechanism: nonfinite gravity"
        do i = 1, size(bodies)
            if (.not.ieee_is_finite(bodies(i)%mass) .or. &
                .not.all(ieee_is_finite(bodies(i)%center_of_mass)) .or. &
                .not.all(ieee_is_finite(bodies(i)%inertia))) &
                error stop "planar mechanism: nonfinite mass properties"
            if (bodies(i)%mass <= 0.0d0 .or. &
                bodies(i)%inertia(3,3) <= 0.0d0) &
                error stop "planar mechanism: nonpositive mass or inertia"
        end do
        do i = 1, size(joints)
            if (min(joints(i)%body_a, joints(i)%body_b) < 0 .or. &
                max(joints(i)%body_a, joints(i)%body_b) > size(bodies) .or. &
                joints(i)%body_a == joints(i)%body_b) &
                error stop "planar mechanism: invalid joint bodies"
            ra = check_attachment(bodies, joints(i)%body_a, &
                rigid_pose(joints(i)%point_a, joints(i)%orientation_a))
            rb = check_attachment(bodies, joints(i)%body_b, &
                rigid_pose(joints(i)%point_b, joints(i)%orientation_b))
            select case (joints(i)%kind)
            case (revolute_joint)
                if (norm2(ra(1:2,3)) > tol .or. norm2(rb(1:2,3)) > tol .or. &
                    ra(3,3)*rb(3,3) < 0.0d0) &
                    error stop "planar reduction: incompatible revolute axes"
            case (prismatic_joint)
                relative = matmul(ra, transpose(rb))
                if (abs(ra(3,3)) > tol .or. abs(rb(3,3)) > tol .or. &
                    norm2(relative(3,1:2)) > tol .or. &
                    norm2(relative(1:2,3)) > tol .or. &
                    abs(relative(3,3)-1.0d0) > tol) &
                    error stop "planar reduction: incompatible prismatic axes"
            case default
                error stop "planar reduction: unsupported joint"
            end select
        end do
        this%bodies = bodies
        this%joints = joints
        this%gravity = gravity
        this%element_set = element_set()
    end subroutine

! ------------------------------------------------------------------------------
    function planar_prismatic_joint(body_a, body_b, point_a, point_b, &
        orientation_a, orientation_b) result(edge)
        !! Construct a slider; attachment local z is the positive slide axis.
        integer, intent(in) :: body_a, body_b
        real(real64), intent(in) :: point_a(3), point_b(3)
        type(quaternion), intent(in) :: orientation_a, orientation_b
        type(planar_revolute_joint) :: edge

        edge = planar_revolute_joint(body_a, body_b, point_a, point_b, &
            orientation_a, orientation_b, prismatic_joint)
    end function

! ------------------------------------------------------------------------------
    function check_attachment(bodies, body, frame) result(rotation)
        !! Reject invalid poses and out-of-plane points with error stop.
        type(rigid_body), intent(in), dimension(:) :: bodies
            !! Moving bodies in model order.
        integer, intent(in) :: body
            !! Valid body index or zero for ground.
        type(rigid_pose), intent(in) :: frame
            !! Attachment pose in body or ground coordinates.
        real(real64) :: rotation(3,3)
            !! Attachment-to-body rotation.
        real(real64) :: z

        call frame%validate()
        z = 0.0d0
        if (body > 0) z = bodies(body)%center_of_mass(3)
        if (frame%position(3) /= z) &
            error stop "planar mechanism: attachment outside body plane"
        rotation = frame%orientation%to_matrix()
    end function

! ------------------------------------------------------------------------------
    function planar_get_joint(this, id) result(edge)
        !! Return a joint in input order. Invalid indices cause error stop.
        class(planar_mechanism), intent(in) :: this
            !! Initialized planar model.
        integer, intent(in) :: id
            !! One-based joint identifier.
        type(planar_revolute_joint) :: edge
            !! Copy of the directed connection, including attachment axes.

        if (.not.allocated(this%joints)) error stop "planar: not initialized"
        if (id < 1 .or. id > size(this%joints)) &
            error stop "planar mechanism: invalid joint index"
        edge = this%joints(id)
    end function

! ------------------------------------------------------------------------------
    function planar_moment_arm(this, id, q, on_a) result(r)
        !! World offset from mass center to attachment. Ground has no mass center.
        !! Invalid indices, ground or invalid coordinates cause error stop.
        class(planar_mechanism), intent(in) :: this
            !! Initialized planar model.
        integer, intent(in) :: id
            !! One-based joint identifier.
        real(real64), intent(in), dimension(:) :: q
            !! Three planar coordinates per moving body.
        logical, intent(in) :: on_a
            !! Select A when true, B otherwise.
        real(real64) :: r(2)
            !! World xy lever arm in model length units.
        type(planar_revolute_joint) :: edge
        integer :: body

        call check_coordinates(this, q)
        edge = this%get_joint(id)
        body = merge(edge%body_a, edge%body_b, on_a)
        if (body == 0) error stop "planar mechanism: ground has no mass center"
        r = arm(this, body, merge(edge%point_a, edge%point_b, on_a), q)
    end function

! ------------------------------------------------------------------------------
    pure function planar_coordinate_count(this) result(n)
        !! Return the number of coordinates, or zero before initialization.
        class(planar_mechanism), intent(in) :: this
        integer :: n
        n = 0
        if (allocated(this%bodies)) n = 3 * size(this%bodies)
    end function

! ------------------------------------------------------------------------------
    function planar_constraint_count(this) result(n)
        !! Two rows per joint plus one per prescribed actuator.
        class(planar_mechanism), intent(in) :: this
        integer :: n
        n = 0
        if (allocated(this%joints)) &
            n = 2*size(this%joints) + this%motion_count()
    end function

! ------------------------------------------------------------------------------
    subroutine check_coordinates(this, q)
        !! Reject uninitialized models and incorrectly sized coordinates.
        class(planar_mechanism), intent(in) :: this
        real(real64), intent(in) :: q(:)
        if (.not.allocated(this%bodies) .or. .not.allocated(this%joints)) &
            error stop "planar mechanism: not initialized"
        if (size(q) /= this%coordinate_count()) &
            error stop "planar mechanism: incorrect coordinate count"
        if (.not.all(ieee_is_finite(q))) &
            error stop "planar mechanism: nonfinite coordinates"
    end subroutine

! ------------------------------------------------------------------------------
    function planar_constraint_map(this) result(map)
        !! The source of every row of constraints and jacobian, in order. Empty
        !! before initialization.
        class(planar_mechanism), intent(in) :: this
            !! Planar mechanism.
        type(constraint_row), allocatable, dimension(:) :: map
            !! One entry per constraint.
        integer :: i, j, row

        allocate(map(this%constraint_count()))
        if (size(map) == 0) return
        do i = 1, size(this%joints)
            do j = 1, 2
                row = 2*(i - 1) + j
                map(row) = constraint_row( &
                    row=row, &
                    kind=CONSTRAINT_JOINT, &
                    index=i, &
                    component=j, &
                    body_a=this%joints(i)%body_a, &
                    body_b=this%joints(i)%body_b, &
                    joint_kind=this%joints(i)%kind, &
                    is_length=this%joints(i)%kind == revolute_joint .or. j == 1 &
                )
            end do
        end do
        call this%map_motion_rows(map)
    end function

! ------------------------------------------------------------------------------
    subroutine planar_slide_geometry(this, id, q, axis, delta)
        !! World slide axis and attachment separation B minus A.
        class(planar_mechanism), intent(in) :: this
        integer, intent(in) :: id
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: axis(2), delta(2)
        type(planar_revolute_joint) :: edge
        real(real64) :: rot(3,3)

        call check_coordinates(this, q)
        edge = this%get_joint(id)
        if (edge%kind /= prismatic_joint) error stop "planar: expected slider"
        rot = edge%orientation_a%to_matrix()
        if (edge%body_a > 0) rot = matmul(rotate_z(q(3*edge%body_a)), rot)
        axis = rot(1:2,3)
        delta = (attachment_origin(edge%body_b, edge%point_b, q) - &
            attachment_origin(edge%body_a, edge%point_a, q)) + &
            (arm(this, edge%body_b, edge%point_b, q) - &
            arm(this, edge%body_a, edge%point_a, q))
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_joint_coordinate(this, id, q, value, gradient, d, v, mixed)
        !! Signed joint coordinate and its gradient, with optional curvature.
        class(planar_mechanism), intent(in) :: this
        integer, intent(in) :: id
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: value, gradient(:)
        real(real64), intent(in), optional :: d(:), v(:)
        real(real64), intent(out), optional :: mixed
        type(planar_revolute_joint) :: edge
        real(real64) :: ra(3,3), rb(3,3), offsets(2,2), s

        call check_coordinates(this, q)
        if (size(gradient) /= size(q)) error stop "planar: gradient size"
        if (present(mixed)) then
            if (.not.present(d) .or. .not.present(v)) &
                error stop "planar: missing curvature directions"
            if (size(d) /= size(q) .or. size(v) /= size(q)) &
                error stop "planar: curvature direction size"
            if (.not.all(ieee_is_finite(d)) .or. .not.all(ieee_is_finite(v))) &
                error stop "planar: nonfinite curvature directions"
        end if
        edge = this%get_joint(id)
        ra = edge%orientation_a%to_matrix()
        rb = edge%orientation_b%to_matrix()
        if (edge%kind == prismatic_joint) then
            offsets(:,1) = edge%point_a(1:2)
            offsets(:,2) = edge%point_b(1:2)
            if (edge%body_a > 0) offsets(:,1) = offsets(:,1) - &
                this%bodies(edge%body_a)%center_of_mass(1:2)
            if (edge%body_b > 0) offsets(:,2) = offsets(:,2) - &
                this%bodies(edge%body_b)%center_of_mass(1:2)
            call planar_projection([edge%body_a,edge%body_b], offsets, &
                ra(1:2,3), q, value, gradient, d, v, mixed)
        else
            s = sign(1.0d0, ra(3,3))
            gradient = 0.0d0
            if (edge%body_a > 0) gradient(3*edge%body_a) = -s
            if (edge%body_b > 0) gradient(3*edge%body_b) = s
            rb = matmul(transpose(ra), rb)
            value = dot_product(gradient,q) + atan2(rb(2,1),rb(1,1))
            if (present(mixed)) mixed = 0.0d0
        end if
    end subroutine

! ------------------------------------------------------------------------------
    real(real64) function planar_characteristic_length(this) result(length)
        !! Mean nonzero distance from a mass center to a joint attachment, used
        !! to compare lengths with angles. One if there is no such distance.
        class(planar_mechanism), intent(in) :: this
            !! Planar mechanism.
        real(real64) :: point(3), distance, total
        integer :: i, j, body, count

        length = 1.0d0
        if (.not.allocated(this%joints)) return
        total = 0.0d0
        count = 0
        do i = 1, size(this%joints)
            do j = 1, 2
                associate (c => this%joints(i))
                    body = merge(c%body_a, c%body_b, j == 1)
                    point = merge(c%point_a, c%point_b, j == 1)
                end associate
                if (body == 0) cycle
                distance = norm2( &
                    point(1:2) - this%bodies(body)%center_of_mass(1:2) &
                )
                if (distance <= 0.0d0) cycle
                total = total + distance
                count = count + 1
            end do
        end do
        if (count > 0) length = total/count
    end function

! ------------------------------------------------------------------------------
    function attachment_origin(body, point, q) result(p)
        !! World xy position of a body's center of mass, or the ground point.
        integer, intent(in) :: body
        real(real64), intent(in) :: point(3)
        real(real64), intent(in) :: q(:)
        real(real64) :: p(2)
        integer :: k

        p = point(1:2)
        if (body == 0) return
        k = 3 * (body - 1)
        p = q(k+1:k+2)
    end function

! ------------------------------------------------------------------------------
    function arm(this, body, point, q) result(r)
        !! Rotated xy center-of-mass-to-attachment vector.
        class(planar_mechanism), intent(in) :: this
        integer, intent(in) :: body
        real(real64), intent(in) :: point(3)
        real(real64), intent(in) :: q(:)
        real(real64) :: r(2), rotated(3)
        integer :: k

        r = 0.0d0
        if (body == 0) return
        k = 3 * (body - 1)
        rotated = matmul(rotate_z(q(k+3)), &
            point - this%bodies(body)%center_of_mass)
        r = rotated(1:2)
    end function

! ------------------------------------------------------------------------------
    subroutine planar_constraints(this, q, g, t)
        !! Evaluate joint residuals in joint order. Invalid
        !! coordinates or output dimensions cause error stop.
        class(planar_mechanism), intent(in) :: this
        real(real64), intent(in) :: q(:)
            !! Three coordinates per body.
        real(real64), intent(out) :: g(:)
            !! Two residuals per joint followed by prescribed motions.
        real(real64), intent(in), optional :: t
            !! Motion profile time, default zero.
        integer :: i, k, a, b
        real(real64) :: pa(3), pb(3), gradient(size(q)), angle

        call check_coordinates(this, q)
        if (size(g) /= this%constraint_count()) &
            error stop "planar mechanism: incorrect constraint count"
        do i = 1, size(this%joints)
            k = 2 * (i - 1)
            a = this%joints(i)%body_a
            b = this%joints(i)%body_b
            pa = this%joints(i)%point_a
            pb = this%joints(i)%point_b
            if (this%joints(i)%kind == prismatic_joint) then
                call slider_row(this, i, q, g(k+1), gradient)
                call slider_angle(this, i, q, angle, gradient)
                g(k+2) = angle
            else
                g(k+1:k+2) = (attachment_origin(a, pa, q) - &
                    attachment_origin(b, pb, q)) + &
                    (arm(this, a, pa, q) - arm(this, b, pb, q))
            end if
        end do
        call this%motion_rows(q, g=g, t=t)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_jacobian(this, q, gradient)
        !! Evaluate the exact constraint Jacobian. Invalid coordinates or
        !! output dimensions cause error stop.
        class(planar_mechanism), intent(in) :: this
        real(real64), intent(in) :: q(:)
            !! Three coordinates per body.
        real(real64), intent(out) :: gradient(:,:)
            !! Constraint-count by coordinate-count matrix.
        integer :: i, j, k, row, body, side
        real(real64) :: r(2), s, value

        call check_coordinates(this, q)
        if (size(gradient,1) /= this%constraint_count() .or. &
            size(gradient,2) /= size(q)) &
            error stop "planar mechanism: incorrect Jacobian shape"
        gradient = 0.0d0
        do i = 1, size(this%joints)
            row = 2 * i - 1
            if (this%joints(i)%kind == prismatic_joint) then
                call slider_row(this, i, q, value, gradient(row,:))
                call slider_angle(this, i, q, value, gradient(row+1,:))
                cycle
            end if
            do side = 1, 2
                if (side == 1) then
                    body = this%joints(i)%body_a
                    r = arm(this, body, this%joints(i)%point_a, q)
                    s = 1.0d0
                else
                    body = this%joints(i)%body_b
                    r = arm(this, body, this%joints(i)%point_b, q)
                    s = -1.0d0
                end if
                if (body == 0) cycle
                k = 3 * (body - 1)
                do j = 1, 2
                    gradient(row+j-1,k+j) = s
                end do
                gradient(row:row+1,k+3) = s * [-r(2), r(1)]
            end do
        end do
        call this%motion_rows(q, jac=gradient)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_curvature(this, q, direction, velocity, result)
        !! Evaluate DG(q)[direction] velocity for the GGL equations. Nonfinite
        !! inputs or invalid array dimensions cause error stop.
        class(planar_mechanism), intent(in) :: this
        real(real64), intent(in) :: q(:)
            !! Body coordinates.
        real(real64), intent(in) :: direction(:)
            !! Direction in coordinate space, including GGL correction.
        real(real64), intent(in) :: velocity(:)
            !! Physical coordinate velocity.
        real(real64), intent(out) :: result(:)
            !! One curvature term per scalar constraint.
        integer :: i, k, body, row
        real(real64) :: r(2), value, gradient(size(q))

        call check_coordinates(this, q)
        if (size(direction) /= size(q) .or. size(velocity) /= size(q) .or. &
            size(result) /= this%constraint_count()) &
            error stop "planar mechanism: incorrect curvature shape"
        if (.not.all(ieee_is_finite(direction)) .or. &
            .not.all(ieee_is_finite(velocity))) &
            error stop "planar mechanism: nonfinite curvature inputs"
        result = 0.0d0
        do i = 1, size(this%joints)
            row = 2 * i - 1
            if (this%joints(i)%kind == prismatic_joint) then
                call slider_row(this, i, q, value, gradient, &
                    direction, velocity, result(row))
                cycle
            end if
            body = this%joints(i)%body_a
            if (body > 0) then
                k = 3 * body
                r = arm(this, body, this%joints(i)%point_a, q)
                result(row:row+1) = -r * direction(k) * velocity(k)
            end if
            body = this%joints(i)%body_b
            if (body > 0) then
                k = 3 * body
                r = arm(this, body, this%joints(i)%point_b, q)
                result(row:row+1) = result(row:row+1) + &
                    r * direction(k) * velocity(k)
            end if
        end do
        call this%motion_rows(q, d=direction, v=velocity, curvature=result)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine slider_row(this, id, q, value, gradient, d, v, mixed)
        !! Displacement transverse to the axis attached to side A.
        class(planar_mechanism), intent(in) :: this
        integer, intent(in) :: id
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: value, gradient(:)
        real(real64), intent(in), optional :: d(:), v(:)
        real(real64), intent(out), optional :: mixed
        type(planar_revolute_joint) :: edge
        real(real64) :: ra(3,3), offsets(2,2), axis(2)

        edge = this%joints(id)
        ra = edge%orientation_a%to_matrix()
        axis = [-ra(2,3),ra(1,3)]
        offsets(:,1) = edge%point_a(1:2)
        offsets(:,2) = edge%point_b(1:2)
        if (edge%body_a > 0) offsets(:,1) = offsets(:,1) - &
            this%bodies(edge%body_a)%center_of_mass(1:2)
        if (edge%body_b > 0) offsets(:,2) = offsets(:,2) - &
            this%bodies(edge%body_b)%center_of_mass(1:2)
        call planar_projection([edge%body_a,edge%body_b], offsets, axis, &
            q, value, gradient, d, v, mixed)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine slider_angle(this, id, q, value, gradient)
        !! Principal relative body angle minus the attachment-frame offset.
        class(planar_mechanism), intent(in) :: this
        integer, intent(in) :: id
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: value, gradient(:)
        type(planar_revolute_joint) :: edge
        real(real64) :: ra(3,3), rb(3,3), relative(3,3)

        edge = this%joints(id)
        ra = edge%orientation_a%to_matrix()
        rb = edge%orientation_b%to_matrix()
        relative = matmul(ra,transpose(rb))
        gradient = 0.0d0
        if (edge%body_a > 0) gradient(3*edge%body_a) = -1.0d0
        if (edge%body_b > 0) gradient(3*edge%body_b) = 1.0d0
        value = dot_product(gradient,q) - atan2(relative(2,1),relative(1,1))
        value = atan2(sin(value),cos(value))
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_force(this, force, q, v, t)
        !! Gravity plus applied loads, excluding constraint reactions.
        class(planar_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(out), dimension(:) :: force
            !! World forces and central moments.
        real(real64), intent(in), optional, dimension(:) :: q, v
            !! Coordinates and rates required for applied elements.
        real(real64), intent(in), optional :: t
            !! Motor command time, default zero.

        call this%gravity_force(force)
        if (this%element_count() == this%motion_count()) return
        if (.not.present(q) .or. .not.present(v)) &
            error stop "planar: element loads require coordinates and rates"
        call check_coordinates(this, q)
        if (size(v) /= size(q) .or. .not.all(ieee_is_finite(v))) &
            error stop "planar: invalid rates"
        call this%add_loads(q, v, force, t)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine gravity_force(this, force)
        !! Evaluate the generalized force of uniform gravity. An uninitialized
        !! model or incorrectly sized output causes error stop.
        class(planar_mechanism), intent(in) :: this
            !! Initialized mechanism.
        real(real64), intent(out) :: force(:)
            !! Coordinate-count vector of applied forces and moments.
        integer :: i, k

        if (.not.allocated(this%bodies)) &
            error stop "planar mechanism: not initialized"
        if (size(force) /= this%coordinate_count()) &
            error stop "planar mechanism: incorrect force shape"
        force = 0.0d0
        do i = 1, size(this%bodies)
            k = 3 * (i - 1)
            force(k+1:k+2) = this%bodies(i)%mass * this%gravity
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_mass(this, mass)
        !! Evaluate the constant positive-definite generalized mass matrix.
        !! An uninitialized model or incorrectly sized output causes error stop.
        class(planar_mechanism), intent(in) :: this
            !! Initialized mechanism.
        real(real64), intent(out) :: mass(:,:)
            !! Coordinate-count square mass matrix.
        real(real64) :: diagonal(size(mass,1))
        integer :: i

        if (size(mass,1) /= this%coordinate_count() .or. &
            size(mass,2) /= this%coordinate_count()) &
            error stop "planar mechanism: incorrect mass shape"
        diagonal = this%mass_diagonal()
        mass = 0.0d0
        do i = 1, size(diagonal)
            mass(i,i) = diagonal(i)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function planar_mass_diagonal(this) result(diagonal)
        !! Return planar inertia weights without forming a dense matrix.
        !! An uninitialized model causes error stop.
        class(planar_mechanism), intent(in) :: this
            !! Initialized planar model.
        real(real64) :: diagonal(planar_coordinate_count(this))
            !! Mass, mass and central z inertia per body.
        integer :: i, k

        if (.not.allocated(this%bodies)) &
            error stop "planar mechanism: not initialized"
        do i = 1, size(this%bodies)
            k = 3 * (i - 1)
            diagonal(k+1:k+2) = this%bodies(i)%mass
            diagonal(k+3) = this%bodies(i)%inertia(3,3)
        end do
    end function
! ------------------------------------------------------------------------------
end module
