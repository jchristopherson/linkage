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
    !! Planar revolute mechanisms reduced from spatial body mass properties.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dgetrf, dgetrs
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_quaternions, only : quaternion
    use linkage_joints, only : joint, revolute_joint
    use linkage_mechanism, only : mechanism
    use linkage_elements, only : element_set
    use linkage_rotation, only : rotate_z
    implicit none
    private
    public :: planar_revolute_joint
    public :: planar_mechanism
    public :: PLANAR_SOLVE_SUCCESS
    public :: PLANAR_SOLVE_SINGULAR
    public :: PLANAR_SOLVE_NO_CONVERGENCE

    integer, parameter :: PLANAR_SOLVE_SUCCESS = 0
        !! Closure converged within the requested tolerance.
    integer, parameter :: PLANAR_SOLVE_SINGULAR = 1
        !! The selected unknowns yielded a singular Newton system.
    integer, parameter :: PLANAR_SOLVE_NO_CONVERGENCE = 2
        !! The iteration or line search could not converge.

    type :: planar_revolute_joint
        !! A revolute connection about the world z direction. Body index zero
        !! is ground; otherwise indices are one-based. Attachment points use
        !! their body's frame, or world coordinates for ground.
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
            !! Attachment axes in B. Both local z axes must match.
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
        procedure :: get_joint => planar_get_joint
        procedure :: moment_arm => planar_moment_arm
        procedure :: mass_diagonal => planar_mass_diagonal
        procedure :: constraints => planar_constraints
        procedure :: jacobian => planar_jacobian
        procedure :: curvature => planar_curvature
        procedure :: mass_matrix => planar_mass
        procedure :: applied_force => planar_force
        procedure :: gravity_force
        procedure :: solve_configuration => planar_solve_configuration
    end type

contains
! ------------------------------------------------------------------------------
    subroutine reduce_mechanism(this, model)
        !! Reduce a spatial model to xy motion with mass centers at world
        !! z = 0. Only revolute joints with matching normal axes and coplanar
        !! attachments are supported. Incompatible geometry causes error stop.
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
            if (edge%kind /= revolute_joint) &
                error stop "planar reduction: expected a revolute joint"
            a = model%get_frame(edge%body_a, edge%frame_a)
            b = model%get_frame(edge%body_b, edge%frame_b)
            joints(i) = planar_revolute_joint( &
                edge%body_a, &
                edge%body_b, &
                a%position, &
                b%position, &
                a%orientation, &
                b%orientation &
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
        real(real64) :: ra(3,3), rb(3,3)
        integer :: i

        if (size(bodies) == 0 .or. size(joints) == 0) &
            error stop "planar mechanism: empty bodies or joints"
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
            if (norm2(ra(1:2,3)) > tol .or. norm2(rb(1:2,3)) > tol .or. &
                ra(3,3)*rb(3,3) < 0.0d0) &
                error stop "planar reduction: incompatible revolute axes"
        end do
        this%bodies = bodies
        this%joints = joints
        this%gravity = gravity
        this%element_set = element_set()
    end subroutine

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
        !! World offset from mass center to pin. Ground has no mass center.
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
        !! Two rows per pin plus one per prescribed actuator.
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
        !! Evaluate attachment coincidence residuals in joint order. Invalid
        !! coordinates or output dimensions cause error stop.
        class(planar_mechanism), intent(in) :: this
        real(real64), intent(in) :: q(:)
            !! Three coordinates per body.
        real(real64), intent(out) :: g(:)
            !! Two residuals per joint followed by prescribed motions.
        real(real64), intent(in), optional :: t
            !! Motion profile time, default zero.
        integer :: i, k, a, b
        real(real64) :: pa(3), pb(3)

        call check_coordinates(this, q)
        if (size(g) /= this%constraint_count()) &
            error stop "planar mechanism: incorrect constraint count"
        do i = 1, size(this%joints)
            k = 2 * (i - 1)
            a = this%joints(i)%body_a
            b = this%joints(i)%body_b
            pa = this%joints(i)%point_a
            pb = this%joints(i)%point_b
            g(k+1:k+2) = (attachment_origin(a, pa, q) - &
                attachment_origin(b, pb, q)) + &
                (arm(this, a, pa, q) - arm(this, b, pb, q))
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
        real(real64) :: r(2), s

        call check_coordinates(this, q)
        if (size(gradient,1) /= this%constraint_count() .or. &
            size(gradient,2) /= size(q)) &
            error stop "planar mechanism: incorrect Jacobian shape"
        gradient = 0.0d0
        do i = 1, size(this%joints)
            row = 2 * i - 1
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
        real(real64) :: r(2)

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
    subroutine planar_solve_configuration(this, q, free, tolerance, &
        max_iterations, status, t)
        !! Solve closure with specified free coordinates using damped Newton.
        !! Other coordinates remain fixed. On failure q remains unchanged and
        !! status reports singularity or nonconvergence. Invalid inputs cause
        !! error stop. The starting estimate selects the assembly branch.
        class(planar_mechanism), intent(in) :: this
            !! Initialized mechanism.
        real(real64), intent(inout) :: q(:)
            !! Initial estimate; replaced by a solution only on success.
        integer, intent(in) :: free(:)
            !! Distinct one-based unknown indices, one per constraint.
        real(real64), intent(in) :: tolerance
            !! Positive finite absolute infinity-norm closure tolerance.
        integer, intent(in) :: max_iterations
            !! Positive maximum number of Newton updates.
        integer, intent(out) :: status
            !! One of the PLANAR_SOLVE_* status constants.
        real(real64), intent(in), optional :: t
            !! Prescribed motion time, default zero.
        real(real64) :: current(size(q)), trial(size(q)), scale, old_norm
        real(real64) :: g(size(free)), gt(size(free))
        real(real64) :: jac(size(free),size(q)), lu(size(free),size(free))
        real(real64) :: step(size(free),1)
        integer :: pivots(size(free)), i, j, iter, info, search

        call check_coordinates(this, q)
        if (size(free) /= this%constraint_count() .or. &
            size(free) > size(q)) &
            error stop "planar configuration: incorrect unknown count"
        if (.not.ieee_is_finite(tolerance) .or. tolerance <= 0.0d0 .or. &
            max_iterations <= 0) &
            error stop "planar configuration: invalid solver settings"
        do i = 1, size(free)
            if (free(i) < 1 .or. free(i) > size(q)) &
                error stop "planar configuration: invalid unknown index"
            do j = 1, i - 1
                if (free(i) == free(j)) &
                    error stop "planar configuration: duplicate unknown index"
            end do
        end do
        current = q
        status = PLANAR_SOLVE_NO_CONVERGENCE
        do iter = 0, max_iterations
            call this%constraints(current, g, t)
            old_norm = maxval(abs(g))
            if (old_norm <= tolerance) then
                q = current
                status = PLANAR_SOLVE_SUCCESS
                return
            end if
            if (iter == max_iterations) return
            call this%jacobian(current, jac)
            lu = jac(:,free)
            step(:,1) = -g
            call dgetrf(size(free), size(free), lu, size(free), pivots, info)
            if (info /= 0) then
                status = PLANAR_SOLVE_SINGULAR
                return
            end if
            call dgetrs('N', size(free), 1, lu, size(free), pivots, &
                step, size(free), info)
            if (info /= 0 .or. .not.all(ieee_is_finite(step))) then
                status = PLANAR_SOLVE_SINGULAR
                return
            end if
            scale = 1.0d0
            do search = 1, 25
                trial = current
                trial(free) = current(free) + scale * step(:,1)
                if (all(ieee_is_finite(trial))) then
                    call this%constraints(trial, gt, t)
                    if (maxval(abs(gt)) < old_norm) exit
                end if
                scale = 0.5d0 * scale
            end do
            if (search > 25) return
            current = trial
        end do
    end subroutine
! ------------------------------------------------------------------------------
end module
