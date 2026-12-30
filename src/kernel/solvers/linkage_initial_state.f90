! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_initial_state
    !! Joint-space assembly equations of planar and spatial mechanisms. The
    !! equations are solved through [[nonlinear_solver]]; this module only
    !! builds them, seeds the initial estimate and forms the velocity system.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_equations, only : nonlinear_equations, SOLVE_SUCCESS, &
        SOLVE_INVALID_INPUT, SOLVE_DISCONNECTED
    use linkage_mechanism, only : mechanism
    use linkage_joints, only : joint, revolute_joint, spherical_joint
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_planar, only : planar_mechanism, planar_revolute_joint
    use linkage_spatial, only : spatial_mechanism, quaternion_rate
    use linkage_spatial_joints, only : spatial_connection
    use linkage_quaternions, only : quaternion, operator(*), conjg
    implicit none
    private
    public :: floating_base_state
    public :: planar_assembly
    public :: spatial_assembly

    type :: floating_base_state
        !! World pose and twist of one body origin in a floating component.
        integer :: body = 0
            !! One-based body ID, not attached to the ground component.
        type(rigid_pose) :: pose
            !! Body-origin pose in world coordinates, not mass-center pose.
        real(real64) :: linear_velocity(3) = 0.0d0
            !! World velocity of the body origin.
        real(real64) :: angular_velocity(3) = 0.0d0
            !! World angular velocity, radians per unit time.
    end type

    type, extends(nonlinear_equations) :: planar_assembly
        !! Closure rows, then independent joint angles, then three rows per
        !! floating base. The unknowns are [x_cm,y_cm,theta] per body.
        private
        type(planar_mechanism), pointer :: model => null()
            !! Analysis model owned by the caller of the assembly.
        integer, allocatable, dimension(:) :: joints
            !! IDs of the independent joints.
        integer, allocatable, dimension(:) :: base_bodies
            !! Body ID of each floating base.
        real(real64), allocatable, dimension(:) :: angles
            !! Requested independent joint angles.
        real(real64), allocatable, dimension(:) :: speeds
            !! Requested independent joint rates.
        real(real64), allocatable, dimension(:) :: base_values
            !! Mass-center position and angle of each base, packed by three.
        real(real64), allocatable, dimension(:) :: base_rates
            !! Mass-center velocity and angular rate of each base.
        real(real64) :: time = 0.0d0
            !! Time at which prescribed motions are evaluated.
    contains
        procedure :: prepare => planar_prepare
        procedure :: evaluate => planar_evaluate
        procedure :: differentiate => planar_differentiate
        procedure :: rates => planar_rates
    end type

    type, extends(nonlinear_equations) :: spatial_assembly
        !! Closure and quaternion norm rows, then independent joint
        !! coordinates, then six rows per floating base. The unknowns are the
        !! seven mass-center coordinates per body.
        private
        type(spatial_mechanism), pointer :: model => null()
            !! Analysis model owned by the caller of the assembly.
        type(spatial_connection), allocatable, dimension(:) :: connections
            !! Joint owning each prescribed coordinate.
        integer, allocatable, dimension(:) :: parts
            !! One-based coordinate within the owning joint.
        integer, allocatable, dimension(:) :: base_bodies
            !! Body ID of each floating base.
        logical, allocatable, dimension(:) :: alternate
            !! Select the second spherical Euler branch, taken from the guess.
        real(real64), allocatable, dimension(:) :: values
            !! Requested joint coordinates.
        real(real64), allocatable, dimension(:) :: speeds
            !! Requested joint coordinate rates.
        real(real64), allocatable, dimension(:,:) :: base_values
            !! Mass-center position and quaternion of each base.
        real(real64), allocatable, dimension(:,:) :: base_velocity
            !! Mass-center velocity of each base.
        real(real64), allocatable, dimension(:,:) :: base_spin
            !! World angular velocity of each base.
        real(real64) :: time = 0.0d0
            !! Time at which prescribed motions are evaluated.
    contains
        procedure :: prepare => spatial_prepare
        procedure :: evaluate => spatial_evaluate
        procedure :: differentiate => spatial_differentiate
        procedure :: rates => spatial_rates
    end type

contains
! ------------------------------------------------------------------------------
    subroutine planar_prepare( &
        this, &
        assembly, &
        model, &
        guess, &
        joints, &
        angles, &
        speeds, &
        x, &
        status, &
        time, &
        bases &
    )
        !! Validate the input, initialize the model and seed the estimate.
        !! Invalid input is reported through status rather than error stop.
        class(planar_assembly), intent(inout) :: this
            !! Equations to build.
        type(mechanism), intent(in) :: assembly
            !! Physical mechanism with planar revolute joints.
        type(planar_mechanism), intent(inout), target :: model
            !! Initialized from the assembly; must outlive these equations.
        real(real64), intent(in), dimension(:) :: guess
            !! One angle guess per joint, selecting the loop branches.
        integer, intent(in), dimension(:) :: joints
            !! Distinct IDs of the independent revolute joints.
        real(real64), intent(in), dimension(:) :: angles
            !! Requested angle of each independent joint, in radians.
        real(real64), intent(in), dimension(:) :: speeds
            !! Requested rate of each independent joint.
        real(real64), allocatable, intent(out), dimension(:) :: x
            !! Initial estimate, three coordinates per body.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS, SOLVE_INVALID_INPUT or SOLVE_DISCONNECTED.
        real(real64), intent(in), optional :: time
            !! Time for prescribed motions; defaults to zero.
        type(floating_base_state), intent(in), optional, dimension(:) :: bases
            !! Exactly one planar pose and twist per ungrounded component.
        type(rigid_pose), allocatable, dimension(:) :: poses
        type(rigid_body) :: body
        type(joint) :: edge
        real(real64) :: rotation(3,3), center(3), arm(3), rvel(3), omega
        real(real64) :: base_quat(4)
        integer :: n, i, j, k, nb
        integer, allocatable, dimension(:) :: offsets

        status = SOLVE_INVALID_INPUT
        n = 3*assembly%body_count()
        if (n == 0 .or. size(guess) /= assembly%joint_count()) return
        if (size(joints) /= size(angles) .or. &
            size(joints) /= size(speeds)) return
        if (.not.all(ieee_is_finite(guess)) .or. &
            .not.all(ieee_is_finite(angles)) .or. &
            .not.all(ieee_is_finite(speeds))) return
        if (present(time)) this%time = time
        if (.not.ieee_is_finite(this%time)) return
        do i = 1, size(joints)
            if (joints(i) < 1 .or. joints(i) > size(guess)) return
            if (any(joints(:i-1) == joints(i))) return
        end do
        do i = 1, assembly%joint_count()
            edge = assembly%get_joint(i)
            if (edge%kind /= revolute_joint) return
        end do

        call model%initialize(assembly)
        this%model => model
        nb = 0
        if (present(bases)) nb = size(bases)
        this%joints = joints
        this%angles = angles
        this%speeds = speeds
        this%unknown_count = n
        this%equation_count = model%constraint_count() + size(joints) + 3*nb

        ! Every planar joint has one coordinate, so the guesses are unpacked.
        allocate(poses(0:n/3), x(n), offsets(size(guess)+1))
        offsets = [(i, i=1,size(offsets))]
        call seed_poses(assembly, guess, offsets, bases, poses, status)
        if (status /= SOLVE_SUCCESS) return
        status = SOLVE_INVALID_INPUT
        if (this%equation_count < n) return

        allocate( &
            this%base_bodies(nb), &
            this%base_values(3*nb), &
            this%base_rates(3*nb) &
        )
        do i = 1, nb
            k = 3*i-2
            this%base_bodies(i) = bases(i)%body
            body = assembly%get_body(bases(i)%body)
            base_quat = bases(i)%pose%orientation%to_array()
            if (.not.all(ieee_is_finite(base_quat))) return
            rotation = bases(i)%pose%orientation%to_matrix()
            arm = matmul(rotation, body%center_of_mass)
            center = bases(i)%pose%position + arm
            ! A base must describe motion within the xy plane.
            if (maxval(abs(rotation(3,1:2))) > 1.0d-12 .or. &
                abs(rotation(3,3)-1.0d0) > 1.0d-12 .or. &
                abs(center(3)) > 1.0d-12 .or. &
                abs(bases(i)%linear_velocity(3)) > 1.0d-12 .or. &
                maxval(abs(bases(i)%angular_velocity(1:2))) > 1.0d-12) return
            omega = bases(i)%angular_velocity(3)
            rvel = bases(i)%linear_velocity + omega*[-arm(2),arm(1),0.0d0]
            this%base_values(k:k+2) = &
                [center(1:2),atan2(rotation(2,1),rotation(1,1))]
            this%base_rates(k:k+2) = [rvel(1:2),omega]
        end do

        do i = 1, assembly%body_count()
            body = assembly%get_body(i)
            center = poses(i)%point_position(body%center_of_mass)
            rotation = poses(i)%orientation%to_matrix()
            x(3*i-2:3*i) = [center(1:2), &
                atan2(rotation(2,1),rotation(1,1))]
        end do
        status = SOLVE_SUCCESS
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_evaluate(this, x, f, valid)
        !! Closure, joint angle and base pose errors at x.
        class(planar_assembly), intent(inout) :: this
            !! Prepared equations.
        real(real64), intent(in), dimension(:) :: x
            !! Three coordinates per body.
        real(real64), intent(out), dimension(:) :: f
            !! One error per equation.
        logical, intent(out) :: valid
            !! Always true; the planar equations are defined everywhere.
        type(planar_revolute_joint) :: pin
        real(real64) :: angle, s, offset(3,3), ra(3,3)
        integer :: k, m, ia, row

        m = this%model%constraint_count()
        call this%model%constraints(x, f(:m), this%time)
        do k = 1, size(this%joints)
            pin = this%model%get_joint(this%joints(k))
            ra = pin%orientation_a%to_matrix()
            offset = matmul(transpose(ra), pin%orientation_b%to_matrix())
            ! A flipped joint axis reverses the sense of the angle.
            s = sign(1.0d0, ra(3,3))
            angle = atan2(offset(2,1),offset(1,1))
            if (pin%body_a > 0) angle = angle - s*x(3*pin%body_a)
            if (pin%body_b > 0) angle = angle + s*x(3*pin%body_b)
            f(m+k) = angle - this%angles(k)
        end do
        do k = 1, size(this%base_bodies)
            ia = 3*(this%base_bodies(k)-1)
            row = m + size(this%joints) + 3*(k-1)
            f(row+1:row+3) = x(ia+1:ia+3) - this%base_values(3*k-2:3*k)
        end do
        valid = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_differentiate(this, x, jac)
        !! Analytic Jacobian of the planar assembly equations.
        class(planar_assembly), intent(inout) :: this
            !! Prepared equations.
        real(real64), intent(in), dimension(:) :: x
            !! Three coordinates per body.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Equation count by unknown count derivatives.
        type(planar_revolute_joint) :: pin
        real(real64) :: s, ra(3,3)
        integer :: j, k, m, ia, row

        m = this%model%constraint_count()
        call this%model%jacobian(x, jac(:m,:))
        jac(m+1:,:) = 0.0d0
        do k = 1, size(this%joints)
            pin = this%model%get_joint(this%joints(k))
            ra = pin%orientation_a%to_matrix()
            s = sign(1.0d0, ra(3,3))
            if (pin%body_a > 0) jac(m+k,3*pin%body_a) = -s
            if (pin%body_b > 0) jac(m+k,3*pin%body_b) = s
        end do
        do k = 1, size(this%base_bodies)
            ia = 3*(this%base_bodies(k)-1)
            row = m + size(this%joints) + 3*(k-1)
            do j = 1, 3
                jac(row+j,ia+j) = 1.0d0
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_rates(this, x, matrix, rhs)
        !! Form the linear velocity equations matrix*v = rhs at an assembled
        !! pose.
        class(planar_assembly), intent(inout) :: this
            !! Prepared equations.
        real(real64), intent(in), dimension(:) :: x
            !! Assembled coordinates.
        real(real64), allocatable, intent(out), dimension(:,:) :: matrix
            !! Equation Jacobian at x.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Prescribed motion, joint and base rates.
        real(real64), allocatable, dimension(:) :: gt, gtt
        integer :: m

        m = this%model%constraint_count()
        allocate( &
            matrix(this%equation_count,this%unknown_count), &
            rhs(this%equation_count), &
            gt(m), &
            gtt(m) &
        )
        call this%differentiate(x, matrix)
        call this%model%time_derivatives(this%time, gt, gtt)
        rhs(:m) = -gt
        rhs(m+1:m+size(this%speeds)) = this%speeds
        rhs(m+size(this%speeds)+1:) = this%base_rates
    end subroutine

! ------------------------------------------------------------------------------
    subroutine spatial_prepare( &
        this, &
        assembly, &
        model, &
        guess, &
        coordinates, &
        values, &
        speeds, &
        x, &
        status, &
        time, &
        bases &
    )
        !! Validate the input, initialize the model and seed the estimate.
        !! Invalid input is reported through status rather than error stop.
        class(spatial_assembly), intent(inout) :: this
            !! Equations to build.
        type(mechanism), intent(in) :: assembly
            !! Physical mechanism with any supported spatial joint kinds.
        type(spatial_mechanism), intent(inout), target :: model
            !! Initialized from the assembly; must outlive these equations.
        real(real64), intent(in), dimension(:) :: guess
            !! Packed joint coordinate guesses in joint%motion order.
        integer, intent(in), dimension(:) :: coordinates
            !! Distinct one-based indices into the packed joint coordinates.
        real(real64), intent(in), dimension(:) :: values
            !! Requested value of each listed coordinate.
        real(real64), intent(in), dimension(:) :: speeds
            !! Requested rate of each listed coordinate.
        real(real64), allocatable, intent(out), dimension(:) :: x
            !! Initial estimate, seven coordinates per body.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS, SOLVE_INVALID_INPUT or SOLVE_DISCONNECTED.
        real(real64), intent(in), optional :: time
            !! Time for prescribed motions; defaults to zero.
        type(floating_base_state), intent(in), optional, dimension(:) :: bases
            !! Exactly one pose and twist per ungrounded component.
        type(rigid_pose), allocatable, dimension(:) :: poses
        type(rigid_body) :: body
        type(joint) :: edge
        type(quaternion) :: orientation
        real(real64) :: center(3), arm(3), omega(3), rotation(3,3)
        integer, allocatable, dimension(:) :: offsets
        integer :: n, nb, i, j, id, frame, side, total

        status = SOLVE_INVALID_INPUT
        n = 7*assembly%body_count()
        if (n == 0) return
        if (size(coordinates) /= size(values) .or. &
            size(coordinates) /= size(speeds)) return
        if (.not.all(ieee_is_finite(guess)) .or. &
            .not.all(ieee_is_finite(values)) .or. &
            .not.all(ieee_is_finite(speeds))) return
        if (present(time)) this%time = time
        if (.not.ieee_is_finite(this%time)) return

        ! offsets(j) is the first packed coordinate of joint j.
        allocate(offsets(assembly%joint_count()+1))
        offsets(1) = 1
        do i = 1, assembly%joint_count()
            edge = assembly%get_joint(i)
            offsets(i+1) = offsets(i) + edge%degrees_of_freedom()
        end do
        total = offsets(size(offsets)) - 1
        if (size(guess) /= total) return
        do i = 1, size(coordinates)
            if (coordinates(i) < 1 .or. coordinates(i) > total) return
            if (any(coordinates(:i-1) == coordinates(i))) return
        end do

        call model%initialize(assembly)
        this%model => model
        nb = 0
        if (present(bases)) nb = size(bases)
        this%values = values
        this%speeds = speeds
        this%unknown_count = n
        this%equation_count = model%constraint_count() + &
            size(coordinates) + 6*nb
        allocate(poses(0:n/7), x(n))
        call seed_poses(assembly, guess, offsets, bases, poses, status)
        if (status /= SOLVE_SUCCESS) return
        status = SOLVE_INVALID_INPUT
        if (this%equation_count < n) return

        ! Compile the joint of each prescribed coordinate with attachment
        ! offsets relative to the mass centers, as spatial_mechanism does.
        allocate( &
            this%connections(size(coordinates)), &
            this%parts(size(coordinates)), &
            this%alternate(size(coordinates)) &
        )
        do i = 1, size(coordinates)
            j = count(offsets(:assembly%joint_count()) <= coordinates(i))
            this%parts(i) = coordinates(i) - offsets(j) + 1
            associate (c => this%connections(i))
                c%edge = assembly%get_joint(j)
                this%alternate(i) = .false.
                if (c%edge%kind == spherical_joint) &
                    this%alternate(i) = cos(guess(offsets(j)+1)) < 0.0d0
                do side = 1, 2
                    id = merge(c%edge%body_a, c%edge%body_b, side == 1)
                    frame = merge(c%edge%frame_a, c%edge%frame_b, side == 1)
                    c%frame(side) = assembly%get_frame(id, frame)
                    call c%frame(side)%orientation%normalize()
                    if (id == 0) cycle
                    body = assembly%get_body(id)
                    c%frame(side)%position = &
                        c%frame(side)%position - body%center_of_mass
                end do
            end associate
        end do

        ! Move each base from its body origin to the mass center.
        allocate( &
            this%base_bodies(nb), &
            this%base_values(7,nb), &
            this%base_velocity(3,nb), &
            this%base_spin(3,nb) &
        )
        do i = 1, nb
            this%base_bodies(i) = bases(i)%body
            body = assembly%get_body(bases(i)%body)
            orientation = bases(i)%pose%orientation
            call orientation%normalize()
            rotation = orientation%to_matrix()
            arm = matmul(rotation, body%center_of_mass)
            center = bases(i)%pose%position + arm
            omega = bases(i)%angular_velocity
            this%base_spin(:,i) = omega
            this%base_values(:,i) = [center,orientation%to_array()]
            this%base_velocity(:,i) = &
                bases(i)%linear_velocity + cross(omega, arm)
        end do

        do i = 1, assembly%body_count()
            body = assembly%get_body(i)
            center = poses(i)%point_position(body%center_of_mass)
            orientation = poses(i)%orientation
            call orientation%normalize()
            x(7*i-6:7*i) = [center,orientation%to_array()]
        end do
        status = SOLVE_SUCCESS
    end subroutine

! ------------------------------------------------------------------------------
    subroutine spatial_evaluate(this, x, f, valid)
        !! Closure, joint coordinate and base pose errors at x.
        class(spatial_assembly), intent(inout) :: this
            !! Prepared equations.
        real(real64), intent(in), dimension(:) :: x
            !! Seven coordinates per body.
        real(real64), intent(out), dimension(:) :: f
            !! One error per equation, undefined when valid is false.
        logical, intent(out) :: valid
            !! False for a degenerate quaternion or a singular joint chart.
        type(quaternion) :: target, p, relative
        real(real64) :: value, r(4), diff
        integer :: k, l, m, row
        logical :: is_angle

        valid = .false.
        do k = 7, size(x), 7
            if (norm2(x(k-3:k)) < sqrt(epsilon(1.0d0))) return
        end do
        m = this%model%constraint_count()
        call this%model%constraints(x, f(:m), this%time)
        do l = 1, size(this%parts)
            call this%connections(l)%coordinate( &
                x, &
                this%parts(l), &
                this%alternate(l), &
                value, &
                is_angle, &
                valid &
            )
            if (.not.valid) return
            diff = value - this%values(l)
            ! Compare angles along the shorter arc.
            if (is_angle) diff = atan2(sin(diff),cos(diff))
            f(m+l) = diff
        end do
        do l = 1, size(this%base_bodies)
            k = 7*this%base_bodies(l)-6
            row = m + size(this%parts) + 6*(l-1)
            f(row+1:row+3) = x(k:k+2) - this%base_values(:3,l)
            target = quaternion(this%base_values(4:7,l))
            p = quaternion(x(k+3:k+6))
            relative = conjg(target)*p
            r = relative%to_array()
            f(row+4:row+6) = 2.0d0*r(2:4)
        end do
        valid = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine spatial_differentiate(this, x, jac)
        !! Analytic Jacobian of the spatial assembly equations.
        class(spatial_assembly), intent(inout) :: this
            !! Prepared equations.
        real(real64), intent(in), dimension(:) :: x
            !! Seven coordinates per body, valid for evaluate.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Equation count by unknown count derivatives.
        type(quaternion) :: target, unit, relative
        real(real64) :: value, block(7,2), coeff(4), r(4)
        integer :: j, k, l, m, row, side, id
        logical :: is_angle, valid

        m = this%model%constraint_count()
        call this%model%jacobian(x, jac(:m,:))
        jac(m+1:,:) = 0.0d0

        ! Each joint coordinate depends on at most its two bodies.
        do l = 1, size(this%parts)
            associate (c => this%connections(l))
                call c%coordinate( &
                    x, &
                    this%parts(l), &
                    this%alternate(l), &
                    value, &
                    is_angle, &
                    valid, &
                    block &
                )
                do side = 1, 2
                    id = merge(c%edge%body_a, c%edge%body_b, side == 1)
                    if (id > 0) jac(m+l,7*id-6:7*id) = block(:,side)
                end do
            end associate
        end do

        ! The base orientation error is linear in the body quaternion, so its
        ! columns are the images of the four unit quaternions.
        do l = 1, size(this%base_bodies)
            k = 7*this%base_bodies(l)-6
            row = m + size(this%parts) + 6*(l-1)
            do j = 1, 3
                jac(row+j,k+j-1) = 1.0d0
            end do
            target = quaternion(this%base_values(4:7,l))
            do j = 1, 4
                coeff = 0.0d0
                coeff(j) = 1.0d0
                unit = quaternion(coeff)
                relative = conjg(target)*unit
                r = relative%to_array()
                jac(row+4:row+6,k+j+2) = 2.0d0*r(2:4)
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine spatial_rates(this, x, matrix, rhs)
        !! Form the linear velocity equations matrix*v = rhs at an assembled
        !! pose.
        class(spatial_assembly), intent(inout) :: this
            !! Prepared equations.
        real(real64), intent(in), dimension(:) :: x
            !! Assembled coordinates.
        real(real64), allocatable, intent(out), dimension(:,:) :: matrix
            !! Equation Jacobian at x.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Prescribed motion, joint and base rates.
        real(real64), allocatable, dimension(:) :: gt, gtt
        real(real64) :: qr(4)
        integer :: i, k, m, row

        m = this%model%constraint_count()
        allocate( &
            matrix(this%equation_count,this%unknown_count), &
            rhs(this%equation_count), &
            gt(m), &
            gtt(m) &
        )
        call this%differentiate(x, matrix)
        call this%model%time_derivatives(this%time, gt, gtt)
        rhs(:m) = -gt
        rhs(m+1:m+size(this%speeds)) = this%speeds
        do i = 1, size(this%base_bodies)
            k = 7*this%base_bodies(i)-6
            row = m + size(this%speeds) + 6*(i-1)
            ! Express the angular velocity in the rows' own variables.
            qr = quaternion_rate(quaternion(x(k+3:k+6)), this%base_spin(:,i))
            rhs(row+1:row+3) = this%base_velocity(:,i)
            rhs(row+4:row+6) = matmul(matrix(row+4:row+6,k+3:k+6), qr)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    pure function cross(a, b) result(c)
        !! Vector product a x b.
        real(real64), intent(in) :: a(3)
            !! Left operand.
        real(real64), intent(in) :: b(3)
            !! Right operand.
        real(real64) :: c(3)

        c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), &
            a(1)*b(2)-a(2)*b(1)]
    end function

! ------------------------------------------------------------------------------
    subroutine seed_poses(assembly, guess, offsets, bases, poses, status)
        !! Seed each graph component from ground or one explicit body pose.
        !! Invalid bases and unreachable bodies are reported through status.
        type(mechanism), intent(in) :: assembly
            !! Mechanism whose joint graph is traversed.
        real(real64), intent(in), dimension(:) :: guess
            !! Packed joint coordinate guesses.
        integer, intent(in), dimension(:) :: offsets
            !! First packed coordinate of each joint, plus one past the end.
        type(floating_base_state), intent(in), optional, dimension(:) :: bases
            !! Body-origin poses seeding the floating components.
        type(rigid_pose), intent(out) :: poses(0:)
            !! World pose of every body origin; index zero is ground.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS, SOLVE_INVALID_INPUT or SOLVE_DISCONNECTED.
        logical, allocatable, dimension(:) :: known
        real(real64) :: p(4)
        integer :: i

        allocate(known(0:assembly%body_count()), source=.false.)
        known(0) = .true.
        call propagate()
        status = SOLVE_INVALID_INPUT
        if (present(bases)) then
            do i = 1, size(bases)
                if (bases(i)%body < 1 .or. &
                    bases(i)%body > assembly%body_count()) return
                ! A component already reached cannot take a second base.
                if (known(bases(i)%body)) return
                p = bases(i)%pose%orientation%to_array()
                if (.not.all(ieee_is_finite(p))) return
                if (.not.all(ieee_is_finite(bases(i)%pose%position))) return
                if (.not.all(ieee_is_finite(bases(i)%linear_velocity))) return
                if (.not.all(ieee_is_finite(bases(i)%angular_velocity))) return
                if (.not.ieee_is_finite(norm2(p))) return
                if (norm2(p) <= sqrt(tiny(1.0d0))) return
                poses(bases(i)%body) = bases(i)%pose
                known(bases(i)%body) = .true.
                call propagate()
            end do
        end if
        status = SOLVE_DISCONNECTED
        if (.not.all(known)) return
        status = SOLVE_SUCCESS
    contains
        subroutine propagate()
            !! Spread known poses across joints until nothing changes.
            type(joint) :: edge
            type(rigid_pose) :: transform
            integer :: j, a, b
            logical :: changed

            do
                changed = .false.
                do j = 1, assembly%joint_count()
                    edge = assembly%get_joint(j)
                    a = edge%body_a
                    b = edge%body_b
                    if (known(a) .eqv. known(b)) cycle
                    transform = assembly%relative_pose( &
                        j, &
                        guess(offsets(j):offsets(j+1)-1) &
                    )
                    if (known(a)) then
                        poses(b) = poses(a)%compose(transform)
                        known(b) = .true.
                    else
                        poses(a) = poses(b)%compose(transform%inverse())
                        known(a) = .true.
                    end if
                    changed = .true.
                end do
                if (.not.changed) exit
            end do
        end subroutine
    end subroutine
! ------------------------------------------------------------------------------
end module
