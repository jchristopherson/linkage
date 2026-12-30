! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_initial_state
    !! Joint-space assembly of planar and spatial mechanisms.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dgetrf, dgetrs, dgesvd
    use linkage_mechanism, only : mechanism
    use linkage_joints, only : joint, revolute_joint, prismatic_joint, &
        cylindrical_joint, universal_joint, spherical_joint, planar_joint
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_planar, only : planar_mechanism, planar_revolute_joint
    use linkage_spatial, only : spatial_mechanism, quaternion_rate
    use linkage_quaternions, only : quaternion, operator(*), conjg
    implicit none
    private
    public :: initialize_planar_state, initialize_spatial_state
    public :: floating_base_state
    public :: INITIAL_SUCCESS, INITIAL_INVALID_INPUT, INITIAL_DISCONNECTED
    public :: INITIAL_SINGULAR, INITIAL_NO_CONVERGENCE, INITIAL_INCONSISTENT

    integer, parameter :: INITIAL_SUCCESS = 0, INITIAL_INVALID_INPUT = 1
    integer, parameter :: INITIAL_DISCONNECTED = 2, INITIAL_SINGULAR = 3
    integer, parameter :: INITIAL_NO_CONVERGENCE = 4
    integer, parameter :: INITIAL_INCONSISTENT = 5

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

contains
! ------------------------------------------------------------------------------
    subroutine initialize_planar_state(assembly, model, guess, joints, angles, &
        speeds, q, v, status, time, bases)
        !! Assemble from one angle guess per joint, then constrain the listed
        !! independent joint angles and rates. The guesses select loop branches.
        !! On failure q and v are unallocated. Floating components require
        !! exactly one base; combined equations must have full column rank.
        type(mechanism), intent(in) :: assembly
            !! Physical mechanism with planar revolute joints.
        type(planar_mechanism), intent(out) :: model
            !! Analysis model initialized from the assembly.
        real(real64), intent(in) :: guess(:), angles(:), speeds(:)
            !! One guess per joint, then independent joint angles and rates.
        integer, intent(in) :: joints(:)
            !! IDs of independent revolute joints.
        real(real64), allocatable, intent(out) :: q(:), v(:)
            !! Mass-center positions and physical coordinate rates.
        integer, intent(out) :: status
            !! INITIAL_SUCCESS or an INITIAL_* failure.
        real(real64), intent(in), optional :: time
            !! Initial time for prescribed motions; defaults to zero.
        type(floating_base_state), intent(in), optional :: bases(:)
            !! One body-origin pose and twist per ungrounded component.
        type(rigid_pose), allocatable :: poses(:)
        type(rigid_body) :: body
        type(joint) :: edge
        real(real64), allocatable :: current(:), trial(:), matrix(:,:)
        real(real64), allocatable :: residual(:), next(:), rhs(:), step(:), gt(:), gtt(:)
        real(real64), allocatable :: base_values(:), base_rates(:)
        real(real64) :: rotation(3,3), center(3), t, scale, norm, omega
        real(real64) :: arm(3), rvel(3), base_quat(4)
        integer :: n, m, rows, i, j, k, iter, search, info, nb
        integer, allocatable :: offsets(:)

        status = INITIAL_INVALID_INPUT
        n = 3*assembly%body_count()
        if (n == 0 .or. size(guess) /= assembly%joint_count()) return
        if (size(joints) /= size(angles) .or. size(joints) /= size(speeds)) return
        if (.not.all(ieee_is_finite(guess)) .or. &
            .not.all(ieee_is_finite(angles)) .or. &
            .not.all(ieee_is_finite(speeds))) return
        t = 0.0d0
        if (present(time)) t = time
        if (.not.ieee_is_finite(t)) return
        do i = 1, size(joints)
            if (joints(i) < 1 .or. joints(i) > size(guess)) return
            do j = 1, i-1
                if (joints(i) == joints(j)) return
            end do
        end do
        do i = 1, assembly%joint_count()
            edge = assembly%get_joint(i)
            if (edge%kind /= revolute_joint) return
        end do
        call model%initialize(assembly)
        m = model%constraint_count()
        nb = 0
        if (present(bases)) nb = size(bases)
        rows = m+size(joints)+3*nb
        allocate(poses(0:n/3), current(n), trial(n), &
            matrix(rows,n), residual(rows), next(rows), rhs(rows), step(n), gt(m), gtt(m))
        allocate(offsets(size(guess)+1))
        offsets = [(i, i=1,size(offsets))]
        call seed_poses(assembly, guess, offsets, bases, poses, status)
        if (status /= INITIAL_SUCCESS) return
        status = INITIAL_INVALID_INPUT
        if (rows < n) return
        allocate(base_values(3*nb), base_rates(3*nb))
        do i = 1, nb
            k = 3*i-2
            body = assembly%get_body(bases(i)%body)
            base_quat = bases(i)%pose%orientation%to_array()
            if (.not.all(ieee_is_finite(base_quat))) then
                status = INITIAL_INVALID_INPUT
                return
            end if
            rotation = bases(i)%pose%orientation%to_matrix()
            arm = matmul(rotation, body%center_of_mass)
            center = bases(i)%pose%position + arm
            if (maxval(abs(rotation(3,1:2))) > 1.0d-12 .or. &
                abs(rotation(3,3)-1.0d0) > 1.0d-12 .or. &
                abs(center(3)) > 1.0d-12 .or. &
                abs(bases(i)%linear_velocity(3)) > 1.0d-12 .or. &
                maxval(abs(bases(i)%angular_velocity(1:2))) > 1.0d-12) then
                status = INITIAL_INVALID_INPUT
                return
            end if
            omega = bases(i)%angular_velocity(3)
            rvel = bases(i)%linear_velocity + omega*[-arm(2),arm(1),0.0d0]
            base_values(k:k+2) = [center(1:2),atan2(rotation(2,1),rotation(1,1))]
            base_rates(k:k+2) = [rvel(1:2),omega]
        end do
        do i = 1, assembly%body_count()
            body = assembly%get_body(i)
            center = poses(i)%point_position(body%center_of_mass)
            rotation = poses(i)%orientation%to_matrix()
            current(3*i-2:3*i) = [center(1:2), &
                atan2(rotation(2,1),rotation(1,1))]
        end do

        status = INITIAL_NO_CONVERGENCE
        do iter = 0, 40
            call equations(current, residual, matrix)
            norm = maxval(abs(residual))
            if (norm <= 1.0d-11) exit
            if (rows > n) norm = norm2(residual)
            if (iter == 40) return
            rhs = -residual
            call solve_initial_system(matrix, rhs, step, info)
            if (info /= 0) then
                status = INITIAL_SINGULAR
                return
            end if
            scale = 1.0d0
            do search = 1, 25
                trial = current + scale*step
                if (all(ieee_is_finite(trial))) then
                    call equations(trial, next, matrix)
                    if (rows == n) then
                        if (maxval(abs(next)) < norm) exit
                    else
                        if (norm2(next) < norm) exit
                    end if
                end if
                scale = scale*0.5d0
            end do
            if (search > 25) return
            current = trial
        end do
        call equations(current, residual, matrix)
        call model%time_derivatives(t, gt(:m), gtt(:m))
        rhs(:m) = -gt(:m)
        rhs(m+1:m+size(speeds)) = speeds
        rhs(m+size(speeds)+1:) = base_rates
        call solve_initial_system(matrix, rhs, step, info)
        if (info /= 0) then
            status = INITIAL_SINGULAR
            return
        end if
        call equations(current, residual, matrix)
        next = matmul(matrix, step)
        next(:m) = next(:m) + gt(:m)
        next(m+1:m+size(speeds)) = next(m+1:m+size(speeds)) - speeds
        next(m+size(speeds)+1:) = next(m+size(speeds)+1:) - base_rates
        if (.not.all(ieee_is_finite(next))) then
            status = INITIAL_SINGULAR
            return
        end if
        if (maxval(abs(next)) > 1.0d-10*max(1.0d0, &
            maxval(abs(gt)), maxval(abs(speeds)), maxval(abs(base_rates)))) then
            status = INITIAL_INCONSISTENT
            return
        end if
        q = current
        v = step
        status = INITIAL_SUCCESS

    contains
        subroutine equations(x, f, jac)
            real(real64), intent(in) :: x(:)
            real(real64), intent(out) :: f(:), jac(:,:)
            type(planar_revolute_joint) :: pin
            real(real64) :: ra(3,3), rb(3,3), offset(3,3), s, angle
            integer :: k, ia, ib

            call model%constraints(x, f(:m), t)
            call model%jacobian(x, jac(:m,:))
            jac(m+1:,:) = 0.0d0
            do k = 1, size(joints)
                pin = model%get_joint(joints(k))
                ia = pin%body_a
                ib = pin%body_b
                ra = pin%orientation_a%to_matrix()
                rb = pin%orientation_b%to_matrix()
                offset = matmul(transpose(ra), rb)
                s = sign(1.0d0, ra(3,3))
                angle = atan2(offset(2,1),offset(1,1))
                if (ia > 0) then
                    angle = angle - s*x(3*ia)
                    jac(m+k,3*ia) = -s
                end if
                if (ib > 0) then
                    angle = angle + s*x(3*ib)
                    jac(m+k,3*ib) = s
                end if
                f(m+k) = angle-angles(k)
            end do
            do k = 1, nb
                ia = 3*(bases(k)%body-1)
                ib = m+size(joints)+3*(k-1)
                f(ib+1:ib+3) = x(ia+1:ia+3) - base_values(3*k-2:3*k)
                jac(ib+1,ia+1) = 1.0d0
                jac(ib+2,ia+2) = 1.0d0
                jac(ib+3,ia+3) = 1.0d0
            end do
        end subroutine
    end subroutine

! ------------------------------------------------------------------------------
    subroutine initialize_spatial_state(assembly, model, guess, coordinates, &
        values, speeds, q, v, status, time, bases)
        !! Assemble joint coordinates in joint%motion order, with one optional
        !! world pose and twist per ungrounded component. Coordinate indices
        !! refer to the concatenated joint-coordinate list, not joint IDs.
        !! The guesses select loop and spherical Euler branches. On failure
        !! q and v are unallocated. The combined equations must have full
        !! column rank and compatible prescribed values and rates.
        type(mechanism), intent(in) :: assembly
            !! Physical mechanism with any supported spatial joint kinds.
        type(spatial_mechanism), intent(out) :: model
            !! Analysis model initialized from the assembly.
        real(real64), intent(in) :: guess(:), values(:), speeds(:)
            !! Packed joint guesses, independent coordinates and their rates.
        integer, intent(in) :: coordinates(:)
            !! Distinct one-based indices into the packed joint coordinates.
        real(real64), allocatable, intent(out) :: q(:), v(:)
            !! World mass-center poses and corresponding quaternion rates.
        integer, intent(out) :: status
            !! INITIAL_SUCCESS or an INITIAL_* failure.
        real(real64), intent(in), optional :: time
            !! Initial time for prescribed motions; defaults to zero.
        type(floating_base_state), intent(in), optional :: bases(:)
            !! One body-origin pose and world twist per ungrounded component.
        type(rigid_pose), allocatable :: poses(:)
        type(rigid_body) :: body
        type(joint) :: edge
        type(quaternion) :: orientation
        real(real64), allocatable :: current(:), trial(:), residual(:), next(:)
        real(real64), allocatable :: matrix(:,:), rhs(:), step(:), gt(:), gtt(:)
        real(real64), allocatable :: base_values(:,:), base_rates(:,:)
        real(real64) :: t, scale, norm, center(3), arm(3), omega(3), rotation(3,3)
        real(real64) :: qr(4)
        integer, allocatable :: offsets(:), coordinate_joint(:), coordinate_part(:)
        integer :: n, m, rows, nb, i, j, k, row, iter, search, info, total
        logical :: valid

        status = INITIAL_INVALID_INPUT
        n = 7*assembly%body_count()
        if (n == 0) return
        if (size(coordinates) /= size(values) .or. &
            size(coordinates) /= size(speeds)) return
        if (.not.all(ieee_is_finite(guess)) .or. &
            .not.all(ieee_is_finite(values)) .or. &
            .not.all(ieee_is_finite(speeds))) return
        t = 0.0d0
        if (present(time)) t = time
        if (.not.ieee_is_finite(t)) return
        allocate(offsets(assembly%joint_count()+1))
        offsets(1) = 1
        do i = 1, assembly%joint_count()
            edge = assembly%get_joint(i)
            offsets(i+1) = offsets(i)+edge%degrees_of_freedom()
        end do
        total = offsets(size(offsets))-1
        if (size(guess) /= total) return
        allocate(coordinate_joint(size(coordinates)), coordinate_part(size(coordinates)))
        do i = 1, size(coordinates)
            if (coordinates(i) < 1 .or. coordinates(i) > total) return
            do j = 1, i-1
                if (coordinates(i) == coordinates(j)) return
            end do
            do j = 1, assembly%joint_count()
                if (coordinates(i) >= offsets(j) .and. &
                    coordinates(i) < offsets(j+1)) then
                    coordinate_joint(i) = j
                    coordinate_part(i) = coordinates(i)-offsets(j)+1
                    exit
                end if
            end do
        end do
        call model%initialize(assembly)
        m = model%constraint_count()
        nb = 0
        if (present(bases)) nb = size(bases)
        rows = m+size(coordinates)+6*nb
        allocate(poses(0:n/7), current(n), trial(n), residual(rows), next(rows), &
            matrix(rows,n), rhs(rows), step(n), gt(m), gtt(m), &
            base_values(7,nb), base_rates(7,nb))
        call seed_poses(assembly, guess, offsets, bases, poses, status)
        if (status /= INITIAL_SUCCESS) return
        status = INITIAL_INVALID_INPUT
        if (rows < n) return
        do i = 1, nb
            body = assembly%get_body(bases(i)%body)
            orientation = bases(i)%pose%orientation
            call orientation%normalize()
            rotation = orientation%to_matrix()
            arm = matmul(rotation, body%center_of_mass)
            center = bases(i)%pose%position + arm
            omega = bases(i)%angular_velocity
            base_values(:,i) = [center,orientation%to_array()]
            base_rates(:3,i) = bases(i)%linear_velocity + cross(omega,arm)
            base_rates(4:7,i) = quaternion_rate(orientation, omega)
        end do
        do i = 1, assembly%body_count()
            body = assembly%get_body(i)
            center = poses(i)%point_position(body%center_of_mass)
            orientation = poses(i)%orientation
            call orientation%normalize()
            current(7*i-6:7*i) = [center,orientation%to_array()]
        end do

        status = INITIAL_NO_CONVERGENCE
        do iter = 0, 40
            call equations(current, residual, matrix, valid)
            if (.not.valid) then
                status = INITIAL_SINGULAR
                return
            end if
            norm = maxval(abs(residual))
            if (norm <= 1.0d-11) exit
            if (rows > n) norm = norm2(residual)
            if (iter == 40) return
            rhs = -residual
            call solve_initial_system(matrix, rhs, step, info)
            if (info /= 0) then
                status = INITIAL_SINGULAR
                return
            end if
            scale = 1.0d0
            do search = 1, 25
                trial = current + scale*step
                call equations(trial, next, matrix, valid)
                if (valid) then
                    if (rows == n) then
                        if (maxval(abs(next)) < norm) exit
                    else
                        if (norm2(next) < norm) exit
                    end if
                end if
                scale = scale*0.5d0
            end do
            if (search > 25) return
            current = trial
        end do
        call equations(current, residual, matrix, valid)
        if (.not.valid) then
            status = INITIAL_SINGULAR
            return
        end if
        call model%time_derivatives(t, gt, gtt)
        rhs(:m) = -gt
        rhs(m+1:m+size(speeds)) = speeds
        do i = 1, nb
            k = 7*bases(i)%body-6
            row = m+size(speeds)+6*(i-1)
            orientation = quaternion(current(k+3:k+6))
            qr = quaternion_rate(orientation, bases(i)%angular_velocity)
            rhs(row+1:row+3) = base_rates(:3,i)
            rhs(row+4:row+6) = matmul(matrix(row+4:row+6,k+3:k+6), qr)
        end do
        call solve_initial_system(matrix, rhs, step, info)
        if (info /= 0) then
            status = INITIAL_SINGULAR
            return
        end if
        call equations(current, residual, matrix, valid)
        if (.not.valid) then
            status = INITIAL_SINGULAR
            return
        end if
        next = matmul(matrix, step)
        next(:m) = next(:m)+gt
        next(m+1:m+size(speeds)) = next(m+1:m+size(speeds))-speeds
        do i = 1, nb
            k = 7*bases(i)%body-6
            row = m+size(speeds)+6*(i-1)
            orientation = quaternion(current(k+3:k+6))
            qr = quaternion_rate(orientation, bases(i)%angular_velocity)
            next(row+1:row+3) = next(row+1:row+3)-base_rates(:3,i)
            next(row+4:row+6) = next(row+4:row+6)- &
                matmul(matrix(row+4:row+6,k+3:k+6),qr)
        end do
        if (.not.all(ieee_is_finite(next))) then
            status = INITIAL_SINGULAR
            return
        end if
        if (maxval(abs(next)) > 1.0d-9*max(1.0d0, maxval(abs(gt)), &
            maxval(abs(speeds)), maxval(abs(base_rates)))) then
            status = INITIAL_INCONSISTENT
            return
        end if
        q = current
        v = step
        status = INITIAL_SUCCESS

    contains
        subroutine equations(x, f, jac, ok)
            real(real64), intent(in) :: x(:)
            real(real64), intent(out) :: f(:), jac(:,:)
            logical, intent(out) :: ok
            real(real64) :: plus(size(x)), minus(size(x)), xp, xm, value, h, diff
            real(real64) :: coeff(4), r(4)
            type(quaternion) :: target, p, unit, product
            type(joint) :: selected
            integer :: a, b, j, k, l, row0, body0
            logical :: is_angle, unused, valid_plus, valid_minus, alternate

            ok = .false.
            if (.not.all(ieee_is_finite(x))) return
            do j = 7, n, 7
                if (norm2(x(j-3:j)) < sqrt(epsilon(1.0d0))) return
            end do
            call model%constraints(x, f(:m), t)
            call model%jacobian(x, jac(:m,:))
            jac(m+1:,:) = 0.0d0
            do l = 1, size(coordinates)
                selected = assembly%get_joint(coordinate_joint(l))
                alternate = .false.
                if (selected%kind == spherical_joint) &
                    alternate = cos(guess(offsets(coordinate_joint(l))+1)) < 0.0d0
                call spatial_coordinate(assembly, x, selected, coordinate_part(l), &
                    alternate, value, is_angle, valid_plus)
                if (.not.valid_plus) return
                diff = value-values(l)
                if (is_angle) diff = atan2(sin(diff),cos(diff))
                f(m+l) = diff
                a = selected%body_a
                b = selected%body_b
                ! Differentiate only the two bodies touched by this joint.
                do j = 1, n
                    body0 = (j-1)/7+1
                    if (body0 /= a .and. body0 /= b) cycle
                    h = epsilon(1.0d0)**(1.0d0/3.0d0)*max(1.0d0,abs(x(j)))
                    plus = x
                    minus = x
                    plus(j) = plus(j)+h
                    minus(j) = minus(j)-h
                    call spatial_coordinate(assembly, plus, selected, coordinate_part(l), &
                        alternate, xp, unused, valid_plus)
                    call spatial_coordinate(assembly, minus, selected, coordinate_part(l), &
                        alternate, xm, unused, valid_minus)
                    if (.not.valid_plus .or. .not.valid_minus) return
                    diff = xp-xm
                    if (is_angle) diff = atan2(sin(diff),cos(diff))
                    jac(m+l,j) = diff/(2*h)
                end do
            end do
            do l = 1, nb
                body0 = bases(l)%body
                k = 7*body0-6
                row0 = m+size(coordinates)+6*(l-1)
                f(row0+1:row0+3) = x(k:k+2)-base_values(:3,l)
                do j = 1, 3
                    jac(row0+j,k+j-1) = 1.0d0
                end do
                target = quaternion(base_values(4:7,l))
                p = quaternion(x(k+3:k+6))
                product = conjg(target)*p
                r = product%to_array()
                f(row0+4:row0+6) = 2*r(2:4)
                do j = 1, 4
                    coeff = 0.0d0
                    coeff(j) = 1.0d0
                    unit = quaternion(coeff)
                    product = conjg(target)*unit
                    r = product%to_array()
                    jac(row0+4:row0+6,k+j+2) = 2*r(2:4)
                end do
            end do
            ok = all(ieee_is_finite(f)) .and. all(ieee_is_finite(jac))
        end subroutine
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve_initial_system(matrix, rhs, solution, info)
        real(real64), intent(inout) :: matrix(:,:)
        real(real64), intent(in) :: rhs(:)
        real(real64), intent(out) :: solution(:)
        integer, intent(out) :: info
        real(real64), allocatable :: left(:,:), right(:,:), singular(:), work(:)
        real(real64) :: query(1), column(size(solution),1)
        integer :: rows, n, pivots(size(solution)), lwork

        rows = size(matrix,1)
        n = size(matrix,2)
        info = 1
        if (.not.all(ieee_is_finite(matrix)) .or. &
            .not.all(ieee_is_finite(rhs))) return
        if (rows == n) then
            column(:,1) = rhs
            call dgetrf(n, n, matrix, n, pivots, info)
            if (info /= 0) return
            call dgetrs('N', n, 1, matrix, n, pivots, column, n, info)
            if (info /= 0) return
            solution = column(:,1)
        else
            allocate(left(rows,n), right(n,n), singular(n))
            call dgesvd('S', 'S', rows, n, matrix, rows, singular, left, rows, &
                right, n, query, -1, info)
            if (info /= 0) return
            if (.not.ieee_is_finite(query(1)) .or. query(1) < 1.0d0 .or. &
                query(1) >= real(huge(lwork),real64)) then
                info = 1
                return
            end if
            lwork = max(1,ceiling(query(1)))
            allocate(work(lwork))
            call dgesvd('S', 'S', rows, n, matrix, rows, singular, left, rows, &
                right, n, work, lwork, info)
            if (info /= 0) return
            if (.not.all(ieee_is_finite(singular))) then
                info = 1
                return
            end if
            if (singular(n) <= epsilon(1.0d0)*max(rows,n)*singular(1)) then
                info = 1
                return
            end if
            solution = matmul(transpose(right),matmul(transpose(left),rhs)/singular)
        end if
        if (.not.all(ieee_is_finite(solution))) info = 1
    end subroutine

! ------------------------------------------------------------------------------
    pure function cross(a, b) result(c)
        real(real64), intent(in) :: a(3), b(3)
        real(real64) :: c(3)
        c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), &
            a(1)*b(2)-a(2)*b(1)]
    end function

! ------------------------------------------------------------------------------
    subroutine spatial_coordinate(assembly, q, edge, part, alternate, value, is_angle, valid)
        !! Evaluate one local joint coordinate using the joint%motion chart.
        type(mechanism), intent(in) :: assembly
        real(real64), intent(in) :: q(:)
        type(joint), intent(in) :: edge
        integer, intent(in) :: part
        logical, intent(in) :: alternate
        real(real64), intent(out) :: value
        logical, intent(out) :: is_angle, valid
        type(rigid_pose) :: a, b, relative, body_pose
        type(rigid_body) :: body
        type(quaternion) :: orientation
        real(real64) :: r(3,3), c
        integer :: side, id, frame, k

        valid = .false.
        is_angle = .false.
        value = 0.0d0
        do side = 1, 2
            id = merge(edge%body_a, edge%body_b, side == 1)
            frame = merge(edge%frame_a, edge%frame_b, side == 1)
            body_pose = rigid_pose()
            if (id > 0) then
                k = 7*id-6
                if (.not.all(ieee_is_finite(q(k:k+6)))) return
                if (norm2(q(k+3:k+6)) < sqrt(epsilon(1.0d0))) return
                body = assembly%get_body(id)
                orientation = quaternion(q(k+3:k+6))
                call orientation%normalize()
                body_pose%orientation = orientation
                body_pose%position = q(k:k+2) - &
                    matmul(orientation%to_matrix(),body%center_of_mass)
            end if
            if (side == 1) then
                a = body_pose%compose(assembly%get_frame(id,frame))
            else
                b = body_pose%compose(assembly%get_frame(id,frame))
            end if
        end do
        relative = a%inverse()
        relative = relative%compose(b)
        r = relative%orientation%to_matrix()
        select case (edge%kind)
        case (revolute_joint, cylindrical_joint, planar_joint)
            if (edge%kind == cylindrical_joint .and. part == 2) then
                value = relative%position(3)
            else if (edge%kind == planar_joint .and. part <= 2) then
                value = relative%position(part)
            else
                if (norm2(r(1:2,1)) < 1.0d-8) return
                value = atan2(r(2,1),r(1,1))
                is_angle = .true.
            end if
        case (prismatic_joint)
            value = relative%position(3)
        case (universal_joint)
            is_angle = .true.
            if (part == 1) then
                if (norm2([r(3,2),r(2,2)]) < 1.0d-8) return
                value = atan2(r(3,2),r(2,2))
            else
                if (norm2([r(1,3),r(1,1)]) < 1.0d-8) return
                value = atan2(r(1,3),r(1,1))
            end if
        case (spherical_joint)
            is_angle = .true.
            c = norm2(r(1:2,1))
            if (c < 1.0d-8) return
            select case (part)
            case (1)
                value = atan2(r(2,1),r(1,1))
            case (2)
                value = atan2(-r(3,1),c)
            case (3)
                value = atan2(r(3,2),r(3,3))
            end select
            if (alternate) then
                if (part == 2) then
                    value = acos(-1.0d0)-value
                else
                    value = value+acos(-1.0d0)
                end if
                value = atan2(sin(value),cos(value))
            end if
        case default
            return
        end select
        valid = ieee_is_finite(value)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine seed_poses(assembly, guess, offsets, bases, poses, status)
        !! Seed each graph component from ground or one explicit body pose.
        type(mechanism), intent(in) :: assembly
        real(real64), intent(in) :: guess(:)
        integer, intent(in) :: offsets(:)
        type(floating_base_state), intent(in), optional :: bases(:)
        type(rigid_pose), intent(out) :: poses(0:)
        integer, intent(out) :: status
        logical, allocatable :: known(:)
        real(real64) :: p(4)
        integer :: i

        allocate(known(0:assembly%body_count()), source=.false.)
        known(0) = .true.
        call propagate()
        status = INITIAL_INVALID_INPUT
        if (present(bases)) then
            do i = 1, size(bases)
                if (bases(i)%body < 1 .or. bases(i)%body > assembly%body_count()) return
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
        status = INITIAL_DISCONNECTED
        if (.not.all(known)) return
        status = INITIAL_SUCCESS
    contains
        subroutine propagate()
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
                    transform = assembly%relative_pose(j, &
                        guess(offsets(j):offsets(j+1)-1))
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
end module
