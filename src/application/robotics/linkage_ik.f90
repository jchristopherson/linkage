! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_ik
    !! Local inverse kinematics for DH chains.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dpotrf, dpotrs
    use linkage_quaternions, only : quaternion, operator(*), conjg
    use linkage_rigid_body, only : rigid_pose
    use linkage_joints, only : revolute_joint, prismatic_joint
    use linkage_elements, only : force_element, force_law, compliant_stop
    use linkage_equations, only : SOLVE_SUCCESS, SOLVE_INVALID_INPUT, &
        SOLVE_NO_CONVERGENCE, SOLVE_SINGULAR
    use linkage_dh, only : dh_chain, dh_link
    implicit none
    private
    public :: ik_options, ik_result, solve_ik

    type :: ik_options
        !! Controls for a local, seed-directed solve.
        logical :: position_only = .false.
            !! Ignore the target orientation when true.
        real(real64) :: position_tolerance = 1.0d-8
            !! Required Euclidean position error in model length units.
        real(real64) :: orientation_tolerance = 1.0d-8
            !! Required shortest rotation angle in radians.
        integer :: max_iterations = 200
            !! Maximum number of accepted or rejected iterations.
    end type

    type :: ik_result
        !! Local solve outcome; failure does not establish unreachability.
        integer :: status = SOLVE_INVALID_INPUT
            !! SOLVE_SUCCESS, SOLVE_INVALID_INPUT, SOLVE_SINGULAR or
            !! SOLVE_NO_CONVERGENCE.
        real(real64), allocatable :: coordinates(:)
            !! Last feasible iterate; unallocated for invalid input.
        real(real64) :: position_error = huge(1.0d0)
            !! Euclidean tool position error.
        real(real64) :: orientation_error = huge(1.0d0)
            !! Shortest tool orientation error in radians.
        integer :: iterations = 0
            !! Number of attempted iterations.
    end type

contains
    function solve_ik(chain, target, seed, options, elements) result(result)
        !! Solve for a world-frame tool target. Compliant-stop thresholds
        !! supplied in elements are enforced as hard bounds during this solve.
        class(dh_chain), intent(in) :: chain
            !! Initialized serial DH chain.
        type(rigid_pose), intent(in) :: target
            !! Desired world-frame tool pose.
        real(real64), intent(in) :: seed(:)
            !! Feasible initial coordinates in DH row order.
        type(ik_options), intent(in), optional :: options
            !! Tolerances, task selection and iteration limit.
        type(force_element), intent(in), optional :: elements(:)
            !! Kernel elements; compliant joint stops define IK bounds.
        type(ik_result) :: result
            !! Status, last feasible coordinates and residual magnitudes.
        type(ik_options) :: settings
        type(dh_link) :: row
        class(force_law), allocatable :: law
        real(real64), allocatable :: lower(:), upper(:), q(:), trial(:)
        real(real64), allocatable :: jac(:,:), normal(:,:), rhs(:,:), gradient(:)
        real(real64) :: residual(6), shifted(6), candidate(6), components(4)
        real(real64) :: h, left, right, weight, damping, cost, newcost, step
        real(real64) :: pos, orient, trial_pos, trial_orient
        integer :: n, i, j, id, info, attempt, m
        logical :: accepted

        settings = ik_options()
        if (present(options)) settings = options
        n = chain%count()
        if (n == 0 .or. size(seed) /= n) return
        if (.not.all(ieee_is_finite(seed))) return
        if (.not.ieee_is_finite(settings%position_tolerance) .or. &
            .not.ieee_is_finite(settings%orientation_tolerance)) return
        if (settings%position_tolerance <= 0.0d0 .or. &
            settings%orientation_tolerance <= 0.0d0 .or. settings%max_iterations < 1) return
        components = target%orientation%to_array()
        if (.not.all(ieee_is_finite(target%position)) .or. &
            .not.all(ieee_is_finite(components))) return
        step = norm2(components)
        if (.not.ieee_is_finite(step) .or. step <= tiny(1.0d0)) return
        weight = settings%position_tolerance/settings%orientation_tolerance
        if (.not.ieee_is_finite(weight) .or. weight <= tiny(1.0d0)) return

        allocate(lower(n), upper(n), q(n), trial(n), jac(6,n), &
            normal(n,n), rhs(n,1), gradient(n))
        lower = -huge(1.0d0)
        upper = huge(1.0d0)
        if (present(elements)) then
            do i = 1, size(elements)
                call elements(i)%get_law(law)
                if (.not.allocated(law)) return
                select type (law)
                type is (compliant_stop)
                    if (.not.all(ieee_is_finite([law%limit, law%stiffness, law%damping]))) return
                    if (law%stiffness < 0.0d0 .or. law%damping < 0.0d0) return
                    if (elements(i)%body_a /= 0 .or. elements(i)%body_b /= 0 .or. &
                        elements(i)%frame_a /= 1 .or. elements(i)%frame_b /= 1) return
                    if (elements(i)%hinge > 0 .and. elements(i)%joint_id == 0) then
                        id = elements(i)%hinge
                        if (id > n) return
                        row = chain%get_link(id)
                        if (row%kind /= revolute_joint) return
                        if (abs(law%limit) >= acos(-1.0d0)) return
                    else if (elements(i)%joint_id > 0 .and. elements(i)%hinge == 0) then
                        id = elements(i)%joint_id
                        if (id > n) return
                        row = chain%get_link(id)
                        if (row%kind /= prismatic_joint) return
                    else
                        return
                    end if
                    if (law%upper) then
                        upper(id) = min(upper(id), law%limit)
                    else
                        lower(id) = max(lower(id), law%limit)
                    end if
                end select
            end do
        end if
        if (any(lower > upper)) return
        if (any(seed < lower) .or. any(seed > upper)) return
        q = seed
        m = 6
        if (settings%position_only) m = 3
        damping = 1.0d-4
        call pose_error(chain, q, target, weight, residual, pos, orient)
        result%status = SOLVE_NO_CONVERGENCE
        do i = 0, settings%max_iterations
            result%iterations = i
            if (pos <= settings%position_tolerance .and. &
                (settings%position_only .or. orient <= settings%orientation_tolerance)) then
                result%status = SOLVE_SUCCESS
                exit
            end if
            if (i == settings%max_iterations) exit
            result%iterations = i + 1
            do j = 1, n
                h = 1.0d-6 * max(1.0d0, abs(q(j)))
                left = max(lower(j), q(j)-h)
                right = min(upper(j), q(j)+h)
                jac(:,j) = 0.0d0
                if (right <= left) cycle
                trial = q
                trial(j) = right
                call pose_error(chain, trial, target, weight, shifted, trial_pos, trial_orient)
                trial(j) = left
                call pose_error(chain, trial, target, weight, candidate, trial_pos, trial_orient)
                jac(:,j) = (shifted-candidate)/(right-left)
                if (right > q(j) .and. left < q(j)) then
                    if (norm2(shifted(4:6)-candidate(4:6)) > 1.0d0*weight) then
                        if (norm2(shifted(4:6)-residual(4:6)) < &
                            norm2(candidate(4:6)-residual(4:6))) then
                            jac(:,j) = (shifted-residual)/(right-q(j))
                        else
                            jac(:,j) = (residual-candidate)/(q(j)-left)
                        end if
                    end if
                end if
            end do
            gradient = matmul(transpose(jac(:m,:)), residual(:m))
            do j = 1, n
                if ((q(j) <= lower(j) .and. gradient(j) > 0.0d0) .or. &
                    (q(j) >= upper(j) .and. gradient(j) < 0.0d0)) jac(:,j) = 0.0d0
            end do
            cost = norm2(residual(:m))
            accepted = .false.
            do attempt = 1, 16
                normal = matmul(transpose(jac(:m,:)), jac(:m,:))
                do j = 1, n
                    normal(j,j) = normal(j,j) + damping
                end do
                rhs(:,1) = -matmul(transpose(jac(:m,:)), residual(:m))
                call dpotrf('L', n, normal, n, info)
                if (info /= 0) then
                    result%status = SOLVE_SINGULAR
                    exit
                end if
                call dpotrs('L', n, 1, normal, n, rhs, n, info)
                if (info /= 0) then
                    result%status = SOLVE_SINGULAR
                    exit
                end if
                trial = max(lower, min(upper, q + rhs(:,1)))
                if (.not.all(ieee_is_finite(trial))) then
                    damping = damping*10.0d0
                    cycle
                end if
                call pose_error(chain, trial, target, weight, candidate, trial_pos, trial_orient)
                newcost = norm2(candidate(:m))
                if (newcost < cost) then
                    q = trial
                    residual = candidate
                    pos = trial_pos
                    orient = trial_orient
                    damping = max(1.0d-12, damping*0.3d0)
                    accepted = .true.
                    exit
                end if
                damping = damping*10.0d0
            end do
            if (.not.accepted) exit
        end do
        result%coordinates = q
        result%position_error = pos
        result%orientation_error = orient
    end function

    subroutine pose_error(chain, q, target, weight, residual, position, orientation)
        !! Compute position error and shortest world-axis rotation vector.
        class(dh_chain), intent(in) :: chain
            !! Initialized chain.
        real(real64), intent(in) :: q(:)
            !! Feasible coordinates.
        type(rigid_pose), intent(in) :: target
            !! Valid desired world pose.
        real(real64), intent(in) :: weight
            !! Relative orientation weight.
        real(real64), intent(out) :: residual(6)
            !! Position and weighted rotation-vector errors.
        real(real64), intent(out) :: position, orientation
            !! Unweighted position and angular error norms.
        type(rigid_pose), allocatable :: poses(:)
        type(quaternion) :: desired, current, delta
        real(real64) :: vector(3), magnitude
        integer :: k

        poses = chain%forward(q)
        residual(1:3) = poses(size(poses))%position-target%position
        position = norm2(residual(1:3))
        desired = target%orientation
        current = poses(size(poses))%orientation
        call desired%normalize()
        call current%normalize()
        delta = current * conjg(desired)
        vector = [delta%x, delta%y, delta%z]
        if (delta%w < 0.0d0) then
            vector = -vector
        else if (delta%w == 0.0d0) then
            k = maxloc(abs(vector), 1)
            if (vector(k) < 0.0d0) vector = -vector
        end if
        magnitude = norm2(vector)
        orientation = 2.0d0*atan2(magnitude, abs(delta%w))
        residual(4:6) = 0.0d0
        if (magnitude > tiny(1.0d0)) residual(4:6) = weight*orientation*vector/magnitude
    end subroutine
end module
