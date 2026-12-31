! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module constraint_fixtures
    !! A prescribed motion for the diagnostics tests.
    use iso_fortran_env, only : real64
    implicit none
    private
    public :: held

contains
! ------------------------------------------------------------------------------
    function held(t) result(target)
        !! Hold a hinge at zero.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64) :: target(3)
            !! Displacement, velocity and acceleration.

        target = 0.0d0*t
    end function
! ------------------------------------------------------------------------------
end module

program linkage_constraint_tests
    use iso_fortran_env, only : real64
    use linkage
    use constraint_fixtures, only : held
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: zero(3) = 0.0d0
    real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
    real(real64), parameter :: y(3) = [0.0d0,1.0d0,0.0d0]
    real(real64), parameter :: angle = 0.5d0
    real(real64), parameter :: flat = -acos(0.0d0)

    call check_pendulum()
    call check_four_bar()
    call check_motion()
    call check_last_estimate()
    call finish_tests()
contains
! ------------------------------------------------------------------------------
    subroutine pendulum(assembly, length, elements)
        !! A link pinned to ground about z, mass center length from the pin.
        type(mechanism), intent(out) :: assembly
            !! The mechanism.
        real(real64), intent(in) :: length
            !! Pin to mass center distance.
        type(motion_constraint), intent(in), optional :: elements(:)
            !! Optional prescribed motions.
        type(rigid_body) :: bodies(1)

        bodies(1)%frames = [rigid_pose(-length*x)]
        call assembly%initialize(bodies, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, motions=elements)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine four_bar(assembly)
        !! A parallelogram with unit cranks and a coupler of length two.
        type(mechanism), intent(out) :: assembly
            !! The mechanism.
        type(rigid_body) :: bodies(3)

        bodies(1)%frames = [rigid_pose(-0.5d0*y), rigid_pose(0.5d0*y)]
        bodies(2)%frames = [rigid_pose(-x), rigid_pose(x)]
        bodies(3)%frames = bodies(1)%frames
        call assembly%initialize(bodies, [ &
            joint(revolute_joint,0,1,1,1), &
            joint(revolute_joint,1,2,2,1), &
            joint(revolute_joint,2,3,2,2), &
            joint(revolute_joint,3,0,1,2)], &
            [rigid_pose(), rigid_pose(2.0d0*x)], zero)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_pendulum()
        !! Rank, motion mode, row map, column selection and scaling.
        type(mechanism) :: assembly
        type(planar_mechanism) :: model, large
        type(constraint_analysis) :: analysis
        real(real64), allocatable :: mode(:,:), values(:)
        type(constraint_row), allocatable :: map(:)
        real(real64) :: q(3)
        integer :: status

        if (analysis%rank() /= 0 .or. size(analysis%rows()) /= 0) &
            error stop "results before evaluation"

        call pendulum(assembly, 1.0d0)
        call model%initialize(assembly)
        q = [cos(angle), sin(angle), angle]
        call analysis%evaluate(model, q, status)
        if (status /= SOLVE_SUCCESS) error stop "pendulum analysis"
        if (analysis%rank() /= 2 .or. analysis%mobility() /= 1 .or. &
            analysis%redundancy() /= 0 .or. &
            size(analysis%dependent_rows()) /= 0) error stop "pendulum rank"
        call check_close("assembled pendulum", analysis%residuals(), &
            [0.0d0,0.0d0])
        mode = analysis%motion_modes()
        call check_close("pendulum motion", mode(:,1)/mode(3,1), &
            [-sin(angle), cos(angle), 1.0d0])
        map = analysis%rows()
        if (map(2)%describe() /= &
            "joint 1 (revolute, bodies 0-1), equation 2") &
            error stop "row description"
        values = analysis%singular_values()

        ! Changing the unit of length must not change the verdict.
        call pendulum(assembly, 1.0d3)
        call large%initialize(assembly)
        call analysis%evaluate(large, [1.0d3*q(1:2), q(3)], status)
        call check_close("unit independence", analysis%singular_values(), &
            values)
        call check_close("length scale", [analysis%used_length_scale()], &
            [1.0d3])

        call analysis%evaluate(model, q, status, free=[1,2])
        if (analysis%column_count() /= 2 .or. analysis%mobility() /= 0) &
            error stop "held angle"

        call analysis%evaluate(model, q, status, free=[1,1])
        if (status /= SOLVE_INVALID_INPUT .or. analysis%rank() /= 0) &
            error stop "duplicate column"
        call analysis%evaluate(model, q(1:2), status)
        if (status /= SOLVE_INVALID_INPUT) error stop "coordinate count"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_four_bar()
        !! Redundancy of a planar loop modeled spatially, and the change point.
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        type(constraint_analysis) :: analysis
        type(constraint_row), allocatable :: involved(:)
        real(real64), allocatable :: modes(:,:), jac(:,:), product(:)
        real(real64) :: q(9), qs(21)
        integer :: i, status

        call four_bar(assembly)
        call plane%initialize(assembly)
        call space%initialize(assembly)

        q = [0.0d0,0.5d0,0.0d0, 1.0d0,1.0d0,0.0d0, 2.0d0,0.5d0,0.0d0]
        call analysis%evaluate(plane, q, status)
        if (analysis%mobility() /= 1 .or. analysis%redundancy() /= 0) &
            error stop "planar four bar"

        qs = 0.0d0
        do i = 1, 3
            qs(7*i-6:7*i-5) = q(3*i-2:3*i-1)
            qs(7*i-3) = 1.0d0
        end do
        call analysis%evaluate(space, qs, status)
        if (status /= SOLVE_SUCCESS) error stop "spatial four bar"
        call check_close("assembled spatial loop", &
            [maxval(abs(analysis%residuals()))], [0.0d0])
        if (analysis%row_count() /= 23 .or. analysis%mobility() /= 1 .or. &
            analysis%redundancy() /= 3) error stop "spatial redundancy"
        involved = analysis%dependent_rows()
        if (size(involved) < 4 .or. &
            any(involved%kind /= CONSTRAINT_JOINT)) &
            error stop "dependent rows"
        jac = analysis%jacobian()
        modes = analysis%dependency_modes()
        do i = 1, size(modes,2)
            product = matmul(transpose(jac), modes(:,i))
            call check_close("dependency", [maxval(abs(product))], [0.0d0], &
                1.0d-10)
        end do
        modes = analysis%motion_modes()
        deallocate(product)
        product = matmul(jac, modes(:,1))
        call check_close("spatial motion", [maxval(abs(product))], [0.0d0], &
            1.0d-10)

        ! Folded flat, the loop gains an instantaneous motion.
        q = [0.5d0,0.0d0,flat, 2.0d0,0.0d0,0.0d0, 2.5d0,0.0d0,flat]
        call analysis%evaluate(plane, q, status)
        if (analysis%mobility() /= 2 .or. analysis%redundancy() /= 1 .or. &
            analysis%condition_ratio() > 1.0d-8) error stop "change point"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_motion()
        !! A prescribed hinge appears as its own row.
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(constraint_analysis) :: analysis
        type(motion_constraint) :: drive(1)
        type(constraint_row), allocatable :: map(:)
        integer :: status

        drive(1)%hinge = 1
        drive(1)%profile => held
        call pendulum(assembly, 1.0d0, drive)
        call model%initialize(assembly)
        call analysis%evaluate(model, [x(1),0.0d0,0.0d0], status)
        if (analysis%mobility() /= 0) error stop "driven mobility"
        map = analysis%rows()
        if (map(3)%kind /= CONSTRAINT_MOTION .or. map(3)%index /= 1 .or. &
            map(3)%is_length) error stop "motion row"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_last_estimate()
        !! Failed solves and assemblies leave an estimate to examine.
        type(mechanism) :: assembly
        type(planar_mechanism) :: model, assembled
        type(spatial_mechanism) :: space
        type(linkage_newton_solver) :: solver
        type(constraint_analysis) :: analysis
        type(iteration_behavior) :: info
        real(real64), allocatable :: estimate(:), q(:), v(:)
        real(real64) :: start(3), trial(3)
        integer :: status

        call solver%get_last_estimate(estimate)
        if (allocated(estimate)) error stop "estimate before solve"

        call pendulum(assembly, 1.0d0)
        call model%initialize(assembly)
        ! The mass center cannot reach a height of two.
        start = [0.5d0, 2.0d0, 1.0d0]
        trial = start
        call solver%solve(model, trial, [1,3], status)
        if (status == SOLVE_SUCCESS) error stop "unreachable closure"
        call check_close("unchanged coordinates", trial, start)
        call solver%get_last_estimate(estimate)
        if (.not.allocated(estimate)) error stop "missing estimate"
        call check_close("held coordinate", estimate(2:2), [2.0d0])
        call analysis%evaluate(model, estimate, status)
        if (status /= SOLVE_SUCCESS .or. &
            maxval(abs(analysis%residuals())) < 0.1d0) &
            error stop "failed estimate analysis"

        call solver%solve(model, trial, [1,1], status)
        call solver%get_last_estimate(estimate)
        if (allocated(estimate)) error stop "stale estimate"

        ! Two conflicting angles for one pin.
        call solver%assemble(assembly, assembled, [0.0d0], [1,1], &
            [0.0d0,1.0d0], [0.0d0,0.0d0], q, v, status)
        if (status == SOLVE_SUCCESS) error stop "conflicting assembly"

        call solver%assemble(assembly, assembled, [0.0d0], [1], [angle], &
            [1.0d0], q, v, status)
        call solver%get_last_estimate(estimate)
        call check_close("assembly estimate", estimate, q)

        ! A rejected spatial request must not report the previous solve.
        call solver%assemble(assembly, space, [0.0d0], [9], [0.0d0], &
            [0.0d0], q, v, status)
        if (status == SOLVE_SUCCESS) error stop "bad coordinate index"
        info = solver%get_behavior()
        if (info%iter_count /= 0 .or. info%converge_on_fcn) &
            error stop "stale spatial behavior"
    end subroutine
! ------------------------------------------------------------------------------
end program
