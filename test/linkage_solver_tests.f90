! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module solver_fixtures
    !! A minimal user-written solver and a recording progress monitor.
    use iso_fortran_env, only : real64
    use linkage, only : nonlinear_solver, SOLVE_SUCCESS, SOLVE_SINGULAR, &
        SOLVE_NO_CONVERGENCE, SOLVE_STOPPED
    implicit none
    private
    public :: custom_newton
    public :: observe
    public :: calls
    public :: lambda_calls
    public :: stop_requested

    integer :: calls = 0
        !! Monitor invocations since last reset.
    integer :: lambda_calls = 0
        !! Invocations which supplied a continuation parameter.
    logical :: stop_requested = .false.
        !! Ask the monitor to abandon the solve.

    type, extends(nonlinear_solver) :: custom_newton
        !! Undamped Newton iteration written against the public operations.
    contains
        procedure :: iterate => custom_iterate
    end type

contains
! ------------------------------------------------------------------------------
    subroutine custom_iterate(this, x, status)
        !! Take full Newton steps until converged.
        class(custom_newton), intent(inout) :: this
            !! Active solver.
        real(real64), intent(inout), dimension(:) :: x
            !! Estimate to improve.
        integer, intent(out) :: status
            !! A SOLVE_* code.
        real(real64) :: f(this%equation_count()), step(size(x))
        integer :: i, info
        logical :: stop

        do i = 1, this%max_iterations
            call this%residual(x, f)
            call this%solve_linear(x, f, step, info)
            status = SOLVE_SINGULAR
            if (info /= 0) return
            x = x + step
            call this%residual(x, f)
            call this%report_progress(i, x, f, stop)
            status = SOLVE_STOPPED
            if (stop) return
            status = SOLVE_SUCCESS
            if (maxval(abs(f)) <= this%tolerance) return
        end do
        status = SOLVE_NO_CONVERGENCE
    end subroutine

! ------------------------------------------------------------------------------
    subroutine observe(iteration, x, residual_norm, stop, lambda)
        !! Count the calls and stop on request.
        integer, intent(in) :: iteration
            !! Iterations completed.
        real(real64), intent(in), dimension(:) :: x
            !! Current estimate.
        real(real64), intent(in) :: residual_norm
            !! Largest absolute residual.
        logical, intent(inout) :: stop
            !! Set true to abandon the solve.
        real(real64), intent(in), optional :: lambda
            !! Continuation parameter.

        if (iteration < 0 .or. size(x) < 1 .or. residual_norm < 0.0d0) &
            error stop "monitor arguments"
        calls = calls + 1
        if (present(lambda)) lambda_calls = lambda_calls + 1
        if (stop_requested) stop = .true.
    end subroutine
! ------------------------------------------------------------------------------
end module

program linkage_solver_tests
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : ode_results
    use solver_fixtures, only : custom_newton, observe, calls, lambda_calls, &
        stop_requested
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: x_axis(3) = [1.0d0,0.0d0,0.0d0]
    real(real64), parameter :: zero(3) = 0.0d0
    real(real64), parameter :: angle = 0.5d0

    call check_solvers()
    call check_spatial()
    call check_variational()
    call finish_tests()
contains
! ------------------------------------------------------------------------------
    subroutine pendulum(assembly)
        !! A link of length two pinned to ground about z.
        type(mechanism), intent(out) :: assembly
            !! The mechanism.
        type(rigid_body) :: bodies(1)

        bodies(1)%frames = [rigid_pose(-x_axis)]
        call assembly%initialize(bodies, [joint(revolute_joint,0,1)], &
            [rigid_pose()], [0.0d0,-9.81d0,0.0d0])
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_solver(solver, model)
        !! Solve the pendulum closure at a given height from a poor estimate,
        !! then verify that a monitor stop leaves the estimate unchanged.
        class(nonlinear_solver), intent(inout) :: solver
            !! Solver under test.
        type(planar_mechanism), intent(in) :: model
            !! The pendulum.
        real(real64) :: q(3), estimate(3)
        integer :: status

        estimate = [1.0d0, sin(angle), 0.2d0]
        q = estimate
        solver%monitor => observe
        calls = 0
        stop_requested = .false.
        call solver%solve(model, q, [1,3], status)
        if (status /= SOLVE_SUCCESS) error stop "closure solve"
        if (calls < 1) error stop "monitor was not called"
        call check_close("closure solution", q, &
            [cos(angle),sin(angle),angle], 1.0d-9)

        q = estimate
        stop_requested = .true.
        call solver%solve(model, q, [1,3], status)
        if (status /= SOLVE_STOPPED) error stop "monitor stop"
        call check_close("stopped estimate", q, estimate)
        stop_requested = .false.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_solvers()
        !! Every provided solver and a user extension share one contract.
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(linkage_newton_solver) :: newton
        type(linkage_full_newton_solver) :: full
        type(linkage_least_squares_solver) :: squares
        type(linkage_continuation_solver) :: continuation
        type(custom_newton) :: custom
        real(real64) :: q(3)
        integer :: status

        call pendulum(assembly)
        call model%initialize(assembly)
        call check_solver(newton, model)
        newton%use_line_search = .false.
        call check_solver(newton, model)
        call check_solver(full, model)
        call check_solver(squares, model)
        call check_solver(custom, model)
        lambda_calls = 0
        call check_solver(continuation, model)
        if (lambda_calls < 1) error stop "continuation parameter missing"
        continuation%pseudo_arclength = .false.
        call check_solver(continuation, model)

        call check_behavior(model)

        q = [1.0d0, 0.0d0, 0.0d0]
        call newton%solve(model, q, [1,1], status)
        if (status /= SOLVE_INVALID_INPUT) error stop "duplicate unknown"
        newton%tolerance = 0.0d0
        call newton%solve(model, q, [1,3], status)
        if (status /= SOLVE_INVALID_INPUT) error stop "zero tolerance"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_behavior(model)
        !! Counts, flags and opt-in history for backend and custom iterations.
        type(planar_mechanism), intent(in) :: model
            !! The pendulum.
        type(linkage_newton_solver) :: newton
        type(custom_newton) :: custom
        type(iteration_behavior) :: info
        type(convergence_history) :: history
        real(real64) :: q(3)
        integer :: status

        info = newton%get_behavior()
        if (info%iter_count /= 0 .or. info%converge_on_fcn) &
            error stop "behavior before solve"

        q = [1.0d0, sin(angle), 0.2d0]
        call newton%solve(model, q, [1,3], status)
        info = newton%get_behavior()
        if (.not.info%converge_on_fcn .or. info%iter_count < 1 .or. &
            info%fcn_count < 1 .or. info%jacobian_count < 1) &
            error stop "newton behavior"
        history = info%get_convergence_history()
        if (size(history%log_residual) /= 0) error stop "unrequested history"

        newton%record_history = .true.
        q = [1.0d0, sin(angle), 0.2d0]
        call newton%solve(model, q, [1,3], status)
        info = newton%get_behavior()
        history = info%get_convergence_history()
        if (size(history%log_residual) < 1) error stop "newton history"

        custom%record_history = .true.
        q = [1.0d0, sin(angle), 0.2d0]
        call custom%solve(model, q, [1,3], status)
        info = custom%get_behavior()
        history = info%get_convergence_history()
        if (size(history%log_residual) /= info%iter_count .or. &
            info%jacobian_count /= info%iter_count) &
            error stop "custom behavior"

        custom%max_iterations = 1
        q = [1.0d0, sin(angle), 0.2d0]
        call custom%solve(model, q, [1,3], status)
        info = custom%get_behavior()
        if (status /= SOLVE_NO_CONVERGENCE .or. info%iter_count /= 1 .or. &
            info%converge_on_fcn .or. info%stopped_by_monitor) &
            error stop "iteration limit behavior"

        call custom%solve(model, q, [1,1], status)
        info = custom%get_behavior()
        if (info%iter_count /= 0 .or. info%fcn_count /= 0) &
            error stop "stale behavior"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_spatial()
        !! Square and overdetermined quaternion closure of the pendulum.
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(linkage_newton_solver) :: newton
        type(linkage_continuation_solver) :: continuation
        real(real64) :: q(7), expected(7)
        integer :: status

        call pendulum(assembly)
        call model%initialize(assembly)
        expected = [cos(angle), sin(angle), 0.0d0, cos(angle/2), 0.0d0, &
            0.0d0, sin(angle/2)]
        q = [1.0d0, sin(angle), 0.1d0, 0.98d0, 0.05d0, -0.05d0, 0.1d0]
        call newton%solve(model, q, [1,3,4,5,6,7], status)
        if (status /= SOLVE_SUCCESS) error stop "square spatial closure"
        call check_close("square spatial solution", q, expected, 1.0d-9)

        ! Six equations in five unknowns.
        q = [cos(angle), sin(angle), 0.1d0, 0.98d0, 0.05d0, -0.05d0, 0.1d0]
        call newton%solve(model, q, [3,4,5,6,7], status)
        if (status /= SOLVE_SUCCESS) error stop "rectangular spatial closure"
        call check_close("rectangular spatial solution", q, expected, 1.0d-9)

        q = [cos(angle), sin(angle), 0.1d0, 0.98d0, 0.05d0, -0.05d0, 0.1d0]
        continuation%monitor => observe
        lambda_calls = 0
        call continuation%solve(model, q, [3,4,5,6,7], status)
        if (lambda_calls /= 0) error stop "rectangular fallback"
        if (status /= SOLVE_SUCCESS) error stop "rectangular continuation"
        call check_close("continuation spatial solution", q, expected, 1.0d-9)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_variational()
        !! A user-selected iteration reproduces the default trajectory.
        real(real64), parameter :: times(3) = [0.0d0,0.05d0,0.1d0]
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(variational_integrator) :: reference, custom
        type(ode_results) :: expected, actual
        type(iteration_behavior) :: info
        real(real64) :: initial(6)
        integer :: i, status

        call pendulum(assembly)
        call model%initialize(assembly)
        initial = [1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
        call reference%solve(model, times, initial, status)
        if (status /= VI_SUCCESS) error stop "default variational solve"
        allocate(custom_newton :: custom%solver)
        custom%solver%monitor => observe
        calls = 0
        call custom%solve(model, times, initial, status)
        if (status /= VI_SUCCESS) error stop "custom variational solve"
        if (calls < 1) error stop "variational monitor was not called"
        expected = reference%get_ode_results()
        actual = custom%get_ode_results()
        do i = 1, size(times)
            call check_close("custom variational states", &
                actual%selected_state(i), expected%selected_state(i), 1.0d-9)
        end do

        stop_requested = .true.
        call custom%solve(model, times, initial, status)
        if (status /= VI_NO_CONVERGENCE) error stop "stopped variational solve"
        info = custom%get_behavior()
        if (.not.info%stopped_by_monitor) error stop "variational behavior"
        stop_requested = .false.
    end subroutine
! ------------------------------------------------------------------------------
end program
