! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_nonlin_solvers
    !! Provided implementations of [[nonlinear_solver]]. All use analytic
    !! Jacobians. Continuation is only used when explicitly selected.
    use iso_fortran_env, only : real64
    use linkage_equations, only : nonlinear_equations, SOLVE_SUCCESS, &
        SOLVE_SINGULAR, SOLVE_NO_CONVERGENCE, SOLVE_STOPPED
    use linkage_nonlinear_solver, only : nonlinear_solver, solver_monitor
    use nonlin_multi_eqn_mult_var, only : equation_solver, vecfcn_helper, &
        vecfcn, jacobianfcn, iteration_monitor
    use nonlin_solve, only : newton_solver
    use nonlin_least_squares, only : least_squares_solver
    use nonlin_continuation, only : continuation_solver
    use nonlin_types, only : iteration_behavior
    implicit none
    private
    public :: linkage_newton_solver
    public :: linkage_full_newton_solver
    public :: linkage_least_squares_solver
    public :: linkage_continuation_solver

    type, extends(nonlinear_solver) :: linkage_newton_solver
        !! nonlin's Newton method with a backtracking line search. Falls back
        !! to Levenberg-Marquardt when there are more equations than unknowns.
        logical :: use_line_search = .true.
            !! Disable to take full Newton steps.
    contains
        procedure :: iterate => newton_iterate
    end type

    type, extends(nonlinear_solver) :: linkage_full_newton_solver
        !! Undamped Newton iteration using the structure of the equations,
        !! such as the banded ordering of variational steps.
    contains
        procedure :: iterate => full_newton_iterate
    end type

    type, extends(nonlinear_solver) :: linkage_least_squares_solver
        !! nonlin's Levenberg-Marquardt method.
    contains
        procedure :: iterate => least_squares_iterate
    end type

    type, extends(nonlinear_solver) :: linkage_continuation_solver
        !! Follow the Newton homotopy F(x) = (1 - lambda) F(x0) from the
        !! initial estimate x0. Useful near singular configurations, though it
        !! cannot guarantee which branch is followed through one. Here
        !! max_iterations limits each corrector rather than the path length.
        !! The homotopy path generally does not exist when there are more
        !! equations than unknowns, so such systems fall back to
        !! Levenberg-Marquardt, and the monitor receives no lambda.
        logical :: pseudo_arclength = .true.
            !! Follow arc length so the path may turn in lambda.
        real(real64) :: initial_step = 1.0d-1
            !! First continuation step.
        real(real64) :: minimum_step = 1.0d-8
            !! Give up when the step must shrink below this.
    contains
        procedure :: iterate => continuation_iterate
    end type

    type :: solve_context
        !! Passed to the nonlin callbacks through their args argument.
        class(nonlinear_equations), pointer :: equations => null()
            !! Active system.
        procedure(solver_monitor), pointer, nopass :: monitor => null()
            !! User's progress observer.
        real(real64), pointer :: lambda => null()
            !! Latest continuation parameter, associated only by continuation.
        integer :: max_iterations = huge(0)
            !! Iteration limit enforced through the monitor.
    end type

    type, extends(continuation_solver) :: newton_homotopy
        !! nonlin's continuation solver with H = F(x) - (1 - lambda) F(x0).
    contains
        procedure :: homotopy => nh_homotopy
        procedure :: homotopy_jacobian => nh_jacobian
        procedure :: homotopy_lambda_derivative => nh_lambda_derivative
    end type

contains
! ------------------------------------------------------------------------------
    subroutine newton_iterate(this, x, status)
        !! Newton iteration, or Levenberg-Marquardt for rectangular systems.
        class(linkage_newton_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(inout), dimension(:) :: x
            !! Estimate to improve.
        integer, intent(out) :: status
            !! A SOLVE_* code.
        type(newton_solver) :: solver
        type(solve_context) :: context

        if (this%equation_count() /= size(x)) then
            call levenberg_marquardt(this, x, status)
            return
        end if
        call solver%set_use_line_search(this%use_line_search)
        context%max_iterations = this%max_iterations
        call run(this, solver, context, x, status)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine least_squares_iterate(this, x, status)
        !! Levenberg-Marquardt iteration.
        class(linkage_least_squares_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(inout), dimension(:) :: x
            !! Estimate to improve.
        integer, intent(out) :: status
            !! A SOLVE_* code.

        call levenberg_marquardt(this, x, status)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine levenberg_marquardt(this, x, status)
        !! Shared by the least squares solver and the rectangular fallbacks.
        class(nonlinear_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(inout), dimension(:) :: x
            !! Estimate to improve.
        integer, intent(out) :: status
            !! A SOLVE_* code.
        type(least_squares_solver) :: solver
        type(solve_context) :: context

        context%max_iterations = this%max_iterations
        call run(this, solver, context, x, status)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine continuation_iterate(this, x, status)
        !! Path following from the initial estimate, or Levenberg-Marquardt for
        !! rectangular systems.
        class(linkage_continuation_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(inout), dimension(:) :: x
            !! Start of the path, replaced by its end.
        integer, intent(out) :: status
            !! A SOLVE_* code.
        type(newton_homotopy) :: solver
        type(solve_context) :: context
        real(real64), target :: lambda

        if (this%equation_count() /= size(x)) then
            call levenberg_marquardt(this, x, status)
            return
        end if
        lambda = 0.0d0
        context%lambda => lambda
        call solver%set_use_pseudo_arclength(this%pseudo_arclength)
        call solver%set_initial_step(this%initial_step)
        call solver%set_minimum_step(this%minimum_step)
        call solver%set_max_corrector_iterations(this%max_iterations)
        call run(this, solver, context, x, status)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine run(this, solver, context, x, status)
        !! Configure and execute a nonlin solver on the active equations.
        class(nonlinear_solver), intent(inout) :: this
            !! Source of the settings and equations; receives the behavior.
        class(equation_solver), intent(inout) :: solver
            !! Method-specific settings already applied.
        type(solve_context), intent(inout) :: context
            !! Holds the iteration limit; the rest is filled here.
        real(real64), intent(inout), dimension(:) :: x
            !! Estimate to improve.
        integer, intent(out) :: status
            !! A SOLVE_* code.
        type(vecfcn_helper) :: helper
        type(iteration_behavior) :: behavior
        procedure(vecfcn), pointer :: fcn
        procedure(jacobianfcn), pointer :: jac
        procedure(iteration_monitor), pointer :: monitor
        real(real64) :: work(size(x)), f(this%equation_count())
        integer :: evaluations

        context%equations => this%get_equations()
        context%monitor => this%monitor
        fcn => context_residual
        jac => context_jacobian
        monitor => context_monitor
        call helper%set_fcn(fcn, size(f), size(x))
        call helper%set_jacobian(jac)

        ! Line searches and correctors need several evaluations per iteration,
        ! and a continuation path takes many correctors.
        evaluations = 100*min(this%max_iterations, huge(0)/1000)
        if (associated(context%lambda)) evaluations = 10*evaluations
        call solver%set_max_fcn_evals(evaluations)

        ! Only a small residual counts as convergence; stagnation does not.
        ! Pseudo-arclength reuses the variable tolerance for its arc length
        ! constraint, so continuation needs an attainable value.
        call solver%set_fcn_tolerance(this%tolerance)
        if (associated(context%lambda)) then
            call solver%set_var_tolerance(this%tolerance)
        else
            call solver%set_var_tolerance(tiny(1.0d0))
        end if
        call solver%set_gradient_tolerance(tiny(1.0d0))
        call solver%set_require_residual_convergence(.true.)
        call solver%set_iteration_monitor(monitor)

        ! A failed nonlin solve still returns its last iterate.
        work = x
        call solver%solve(helper, work, f, behavior, args=context)
        x = work
        call this%set_behavior(behavior)

        if (behavior%stopped_by_monitor) then
            status = SOLVE_STOPPED
            ! The iteration limit also stops the solver through the monitor.
            if (behavior%iter_count >= context%max_iterations) &
                status = SOLVE_NO_CONVERGENCE
        else if (behavior%singular_jacobian) then
            status = SOLVE_SINGULAR
        else if (behavior%converge_on_fcn) then
            status = SOLVE_SUCCESS
        else
            status = SOLVE_NO_CONVERGENCE
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine context_residual(x, f, args)
        !! nonlin residual callback.
        real(real64), intent(in), dimension(:) :: x
            !! Unknowns.
        real(real64), intent(out), dimension(:) :: f
            !! Residuals.
        class(*), intent(in), optional :: args
            !! The solve_context.

        select type (args)
        type is (solve_context)
            call args%equations%residual(x, f)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine context_jacobian(x, jac, args)
        !! nonlin analytic Jacobian callback.
        real(real64), intent(in), dimension(:) :: x
            !! Unknowns.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Derivatives.
        class(*), intent(in), optional :: args
            !! The solve_context.

        select type (args)
        type is (solve_context)
            call args%equations%differentiate(x, jac)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine context_monitor(iter, x, fvec, stop, args)
        !! nonlin monitor callback: enforce the iteration limit and forward
        !! progress to the user's monitor.
        integer, intent(in) :: iter
            !! Iterations completed.
        real(real64), intent(in), dimension(:) :: x
            !! Current estimate.
        real(real64), intent(in), dimension(:) :: fvec
            !! Residual of the system nonlin is solving at x.
        logical, intent(inout) :: stop
            !! Set true to abandon the solve.
        class(*), intent(in), optional :: args
            !! The solve_context.
        real(real64) :: f(size(fvec))

        select type (args)
        type is (solve_context)
            stop = iter >= args%max_iterations
            if (.not.associated(args%monitor)) return
            if (associated(args%lambda)) then
                ! fvec is the homotopy residual; report the true equations.
                call args%equations%residual(x, f)
                call args%monitor( &
                    iter, &
                    x, &
                    maxval(abs(f)), &
                    stop, &
                    args%lambda &
                )
            else
                call args%monitor(iter, x, maxval(abs(fvec)), stop)
            end if
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine full_newton_iterate(this, x, status)
        !! Take full Newton steps until the residual meets the tolerance.
        class(linkage_full_newton_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(inout), dimension(:) :: x
            !! Estimate to improve.
        integer, intent(out) :: status
            !! A SOLVE_* code.
        real(real64) :: f(this%equation_count()), step(size(x))
        logical :: valid, stop_requested
        integer :: iter, info

        status = SOLVE_NO_CONVERGENCE
        do iter = 0, this%max_iterations
            call this%residual(x, f, valid)
            if (.not.valid) return
            if (iter > 0) then
                call this%report_progress(iter, x, f, stop_requested)
                if (maxval(abs(f)) <= this%tolerance) exit
                if (stop_requested) then
                    status = SOLVE_STOPPED
                    return
                end if
            end if
            if (iter == this%max_iterations) return
            call this%solve_linear(x, f, step, info)
            if (info /= 0) then
                ! A negative info is an invalid system rather than singular.
                if (info > 0) status = SOLVE_SINGULAR
                return
            end if
            x = x + step
        end do
        status = SOLVE_SUCCESS
    end subroutine

! ------------------------------------------------------------------------------
    subroutine nh_homotopy(this, fcn, x, x0, lambda, h, args)
        !! H = F(x) - (1 - lambda) F(x0), zero at x0 when lambda is zero.
        class(newton_homotopy), intent(inout) :: this
            !! Continuation solver.
        class(vecfcn_helper), intent(inout) :: fcn
            !! Target system F.
        real(real64), intent(in), dimension(:) :: x
            !! Point on the path.
        real(real64), intent(in), dimension(:) :: x0
            !! Start of the path.
        real(real64), intent(in) :: lambda
            !! Continuation parameter.
        real(real64), intent(out), dimension(:) :: h
            !! Homotopy residual.
        class(*), intent(in), optional :: args
            !! The solve_context, which records lambda for the monitor.
        real(real64) :: f0(size(h))

        select type (args)
        type is (solve_context)
            args%lambda = lambda
        end select
        call fcn%fcn(x0, f0, args)
        call fcn%fcn(x, h, args)
        h = h - (1.0d0 - lambda)*f0
    end subroutine

! ------------------------------------------------------------------------------
    subroutine nh_jacobian(this, fcn, x, x0, lambda, jac, args)
        !! dH/dx is the Jacobian of F.
        class(newton_homotopy), intent(inout) :: this
            !! Continuation solver.
        class(vecfcn_helper), intent(inout) :: fcn
            !! Target system F.
        real(real64), intent(inout), dimension(:) :: x
            !! Point on the path, unchanged.
        real(real64), intent(in), dimension(:) :: x0
            !! Start of the path.
        real(real64), intent(in) :: lambda
            !! Continuation parameter.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Homotopy Jacobian.
        class(*), intent(in), optional :: args
            !! The solve_context.

        call fcn%jacobian(x, jac, args=args)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine nh_lambda_derivative(this, fcn, x, x0, lambda, deriv, args)
        !! dH/dlambda = F(x0).
        class(newton_homotopy), intent(inout) :: this
            !! Continuation solver.
        class(vecfcn_helper), intent(inout) :: fcn
            !! Target system F.
        real(real64), intent(in), dimension(:) :: x
            !! Point on the path.
        real(real64), intent(in), dimension(:) :: x0
            !! Start of the path.
        real(real64), intent(in) :: lambda
            !! Continuation parameter.
        real(real64), intent(out), dimension(:) :: deriv
            !! Derivative with respect to lambda.
        class(*), intent(in), optional :: args
            !! The solve_context.

        call fcn%fcn(x0, deriv, args)
    end subroutine
! ------------------------------------------------------------------------------
end module
