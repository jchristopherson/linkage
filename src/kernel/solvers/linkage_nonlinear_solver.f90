! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_nonlinear_solver
    !! The public face of every nonlinear solve in the library. Extend
    !! [[nonlinear_solver]] to supply a custom iteration; the mechanism
    !! equations, validation and success test are shared.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, &
        ieee_quiet_nan
    use linkage_equations, only : nonlinear_equations, solve_dense, &
        SOLVE_SUCCESS, SOLVE_INVALID_INPUT, SOLVE_SINGULAR, &
        SOLVE_NO_CONVERGENCE, SOLVE_INCONSISTENT, SOLVE_STOPPED
    use linkage_configuration, only : planar_configuration, &
        spatial_configuration
    use linkage_initial_state, only : floating_base_state, planar_assembly, &
        spatial_assembly
    use linkage_mechanism, only : mechanism
    use linkage_planar, only : planar_mechanism
    use linkage_spatial, only : spatial_mechanism
    use nonlin_types, only : iteration_behavior
    implicit none
    private
    public :: nonlinear_solver
    public :: solver_monitor

    abstract interface
        subroutine solver_monitor(iteration, x, residual_norm, stop, lambda)
            !! Observe the progress of a solve.
            import real64
            integer, intent(in) :: iteration
                !! Iterations, or continuation steps, completed.
            real(real64), intent(in), dimension(:) :: x
                !! Current estimate of the unknowns.
            real(real64), intent(in) :: residual_norm
                !! Largest absolute equation value at x.
            logical, intent(inout) :: stop
                !! Set true to abandon the solve with SOLVE_STOPPED.
            real(real64), intent(in), optional :: lambda
                !! Continuation parameter, only supplied by continuation.
        end subroutine
    end interface

    type, abstract :: nonlinear_solver
        !! Solver settings and the operations available to an iteration.
        !! Assign monitor to observe each iteration.
        real(real64) :: tolerance = 1.0d-11
            !! Absolute infinity-norm tolerance on the equations.
        integer :: max_iterations = 40
            !! Iteration limit of the underlying method.
        procedure(solver_monitor), pointer, nopass :: monitor => null()
            !! Optional progress observer.
        logical :: record_history = .false.
            !! Keep the per-iteration convergence history of each solve.
        class(nonlinear_equations), pointer, private :: equations => null()
            !! System of the active solve, null otherwise.
        type(iteration_behavior), private :: behavior
            !! Behavior of the most recent solve.
        logical, private :: has_behavior = .false.
            !! True once behavior has been initialized.
        real(real64), allocatable, private, dimension(:) :: estimate
            !! Coordinates reached by the most recent solve or assembly.
    contains
        procedure(solver_iterate), deferred :: iterate
        procedure, private :: solve_planar
        procedure, private :: solve_spatial
        generic :: solve => solve_planar, solve_spatial
        procedure, private :: assemble_planar
        procedure, private :: assemble_spatial
        generic :: assemble => assemble_planar, assemble_spatial
        procedure, non_overridable :: solve_equations
        procedure, non_overridable :: equation_count
        procedure, non_overridable :: residual
        procedure, non_overridable :: jacobian
        procedure, non_overridable :: solve_linear
        procedure, non_overridable :: report_progress
        procedure, non_overridable :: get_equations
        procedure, non_overridable :: get_behavior
        procedure, non_overridable :: set_behavior
        procedure, non_overridable :: get_last_estimate
        procedure, non_overridable, private :: reset_behavior
    end type

    abstract interface
        subroutine solver_iterate(this, x, status)
            !! Improve x toward F(x) = 0. Custom solvers implement this using
            !! equation_count, residual, jacobian, solve_linear and
            !! report_progress.
            import nonlinear_solver
            import real64
            class(nonlinear_solver), intent(inout) :: this
                !! The solver, bound to the active equations.
            real(real64), intent(inout), dimension(:) :: x
                !! Initial estimate on entry, best estimate on return.
            integer, intent(out) :: status
                !! A SOLVE_* code describing why iteration ended. The caller
                !! verifies success against the residual.
        end subroutine
    end interface

contains
! ------------------------------------------------------------------------------
    subroutine solve_equations(this, equations, x, status, last)
        !! Validate, iterate on a copy and verify. x changes only on success.
        !! This is the entry point of the library's own analyses; users call
        !! solve or assemble.
        class(nonlinear_solver), intent(inout) :: this
            !! Solver to apply.
        class(nonlinear_equations), intent(inout), target :: equations
            !! System to solve.
        real(real64), intent(inout), dimension(:) :: x
            !! Initial estimate, replaced by the solution on success.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        real(real64), intent(out), optional, dimension(:) :: last
            !! Final iterate, whether or not it solves the equations.
        real(real64) :: work(size(x)), f(equations%equation_count)
        logical :: valid

        if (present(last)) last = x
        status = SOLVE_INVALID_INPUT
        call this%reset_behavior()
        if (.not.ieee_is_finite(this%tolerance) .or. this%tolerance <= 0.0d0 &
            .or. this%max_iterations < 1) return
        if (size(x) < 1 .or. size(x) /= equations%unknown_count .or. &
            equations%equation_count < size(x)) return
        if (.not.all(ieee_is_finite(x))) return
        call equations%residual(x, f, valid)
        if (.not.valid) then
            status = SOLVE_SINGULAR
            return
        end if
        if (maxval(abs(f)) <= this%tolerance) then
            status = SOLVE_SUCCESS
            this%behavior%converge_on_fcn = .true.
            return
        end if

        work = x
        this%equations => equations
        call this%iterate(work, status)
        this%equations => null()
        if (present(last)) last = work

        ! The residual, not the iteration's claim, decides success.
        call equations%residual(work, f, valid)
        if (valid .and. maxval(abs(f)) <= this%tolerance) then
            x = work
            status = SOLVE_SUCCESS
        else if (status == SOLVE_SUCCESS) then
            status = SOLVE_NO_CONVERGENCE
        end if

        ! Make the flags agree with the verdict. A backend's stop flag also
        ! covers the iteration limit, which is not a user's request.
        this%behavior%converge_on_fcn = status == SOLVE_SUCCESS
        this%behavior%stopped_by_monitor = status == SOLVE_STOPPED
        if (status == SOLVE_SINGULAR) this%behavior%singular_jacobian = .true.
        if (.not.this%record_history) call discard_history(this%behavior)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine discard_history(behavior)
        !! Drop the convergence history, keeping the counts and flags.
        type(iteration_behavior), intent(inout) :: behavior
            !! Behavior to trim.
        type(iteration_behavior) :: trimmed

        trimmed = iteration_behavior(1)
        trimmed%iter_count = behavior%iter_count
        trimmed%fcn_count = behavior%fcn_count
        trimmed%jacobian_count = behavior%jacobian_count
        trimmed%gradient_count = behavior%gradient_count
        trimmed%converge_on_fcn = behavior%converge_on_fcn
        trimmed%converge_on_chng = behavior%converge_on_chng
        trimmed%converge_on_zero_diff = behavior%converge_on_zero_diff
        trimmed%singular_jacobian = behavior%singular_jacobian
        trimmed%stopped_by_monitor = behavior%stopped_by_monitor
        behavior = trimmed
    end subroutine

! ------------------------------------------------------------------------------
    subroutine reset_behavior(this)
        !! Clear the record of the previous solve.
        class(nonlinear_solver), intent(inout) :: this
            !! Active solver.

        this%behavior = iteration_behavior(1)
        this%has_behavior = .true.
        if (allocated(this%estimate)) deallocate(this%estimate)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine get_last_estimate(this, q)
        !! The coordinates reached by the most recent solve or assembly, even
        !! if it failed, for use with constraint_analysis. After a failure they
        !! need not satisfy the constraints.
        class(nonlinear_solver), intent(in) :: this
            !! Solver which performed the solve.
        real(real64), allocatable, intent(out), dimension(:) :: q
            !! Every model coordinate. Unallocated if nothing was attempted,
            !! such as after invalid input.

        if (allocated(this%estimate)) q = this%estimate
    end subroutine

! ------------------------------------------------------------------------------
    function get_behavior(this) result(behavior)
        !! Behavior of the most recent solve or assembly. Counts and flags are
        !! zero and false before the first solve and after invalid input.
        !! converge_on_fcn and stopped_by_monitor agree with the status.
        class(nonlinear_solver), intent(in) :: this
            !! Solver which performed the solve.
        type(iteration_behavior) :: behavior
            !! Iteration and evaluation counts, convergence flags and, if
            !! record_history was set, the convergence history.

        if (this%has_behavior) then
            behavior = this%behavior
        else
            behavior = iteration_behavior(1)
        end if
    end function

! ------------------------------------------------------------------------------
    subroutine set_behavior(this, behavior)
        !! Replace the record of the active solve. For iterate implementations
        !! which delegate to a library that reports its own behavior; others
        !! need not call it.
        class(nonlinear_solver), intent(inout) :: this
            !! Active solver.
        type(iteration_behavior), intent(in) :: behavior
            !! Initialized record from the delegate.

        this%behavior = behavior
        this%has_behavior = .true.
    end subroutine

! ------------------------------------------------------------------------------
    pure integer function equation_count(this) result(n)
        !! Number of equations in the active solve. Only valid inside iterate.
        class(nonlinear_solver), intent(in) :: this
            !! Active solver.

        n = this%equations%equation_count
    end function

! ------------------------------------------------------------------------------
    subroutine residual(this, x, f, valid)
        !! Evaluate the active equations. Only valid inside iterate.
        class(nonlinear_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(in), dimension(:) :: x
            !! Unknowns.
        real(real64), intent(out), dimension(:) :: f
            !! equation_count residuals, large where undefined.
        logical, intent(out), optional :: valid
            !! False where the equations are undefined.

        this%behavior%fcn_count = this%behavior%fcn_count + 1
        call this%equations%residual(x, f, valid)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jacobian(this, x, jac)
        !! Analytic Jacobian of the active equations. Only valid inside
        !! iterate.
        class(nonlinear_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(in), dimension(:) :: x
            !! A point where residual reports valid.
        real(real64), intent(out), dimension(:,:) :: jac
            !! equation_count by size(x) matrix.

        this%behavior%jacobian_count = this%behavior%jacobian_count + 1
        call this%equations%differentiate(x, jac)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve_linear(this, x, f, step, info)
        !! Solve J(x) step = -f using any structure of the equations. Only
        !! valid inside iterate.
        class(nonlinear_solver), intent(inout) :: this
            !! Active solver.
        real(real64), intent(in), dimension(:) :: x
            !! Point at which J is formed.
        real(real64), intent(in), dimension(:) :: f
            !! Residual at x.
        real(real64), intent(out), dimension(:) :: step
            !! Correction to add to x.
        integer, intent(out) :: info
            !! Zero on success, positive if singular.

        this%behavior%jacobian_count = this%behavior%jacobian_count + 1
        call this%equations%linear_step(x, f, step, info)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine report_progress(this, iteration, x, f, stop, lambda)
        !! Record an iterate and forward it to the monitor, if any. History
        !! entries hold only the residual; step and gradient norms are NaN.
        class(nonlinear_solver), intent(inout) :: this
            !! Active solver.
        integer, intent(in) :: iteration
            !! Iterations completed.
        real(real64), intent(in), dimension(:) :: x
            !! Current estimate.
        real(real64), intent(in), dimension(:) :: f
            !! Residual at x.
        logical, intent(out) :: stop
            !! True if the monitor asks to abandon the solve.
        real(real64), intent(in), optional :: lambda
            !! Continuation parameter.
        real(real64) :: nan

        this%behavior%iter_count = iteration
        if (this%record_history) then
            nan = ieee_value(nan, ieee_quiet_nan)
            call this%behavior%log_iteration( &
                max(maxval(abs(f)), tiny(1.0d0)), &
                nan, &
                nan &
            )
        end if
        stop = .false.
        if (.not.associated(this%monitor)) return
        call this%monitor(iteration, x, maxval(abs(f)), stop, lambda)
    end subroutine

! ------------------------------------------------------------------------------
    function get_equations(this) result(equations)
        !! Handle on the active system, for solvers that hand callbacks to
        !! external libraries. Null outside iterate.
        class(nonlinear_solver), intent(in) :: this
            !! Active solver.
        class(nonlinear_equations), pointer :: equations

        equations => this%equations
    end function

! ------------------------------------------------------------------------------
    subroutine solve_planar(this, model, q, free, status, t)
        !! Solve closure for the listed coordinates. Other coordinates remain
        !! fixed and the starting estimate selects the assembly branch. On
        !! failure q is unchanged; invalid input is reported through status.
        class(nonlinear_solver), intent(inout) :: this
            !! Solver to apply.
        class(planar_mechanism), intent(in), target :: model
            !! Initialized mechanism.
        real(real64), intent(inout), dimension(:) :: q
            !! Initial estimate; replaced by a solution only on success.
        integer, intent(in), dimension(:) :: free
            !! Distinct one-based unknown indices, at most one per constraint.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        real(real64), intent(in), optional :: t
            !! Prescribed motion time, default zero.
        type(planar_configuration) :: equations

        status = SOLVE_INVALID_INPUT
        call this%reset_behavior()
        if (.not.valid_unknowns( &
            model%coordinate_count(), &
            model%constraint_count(), &
            q, &
            free, &
            t &
        )) return
        equations%model => model
        equations%free = free
        equations%q = q
        if (present(t)) equations%time = t
        equations%equation_count = model%constraint_count()
        equations%unknown_count = size(free)
        call solve_free(this, equations, free, q, status)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve_spatial(this, model, q, free, status, t)
        !! Spatial counterpart of closure solving. The quaternion norm rows
        !! are included, so free whole quaternions rather than single parts.
        !! On failure q is unchanged; invalid input is reported through status.
        class(nonlinear_solver), intent(inout) :: this
            !! Solver to apply.
        class(spatial_mechanism), intent(in), target :: model
            !! Initialized mechanism.
        real(real64), intent(inout), dimension(:) :: q
            !! Seven coordinates per body; changed only on success.
        integer, intent(in), dimension(:) :: free
            !! Distinct one-based unknown indices, at most one per constraint.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        real(real64), intent(in), optional :: t
            !! Prescribed motion time, default zero.
        type(spatial_configuration) :: equations

        status = SOLVE_INVALID_INPUT
        call this%reset_behavior()
        if (.not.valid_unknowns( &
            model%coordinate_count(), &
            model%constraint_count(), &
            q, &
            free, &
            t &
        )) return
        equations%model => model
        equations%free = free
        equations%q = q
        if (present(t)) equations%time = t
        equations%equation_count = model%constraint_count()
        equations%unknown_count = size(free)
        call solve_free(this, equations, free, q, status)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve_free(this, equations, free, q, status)
        !! Solve for the freed coordinates and keep the estimate reached.
        class(nonlinear_solver), intent(inout) :: this
            !! Solver to apply.
        class(nonlinear_equations), intent(inout), target :: equations
            !! Closure equations in q(free).
        integer, intent(in), dimension(:) :: free
            !! Unknown indices.
        real(real64), intent(inout), dimension(:) :: q
            !! Coordinates; changed only on success.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        real(real64) :: x(size(free)), last(size(free))

        x = q(free)
        call this%solve_equations(equations, x, status, last)
        if (status /= SOLVE_INVALID_INPUT) then
            this%estimate = q
            this%estimate(free) = last
        end if
        if (status == SOLVE_SUCCESS) q(free) = x
    end subroutine

! ------------------------------------------------------------------------------
    logical function valid_unknowns(n, m, q, free, t) result(valid)
        !! Check a closure request against the model dimensions.
        integer, intent(in) :: n
            !! Coordinate count, zero for an uninitialized model.
        integer, intent(in) :: m
            !! Constraint count.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates, which must be finite.
        integer, intent(in), dimension(:) :: free
            !! Unknown indices, which must be distinct and in range.
        real(real64), intent(in), optional :: t
            !! Time, which must be finite.
        integer :: i

        valid = .false.
        if (n == 0 .or. size(q) /= n) return
        if (size(free) < 1 .or. size(free) > min(m,n)) return
        if (.not.all(ieee_is_finite(q))) return
        if (present(t)) then
            if (.not.ieee_is_finite(t)) return
        end if
        do i = 1, size(free)
            if (free(i) < 1 .or. free(i) > n) return
            if (any(free(:i-1) == free(i))) return
        end do
        valid = .true.
    end function

! ------------------------------------------------------------------------------
    subroutine assemble_planar( &
        this, &
        assembly, &
        model, &
        guess, &
        joints, &
        angles, &
        speeds, &
        q, &
        v, &
        status, &
        time, &
        bases &
    )
        !! Assemble from one coordinate guess per joint, then constrain the
        !! listed independent coordinates and rates. Guesses select branches.
        !! On failure q and v are unallocated. Floating components require
        !! exactly one base; combined equations must have full column rank.
        !! Invalid input is reported through status.
        class(nonlinear_solver), intent(inout) :: this
            !! Solver for the position equations.
        type(mechanism), intent(in) :: assembly
            !! Physical mechanism with planar revolute and prismatic joints.
        type(planar_mechanism), intent(out), target :: model
            !! Analysis model initialized from the assembly.
        real(real64), intent(in), dimension(:) :: guess
            !! One angle or signed slide guess per joint.
        integer, intent(in), dimension(:) :: joints
            !! IDs of independent revolute or prismatic joints.
        real(real64), intent(in), dimension(:) :: angles
            !! Angle or signed slide of each independent joint.
        real(real64), intent(in), dimension(:) :: speeds
            !! Rate of each independent joint.
        real(real64), allocatable, intent(out), dimension(:) :: q
            !! Mass-center positions and angles.
        real(real64), allocatable, intent(out), dimension(:) :: v
            !! Physical coordinate rates.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        real(real64), intent(in), optional :: time
            !! Initial time for prescribed motions; defaults to zero.
        type(floating_base_state), intent(in), optional, dimension(:) :: bases
            !! One body-origin pose and twist per ungrounded component.
        type(planar_assembly) :: equations
        real(real64), allocatable, dimension(:) :: x, rates, rhs
        real(real64), allocatable, dimension(:,:) :: matrix

        call this%reset_behavior()
        call equations%prepare( &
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
        if (status /= SOLVE_SUCCESS) return
        call solve_positions(this, equations, x, status)
        if (status /= SOLVE_SUCCESS) return
        call equations%rates(x, matrix, rhs)
        call solve_rates(matrix, rhs, 1.0d-10, rates, status)
        if (status /= SOLVE_SUCCESS) return
        q = x
        v = rates
    end subroutine

! ------------------------------------------------------------------------------
    subroutine assemble_spatial( &
        this, &
        assembly, &
        model, &
        guess, &
        coordinates, &
        values, &
        speeds, &
        q, &
        v, &
        status, &
        time, &
        bases &
    )
        !! Assemble joint coordinates in joint%motion order, with one optional
        !! world pose and twist per ungrounded component. Coordinate indices
        !! refer to the concatenated joint-coordinate list, not joint IDs.
        !! The guesses select loop and spherical Euler branches. On failure
        !! q and v are unallocated. The combined equations must have full
        !! column rank and compatible prescribed values and rates. Invalid
        !! input is reported through status.
        class(nonlinear_solver), intent(inout) :: this
            !! Solver for the position equations.
        type(mechanism), intent(in) :: assembly
            !! Physical mechanism with any supported spatial joint kinds.
        type(spatial_mechanism), intent(out), target :: model
            !! Analysis model initialized from the assembly.
        real(real64), intent(in), dimension(:) :: guess
            !! Packed joint coordinate guesses.
        integer, intent(in), dimension(:) :: coordinates
            !! Distinct one-based indices into the packed joint coordinates.
        real(real64), intent(in), dimension(:) :: values
            !! Value of each listed coordinate.
        real(real64), intent(in), dimension(:) :: speeds
            !! Rate of each listed coordinate.
        real(real64), allocatable, intent(out), dimension(:) :: q
            !! World mass-center poses.
        real(real64), allocatable, intent(out), dimension(:) :: v
            !! World linear velocities and quaternion rates.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        real(real64), intent(in), optional :: time
            !! Initial time for prescribed motions; defaults to zero.
        type(floating_base_state), intent(in), optional, dimension(:) :: bases
            !! One body-origin pose and world twist per ungrounded component.
        type(spatial_assembly) :: equations
        real(real64), allocatable, dimension(:) :: x, rates, rhs
        real(real64), allocatable, dimension(:,:) :: matrix

        call this%reset_behavior()
        call equations%prepare( &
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
        if (status /= SOLVE_SUCCESS) return
        call solve_positions(this, equations, x, status)
        if (status /= SOLVE_SUCCESS) return
        call equations%rates(x, matrix, rhs)
        call solve_rates(matrix, rhs, 1.0d-9, rates, status)
        if (status /= SOLVE_SUCCESS) return
        q = x
        v = rates
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve_positions(this, equations, x, status)
        !! Solve assembly positions and keep the estimate reached.
        class(nonlinear_solver), intent(inout) :: this
            !! Solver to apply.
        class(nonlinear_equations), intent(inout), target :: equations
            !! Assembly equations.
        real(real64), intent(inout), dimension(:) :: x
            !! Initial estimate, replaced by the solution on success.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        real(real64) :: last(size(x))

        call this%solve_equations(equations, x, status, last)
        if (status /= SOLVE_INVALID_INPUT) this%estimate = last
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve_rates(matrix, rhs, tolerance, v, status)
        !! Solve the linear velocity equations and reject inconsistent rates.
        real(real64), intent(in), dimension(:,:) :: matrix
            !! Position equation Jacobian.
        real(real64), intent(in), dimension(:) :: rhs
            !! Prescribed rates.
        real(real64), intent(in) :: tolerance
            !! Allowed error relative to max(1, largest prescribed rate).
        real(real64), allocatable, intent(out), dimension(:) :: v
            !! Coordinate rates.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS, SOLVE_SINGULAR or SOLVE_INCONSISTENT.
        real(real64), allocatable, dimension(:,:) :: factors
        real(real64), allocatable, dimension(:) :: error
        integer :: info

        allocate(v(size(matrix,2)))
        factors = matrix
        call solve_dense(factors, rhs, v, info)
        status = SOLVE_SINGULAR
        if (info /= 0) return
        error = matmul(matrix, v) - rhs
        if (.not.all(ieee_is_finite(error))) return
        status = SOLVE_INCONSISTENT
        if (maxval(abs(error)) > tolerance*max(1.0d0,maxval(abs(rhs)))) return
        status = SOLVE_SUCCESS
    end subroutine
! ------------------------------------------------------------------------------
end module
