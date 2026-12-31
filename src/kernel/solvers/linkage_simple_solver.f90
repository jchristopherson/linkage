! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_simple_solver
    !! Convenience interface over the existing GGL and variational solvers.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use diffeq, only : bdf, ggl_container, ode_callback_error, ode_results
    use linkage_elements, only : element_set
    use linkage_planar, only : planar_mechanism
    use linkage_spatial, only : spatial_mechanism
    use linkage_planar_dae, only : configure_planar_dae, configure_spatial_dae
    use linkage_solver_results, only : linkage_results
    use linkage_variational, only : variational_integrator, VI_SUCCESS, &
        VI_INVALID_INPUT, VI_INCONSISTENT_STATE
    use linkage_equations, only : SOLVE_SUCCESS, SOLVE_INVALID_INPUT, &
        SOLVE_INCONSISTENT
    implicit none
    private
    public :: solve_linkage, linkage_solve_status
    public :: LINKAGE_BDF, LINKAGE_METHOD_VARIATIONAL
    public :: SOLVE_SUCCESS, SOLVE_INVALID_INPUT, SOLVE_INCONSISTENT
    public :: SOLVE_INITIALIZATION_FAILED, SOLVE_INTEGRATION_FAILED

    integer, parameter :: LINKAGE_BDF = 1, LINKAGE_METHOD_VARIATIONAL = 2
    ! The SOLVE_* codes shared with the nonlinear solvers occupy 0 to 2.
    integer, parameter :: SOLVE_INITIALIZATION_FAILED = 3
    integer, parameter :: SOLVE_INTEGRATION_FAILED = 4

    type :: linkage_solve_status
        integer :: code = SOLVE_SUCCESS
        integer :: backend_code = 0
    end type

contains
! ------------------------------------------------------------------------------
    subroutine solve_linkage(model, times, q, v, history, status, method, &
        absolute_tolerance, relative_tolerance, substeps)
        !! All requested times, including a two-point grid, are output samples.
        !! Failed solves leave history empty; backend_code preserves the DIFFEQ
        !! or variational error code. Physical states are never projected.
        class(element_set), intent(in) :: model
        real(real64), intent(in) :: times(:), q(:), v(:)
        type(linkage_results), intent(out) :: history
        type(linkage_solve_status), intent(out) :: status
        integer, intent(in), optional :: method, substeps
        real(real64), intent(in), optional :: absolute_tolerance, relative_tolerance
        type(ggl_container) :: dae
        type(bdf) :: adaptive
        type(variational_integrator) :: fixed
        type(ode_callback_error) :: err
        type(ode_results) :: raw, selected
        real(real64), allocatable :: state(:)
        real(real64) :: atol, rtol
        integer :: n, m, choice, i, vi_status
        logical :: consistent

        status%code = SOLVE_INVALID_INPUT
        choice = LINKAGE_BDF
        if (present(method)) choice = method
        if (choice /= LINKAGE_BDF .and. choice /= LINKAGE_METHOD_VARIATIONAL) return
        if (size(times) < 2) return
        if (.not.all(ieee_is_finite(times)) .or. &
            .not.all(ieee_is_finite(q)) .or. .not.all(ieee_is_finite(v))) return
        do i = 2, size(times)
            if (times(i) <= times(i-1)) return
        end do
        select type (model)
        type is (planar_mechanism)
            n = model%coordinate_count()
            m = model%constraint_count()
        type is (spatial_mechanism)
            n = model%coordinate_count()
            m = model%constraint_count()
        class default
            return
        end select
        if (n < 1 .or. m < 1 .or. m > n) return
        if (size(q) /= n .or. size(v) /= n) return
        select type (model)
        type is (spatial_mechanism)
            do i = 7, n, 7
                if (norm2(q(i-3:i)) < sqrt(epsilon(1.0d0))) return
            end do
        end select
        if (choice == LINKAGE_METHOD_VARIATIONAL) then
            if (present(absolute_tolerance) .or. present(relative_tolerance)) return
            if (present(substeps)) then
                if (substeps < 1) return
                fixed%substeps = substeps
            end if
            call fixed%solve(model, times, [q,v], vi_status)
            if (vi_status /= VI_SUCCESS) then
                status%code = SOLVE_INTEGRATION_FAILED
                if (vi_status == VI_INVALID_INPUT) status%code = SOLVE_INVALID_INPUT
                if (vi_status == VI_INCONSISTENT_STATE) status%code = SOLVE_INCONSISTENT
                status%backend_code = vi_status
                return
            end if
            raw = fixed%get_ode_results()
        else
            if (present(substeps)) return
            atol = 1.0d-9
            rtol = 1.0d-9
            if (present(absolute_tolerance)) atol = absolute_tolerance
            if (present(relative_tolerance)) rtol = relative_tolerance
            if (.not.ieee_is_finite(atol) .or. .not.ieee_is_finite(rtol)) return
            if (atol <= 0.0d0 .or. rtol <= 0.0d0) return
            select type (model)
            type is (planar_mechanism)
                call configure_planar_dae(model, dae)
            type is (spatial_mechanism)
                call configure_spatial_dae(model, dae)
            end select
            allocate(state(2*(n+m)), source=0.0d0)
            state(:2*n) = [q,v]
            consistent = dae%validate_initial_conditions(times(1), state, &
                1.0d-9, args=model, err=err)
            if (err%error_flag /= 0 .or. .not.consistent) then
                status%code = SOLVE_INCONSISTENT
                status%backend_code = err%error_flag
                return
            end if
            call dae%initialize_multipliers(times(1), state, args=model, err=err)
            if (err%error_flag /= 0) then
                status%code = SOLVE_INITIALIZATION_FAILED
                status%backend_code = err%error_flag
                return
            end if
            call adaptive%set_absolute_tolerance(atol)
            call adaptive%set_relative_tolerance(rtol)
            if (size(times) == 2) call adaptive%set_allow_overshoot(.false.)
            call adaptive%solve(dae, times, state, args=model, err=err)
            if (err%error_flag /= 0 .or. .not.adaptive%get_integration_successful()) then
                status%code = SOLVE_INTEGRATION_FAILED
                status%backend_code = err%error_flag
                return
            end if
            raw = adaptive%get_ode_results()
            ! DIFFEQ returns every internal step for a two-point input.
            if (size(times) == 2 .and. raw%count() >= 2) then
                selected = ode_results(2*(n+m), 2)
                selected%statistics = raw%statistics
                call selected%push(raw%solution_point(1), raw%selected_state(1))
                call selected%push(raw%solution_point(raw%count()), &
                    raw%selected_state(raw%count()))
                raw = selected
            end if
        end if
        status%code = SOLVE_INTEGRATION_FAILED
        if (raw%count() /= size(times)) return
        do i = 1, raw%count()
            if (.not.ieee_is_finite(raw%solution_point(i))) return
            if (.not.all(ieee_is_finite(raw%selected_state(i)))) return
            if (abs(raw%solution_point(i)-times(i)) > &
                8*spacing(max(abs(times(i)),1.0d0))) return
        end do
        select type (model)
        type is (planar_mechanism)
            call history%initialize(model, raw)
        type is (spatial_mechanism)
            call history%initialize(model, raw)
        end select
        status%code = SOLVE_SUCCESS
    end subroutine
end module
