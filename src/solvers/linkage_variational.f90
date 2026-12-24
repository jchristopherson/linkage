! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_variational
    !! Fixed-step discrete mechanics in maximal coordinates. Endpoint
    !! impulses enforce closure and tangent velocities. They are not the
    !! instantaneous reactions reported at output times.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dgetrf, dgetrs
    use diffeq, only : ggl_container, ode_callback_error, ode_results, &
        ode_results_statistics
    use linkage_elements, only : element_set
    use linkage_planar, only : planar_mechanism
    use linkage_spatial, only : spatial_mechanism
    use linkage_planar_dae, only : configure_planar_dae, configure_spatial_dae
    implicit none
    private
    public :: variational_integrator
    public :: VI_SUCCESS
    public :: VI_INVALID_INPUT
    public :: VI_INCONSISTENT_STATE
    public :: VI_SINGULAR
    public :: VI_NO_CONVERGENCE
    public :: VI_LOAD_FAILURE

    integer, parameter :: VI_SUCCESS = 0
    integer, parameter :: VI_INVALID_INPUT = 1
    integer, parameter :: VI_INCONSISTENT_STATE = 2
    integer, parameter :: VI_SINGULAR = 3
    integer, parameter :: VI_NO_CONVERGENCE = 4
    integer, parameter :: VI_LOAD_FAILURE = 5

    type :: variational_integrator
        !! Second-order constrained variational method. Use substeps to
        !! refine the fixed grid without changing the stored output times.
        integer :: substeps = 1
            !! Equal integration steps per output interval.
        integer :: max_iterations = 15
            !! Newton updates allowed per endpoint solve.
        real(real64) :: tolerance = 1.0d-11
            !! Absolute infinity-norm tolerance for the discrete equations.
        type(ode_results), private :: solution
    contains
        procedure :: solve
        procedure :: get_ode_results
    end type

contains
! ------------------------------------------------------------------------------
    function get_ode_results(this) result(solution)
        !! Copy completed samples and solver counters, including on failure.
        class(variational_integrator), intent(in) :: this
            !! Solver owning the most recent history.
        type(ode_results) :: solution
            !! DIFFEQ layout [q,v,lambda,mu] accepted by linkage_results.
        solution = this%solution
    end function

! ------------------------------------------------------------------------------
    subroutine solve(this, model, times, initial, status)
        !! Advance a planar or spatial model. Previous results are cleared
        !! even if validation fails. Omit status to stop on any failure.
        class(variational_integrator), intent(inout) :: this
            !! Solver settings and output history.
        class(element_set), intent(in) :: model
            !! Initialized planar_mechanism or spatial_mechanism.
        real(real64), intent(in), dimension(:) :: times
            !! At least two uniformly spaced increasing output times.
        real(real64), intent(in), dimension(:) :: initial
            !! Consistent [q,v] or GGL state. Multipliers are recomputed.
        integer, intent(out), optional :: status
            !! VI_SUCCESS or a VI_* failure code.
        type(ggl_container) :: dae
        type(ode_callback_error) :: err
        real(real64), allocatable, dimension(:) :: state
        real(real64) :: interval, h, t, next, roundoff
        integer :: i, j, n, m, code
        logical :: consistent

        call this%solution%clear_all()
        this%solution%statistics = ode_results_statistics()
        code = VI_INVALID_INPUT
        validation: block
            if (size(times) < 2 .or. this%substeps < 1 .or. &
                this%max_iterations < 1) exit validation
            if (.not.all(ieee_is_finite(times)) .or. &
                .not.all(ieee_is_finite(initial)) .or. &
                .not.ieee_is_finite(this%tolerance)) exit validation
            if (this%tolerance <= 0.0d0) exit validation
            interval = (times(size(times))-times(1))/(size(times)-1)
            h = interval/this%substeps
            roundoff = 16*spacing(maxval(abs(times)))
            ! Distinct callback times must be representable even at the
            ! largest time on the grid.
            if (h < spacing(maxval(abs(times)))) exit validation
            do i = 2, size(times)
                if (times(i) <= times(i-1)) exit validation
                if (abs(times(i)-times(i-1)-interval) > roundoff) &
                    exit validation
            end do
            select type (model)
            type is (planar_mechanism)
                n = model%coordinate_count()
                m = model%constraint_count()
                if (m < 1 .or. m > n) exit validation
                call configure_planar_dae(model, dae)
            type is (spatial_mechanism)
                n = model%coordinate_count()
                m = model%constraint_count()
                if (m < 1 .or. m > n) exit validation
                call configure_spatial_dae(model, dae)
            class default
                exit validation
            end select
            if (size(initial) /= 2*n .and. size(initial) /= 2*(n+m)) &
                exit validation
            allocate(state(2*(n+m)))
            state = 0.0d0
            state(:2*n) = initial(:2*n)
            select type (model)
            type is (spatial_mechanism)
                do i = 7, n, 7
                    if (norm2(state(i-3:i)) < sqrt(epsilon(1.0d0))) &
                        exit validation
                end do
            end select
            code = VI_INCONSISTENT_STATE
            consistent = dae%validate_initial_conditions(times(1), state, &
                this%tolerance, args=model, err=err)
            if (err%error_flag /= 0 .or. .not.consistent) exit validation
            code = VI_SUCCESS
        end block validation
        if (code == VI_SUCCESS) then
            this%solution = ode_results(size(state), size(times))
            outputs: do i = 1, size(times)
                if (i > 1) then
                    t = times(i-1)
                    do j = 1, this%substeps
                        next = times(i-1) + j*h
                        if (j == this%substeps) next = times(i)
                        call advance(this, model, dae, n, m, t, next, h, &
                            state(:n), state(n+1:2*n), code)
                        if (code /= VI_SUCCESS) then
                            this%solution%statistics%failed_steps = 1
                            exit outputs
                        end if
                        associate (s => this%solution%statistics)
                            s%successful_steps = s%successful_steps + 1
                        end associate
                        t = next
                    end do
                end if
                ! Use the continuous acceleration balance only at samples.
                ! Neither multiplier block participates in the next step.
                call dae%initialize_multipliers(times(i), state, &
                    args=model, err=err)
                if (err%error_flag /= 0) then
                    code = VI_LOAD_FAILURE
                    exit outputs
                end if
                call this%solution%push(times(i), state)
            end do outputs
        end if
        if (present(status)) then
            status = code
        else
            select case (code)
            case (VI_INVALID_INPUT)
                error stop "variational: invalid model, grid or settings"
            case (VI_INCONSISTENT_STATE)
                error stop "variational: inconsistent initial state"
            case (VI_SINGULAR)
                error stop "variational: singular step equations"
            case (VI_NO_CONVERGENCE)
                error stop "variational: step failed; reduce step size"
            case (VI_LOAD_FAILURE)
                error stop "variational: reaction recovery failed"
            end select
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine advance(this, model, dae, n, m, t, next, h, q, v, code)
        !! Solve the two forced discrete Legendre transforms. For planar
        !! bodies this reduces to RATTLE with trapezoidal endpoint forces.
        class(variational_integrator), intent(inout) :: this
            !! Settings and cumulative integration statistics.
        class(element_set), intent(in) :: model
            !! Equations shared with the DAE adapter.
        type(ggl_container), intent(in) :: dae
            !! Provides the model's constraint and mass callbacks.
        integer, intent(in) :: n, m
            !! Coordinate and constraint counts.
        real(real64), intent(in) :: t, next, h
            !! Step endpoints and fixed step size.
        real(real64), intent(inout) :: q(n), v(n)
            !! Physical state, changed only after both stages converge.
        integer, intent(out) :: code
            !! VI_SUCCESS, VI_SINGULAR or VI_NO_CONVERGENCE.
        real(real64) :: mass(n,n), g0(m,n), g1(m,n), g(m), gt(m), gtt(m)
        real(real64) :: w(n), q1(n), v1(n), force(n), p(n), left(n)
        real(real64) :: impulse(m), matrix(n+m,n+m), rhs(n+m,1)
        integer :: iter, k

        code = VI_NO_CONVERGENCE
        call dae%mass_matrix(t, q, mass, model)
        call dae%constraint_jacobian(t, q, g0, model)
        call loads(t, q, v, force)
        p = matmul(mass,v) + 0.5d0*h*force
        w = v
        impulse = 0.0d0
        do iter = 0, this%max_iterations
            ! Solve for the chord velocity rather than subtracting nearby
            ! poses to reconstruct momentum after a small step.
            q1 = q + h*w
            if (.not.all(ieee_is_finite(q1))) return
            select type (model)
            type is (spatial_mechanism)
                do k = 7, n, 7
                    if (norm2(q1(k-3:k)) < sqrt(epsilon(1.0d0))) return
                end do
                call model%discrete_momentum(q, w, h, left, matrix(:n,:n))
            type is (planar_mechanism)
                left = matmul(mass,w)
                matrix(:n,:n) = mass
            end select
            call dae%constraints(next, q1, g, model)
            call dae%constraint_jacobian(next, q1, g1, model)
            rhs(:n,1) = p - left - matmul(impulse,g0)
            rhs(n+1:,1) = -g
            if (converged()) exit
            if (iter == this%max_iterations) return
            ! dg/dw = h G1. Scale only the linear system, not the
            ! convergence check: g/h amplifies roundoff at small steps.
            rhs(n+1:,1) = -g/h
            if (.not.correction(g0)) return
            w = w + rhs(:n,1)
            impulse = impulse + rhs(n+1:,1)
        end do

        ! D2 supplies the incoming momentum. The final impulse is normal
        ! to the NEW configuration and enforces G v + g_t = 0.
        select type (model)
        type is (spatial_mechanism)
            do k = 7, n, 7
                ! Stay on the local branch of the rotational Legendre map.
                if (dot_product(q(k-3:k),q1(k-3:k)) <= sqrt(0.5d0)) return
            end do
            call model%discrete_momentum(q, w, 0.0d0, p)
            call dae%mass_matrix(next, q1, mass, model)
        type is (planar_mechanism)
            p = left
        end select
        call model%time_derivatives(next, gt, gtt)
        impulse = 0.0d0
        v1 = w
        do iter = 0, this%max_iterations
            if (.not.all(ieee_is_finite(v1))) return
            call loads(next, q1, v1, force)
            rhs(:n,1) = p + 0.5d0*h*force - matmul(mass,v1) - &
                matmul(impulse,g1)
            rhs(n+1:,1) = -matmul(g1,v1) - gt
            if (converged()) exit
            if (iter == this%max_iterations) return
            matrix(:n,:n) = mass
            if (model%velocity_dependent()) call velocity_tangent()
            if (.not.correction(g1)) return
            v1 = v1 + rhs(:n,1)
            impulse = impulse + rhs(n+1:,1)
        end do
        q = q1
        v = v1
        code = VI_SUCCESS
    contains
        subroutine loads(time, position, speed, value)
            !! Evaluate only external loads, not continuous gyroscopic terms.
            real(real64), intent(in) :: time, position(n), speed(n)
            real(real64), intent(out) :: value(n)
            select type (model)
            type is (planar_mechanism)
                call model%applied_force(value, position, speed, time)
            type is (spatial_mechanism)
                call model%external_force(position, speed, value, time)
            end select
            associate (s => this%solution%statistics)
                s%function_evaluations = s%function_evaluations + 1
            end associate
        end subroutine

        subroutine velocity_tangent()
            !! Motor commands may be arbitrary functions of speed. Only
            !! this part of the Newton matrix needs numerical derivatives.
            real(real64) :: trial(n), plus(n), minus(n), delta
            integer :: j

            do j = 1, n
                trial = v1
                delta = epsilon(1.0d0)**(1.0d0/3)*max(1.0d0,abs(v1(j)))
                trial(j) = v1(j) + delta
                call loads(next, q1, trial, plus)
                trial(j) = v1(j) - delta
                call loads(next, q1, trial, minus)
                matrix(:n,j) = matrix(:n,j) - (0.25d0*h/delta)*(plus-minus)
            end do
        end subroutine

        logical function converged()
            !! Check momentum and the unscaled endpoint constraint together.
            converged = all(ieee_is_finite(rhs)) .and. &
                maxval(abs(rhs)) <= this%tolerance
        end function

        logical function correction(normal)
            !! Complete and solve the dense saddle system for a Newton update.
            real(real64), intent(in) :: normal(m,n)
            integer :: pivots(n+m), info

            correction = .false.
            matrix(:n,n+1:) = transpose(normal)
            matrix(n+1:,:n) = g1
            matrix(n+1:,n+1:) = 0.0d0
            if (.not.all(ieee_is_finite(matrix)) .or. &
                .not.all(ieee_is_finite(rhs))) return
            associate (s => this%solution%statistics)
                s%jacobian_evaluations = s%jacobian_evaluations + 1
                s%matrix_factorizations = s%matrix_factorizations + 1
            end associate
            call dgetrf(n+m, n+m, matrix, n+m, pivots, info)
            if (info == 0) call dgetrs('N', n+m, 1, matrix, n+m, pivots, &
                rhs, n+m, info)
            if (info /= 0) then
                code = VI_SINGULAR
                return
            end if
            correction = .true.
        end function
    end subroutine
end module
