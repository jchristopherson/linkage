! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_variational
    !! Fixed-step discrete mechanics in maximal coordinates. Endpoint
    !! impulses enforce closure and tangent velocities. They are not the
    !! instantaneous reactions reported at output times.
    use iso_fortran_env, only : real64, int64
    use ieee_arithmetic, only : ieee_is_finite
    use linkage_step_system, only : step_system, VI_DENSE, VI_BANDED, VI_AUTO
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
    public :: VI_DENSE
    public :: VI_BANDED
    public :: VI_AUTO
    public :: variational_profile

    integer, parameter :: VI_SUCCESS = 0
    integer, parameter :: VI_INVALID_INPUT = 1
    integer, parameter :: VI_INCONSISTENT_STATE = 2
    integer, parameter :: VI_SINGULAR = 3
    integer, parameter :: VI_NO_CONVERGENCE = 4
    integer, parameter :: VI_LOAD_FAILURE = 5

    type :: variational_profile
        !! Wall seconds for one solve. Linear time is part of step time.
        real(real64) :: total = 0.0d0
        real(real64) :: setup = 0.0d0
        real(real64) :: steps = 0.0d0
        real(real64) :: linear = 0.0d0
        real(real64) :: inertia = 0.0d0
            !! Mass assembly, discrete momentum and tangent preparation.
        real(real64) :: constraints = 0.0d0
            !! Constraint values, Jacobians and prescribed time derivatives.
        real(real64) :: forces = 0.0d0
            !! External loads and finite-difference velocity tangents.
        real(real64) :: residuals = 0.0d0
            !! Momentum initialization and both Newton right-hand sides.
        real(real64) :: recovery = 0.0d0
        integer :: method = 0
            !! Selected factorization, zero if setup was not reached.
        integer :: bandwidth = 0
            !! Structural half-bandwidth (full width bound for VI_DENSE).
    end type

    type :: variational_integrator
        !! Second-order constrained variational method. Use substeps to
        !! refine the fixed grid without changing the stored output times.
        integer :: substeps = 1
            !! Equal integration steps per output interval.
        integer :: linear_solver = VI_AUTO
            !! VI_DENSE, VI_BANDED or VI_AUTO. Selected once per solve.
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
    real(real64) function wall_time()
        !! Request the high-resolution clock with a 64-bit counter.
        integer(int64) :: ticks, rate
        call system_clock(ticks, rate)
        if (rate <= 0) error stop "variational profile: no system clock"
        wall_time = real(ticks,real64)/rate
    end function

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
    subroutine solve(this, model, times, initial, status, profile)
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
        type(variational_profile), intent(out), optional :: profile
            !! Optional wall-clock timings; omitted solves do not read clocks.
        type(step_system) :: system
        type(ggl_container) :: dae
        type(ode_callback_error) :: err
        real(real64), allocatable, dimension(:) :: state
        real(real64) :: interval, h, t, next, roundoff, begin, mark
        integer :: i, j, n, m, code
        logical :: consistent

        if (present(profile)) begin = wall_time()
        call this%solution%clear_all()
        this%solution%statistics = ode_results_statistics()
        code = VI_INVALID_INPUT
        validation: block
            if (.not.any(this%linear_solver == [VI_DENSE,VI_BANDED,VI_AUTO])) &
                exit validation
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
            if (present(profile)) mark = wall_time()
            call system%initialize(model, n, m, this%linear_solver)
            if (present(profile)) then
                profile%setup = wall_time()-mark
                profile%method = system%method
                profile%bandwidth = system%bandwidth
            end if
            outputs: do i = 1, size(times)
                if (i > 1) then
                    t = times(i-1)
                    do j = 1, this%substeps
                        next = times(i-1) + j*h
                        if (j == this%substeps) next = times(i)
                        if (present(profile)) mark = wall_time()
                        call advance(this, model, dae, system, n, m, t, &
                            next, h, state(:n), state(n+1:2*n), code, profile)
                        if (present(profile)) profile%steps = &
                            profile%steps + (wall_time()-mark)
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
                if (present(profile)) mark = wall_time()
                if (system%method == VI_BANDED) then
                    call recover(model, dae, system, n, m, times(i), state, &
                        code)
                else
                    call dae%initialize_multipliers(times(i), state, &
                        args=model, err=err)
                    if (err%error_flag /= 0) code = VI_LOAD_FAILURE
                end if
                if (present(profile)) profile%recovery = &
                    profile%recovery + (wall_time()-mark)
                if (code /= VI_SUCCESS) exit outputs
                call this%solution%push(times(i), state)
            end do outputs
        end if
        if (present(profile)) profile%total = wall_time()-begin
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
    subroutine recover(model, dae, system, n, m, t, state, code)
        !! Solve the continuous GGL balances without forming dense Schur
        !! complements. Both stabilization rates use DIFFEQ's unit defaults.
        class(element_set), intent(in) :: model
            !! Physical equations including prescribed drives.
        type(ggl_container), intent(in) :: dae
            !! Same callbacks as DIFFEQ's multiplier initializer.
        type(step_system), intent(inout) :: system
            !! Reuse the step ordering for both sample solves.
        integer, intent(in) :: n, m
            !! Coordinate and constraint counts.
        real(real64), intent(in) :: t
            !! Output time.
        real(real64), intent(inout) :: state(:)
            !! Only the algebraic blocks are updated.
        integer, intent(out) :: code
            !! Failed samples are never published.
        real(real64) :: a(n,n), jac(m,n), rhs(n+m,1), rate(n)
        real(real64) :: g(m), gt(m), gtt(m), residual(m), curvature(m)
        integer :: i, info

        code = VI_LOAD_FAILURE
        associate (q => state(:n), v => state(n+1:2*n))
            call dae%constraints(t, q, g, model)
            call dae%constraint_jacobian(t, q, jac, model)
            call model%time_derivatives(t, gt, gtt)
            residual = matmul(jac,v)+gt

            ! [I,G^T;G,0] [qdot-v;-mu] = [0;-(Gv+gt)-g].
            a = 0.0d0
            do i = 1, n
                a(i,i) = 1.0d0
            end do
            rhs(:n,1) = 0.0d0
            rhs(n+1:,1) = -residual-g
            call system%solve(a, jac, jac, rhs, info)
            if (info /= 0 .or. .not.all(ieee_is_finite(rhs))) return
            rate = v+rhs(:n,1)
            state(2*n+m+1:) = -rhs(n+1:,1)

            ! Continuous F includes gyroscopic terms. The second saddle
            ! solve returns acceleration and the physical multiplier lambda.
            call dae%mass_matrix(t, q, a, model)
            call dae%fcn(t, state(:2*n), rhs(:n,1), model)
            call dae%constraint_curvature(t, q, rate, v, curvature, model)
            rhs(n+1:,1) = -curvature-gtt-residual
            call system%solve(a, jac, jac, rhs, info)
            if (info /= 0 .or. .not.all(ieee_is_finite(rhs))) return
            state(2*n+1:2*n+m) = rhs(n+1:,1)
        end associate
        code = VI_SUCCESS
    end subroutine

! ------------------------------------------------------------------------------
    subroutine advance(this, model, dae, system, n, m, t, next, h, q, v, &
        code, profile)
        !! Solve the two forced discrete Legendre transforms. For planar
        !! bodies this reduces to RATTLE with trapezoidal endpoint forces.
        class(variational_integrator), intent(inout) :: this
            !! Settings and cumulative integration statistics.
        class(element_set), intent(in) :: model
            !! Equations shared with the DAE adapter.
        type(ggl_container), intent(in) :: dae
            !! Provides the model's constraint and mass callbacks.
        type(step_system), intent(inout) :: system
            !! Ordering and factor storage shared across both Newton stages.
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
        type(variational_profile), intent(inout), optional :: profile
            !! Accumulate disjoint step operation times if requested.
        real(real64) :: impulse(m), matrix(n,n), rhs(n+m,1)
        real(real64) :: mark
        integer :: iter, k

        code = VI_NO_CONVERGENCE
        if (present(profile)) mark = wall_time()
        call dae%mass_matrix(t, q, mass, model)
        if (present(profile)) call lap(profile%inertia)
        call dae%constraint_jacobian(t, q, g0, model)
        if (present(profile)) call lap(profile%constraints)
        call loads(t, q, v, force)
        if (present(profile)) call lap(profile%forces)
        p = matmul(mass,v) + 0.5d0*h*force
        if (present(profile)) call lap(profile%residuals)
        w = v
        impulse = 0.0d0
        do iter = 0, this%max_iterations
            ! Solve for the chord velocity rather than subtracting nearby
            ! poses to reconstruct momentum after a small step.
            q1 = q + h*w
            if (.not.all(ieee_is_finite(q1))) return
            if (present(profile)) mark = wall_time()
            select type (model)
            type is (spatial_mechanism)
                do k = 7, n, 7
                    if (norm2(q1(k-3:k)) < sqrt(epsilon(1.0d0))) return
                end do
                call model%discrete_momentum(q, w, h, left, matrix)
            type is (planar_mechanism)
                left = matmul(mass,w)
                matrix = mass
            end select
            if (present(profile)) call lap(profile%inertia)
            call dae%constraints(next, q1, g, model)
            call dae%constraint_jacobian(next, q1, g1, model)
            if (present(profile)) call lap(profile%constraints)
            rhs(:n,1) = p - left - matmul(impulse,g0)
            rhs(n+1:,1) = -g
            if (present(profile)) call lap(profile%residuals)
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
        if (present(profile)) mark = wall_time()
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
        if (present(profile)) call lap(profile%inertia)
        call model%time_derivatives(next, gt, gtt)
        if (present(profile)) call lap(profile%constraints)
        impulse = 0.0d0
        v1 = w
        do iter = 0, this%max_iterations
            if (.not.all(ieee_is_finite(v1))) return
            if (present(profile)) mark = wall_time()
            call loads(next, q1, v1, force)
            if (present(profile)) call lap(profile%forces)
            rhs(:n,1) = p + 0.5d0*h*force - matmul(mass,v1) - &
                matmul(impulse,g1)
            rhs(n+1:,1) = -matmul(g1,v1) - gt
            if (present(profile)) call lap(profile%residuals)
            if (converged()) exit
            if (iter == this%max_iterations) return
            if (present(profile)) mark = wall_time()
            matrix = mass
            if (present(profile)) call lap(profile%inertia)
            if (model%velocity_dependent()) call velocity_tangent()
            if (present(profile)) call lap(profile%forces)
            if (.not.correction(g1)) return
            v1 = v1 + rhs(:n,1)
            impulse = impulse + rhs(n+1:,1)
        end do
        q = q1
        v = v1
        code = VI_SUCCESS
    contains
        subroutine lap(elapsed)
            !! Adjacent operations share a single clock reading.
            real(real64), intent(inout) :: elapsed
            real(real64) :: now
            now = wall_time()
            elapsed = elapsed + (now-mark)
            mark = now
        end subroutine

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
            !! Pack and solve one Newton system using the selected ordering.
            real(real64), intent(in) :: normal(m,n)
            integer :: info
            real(real64) :: start

            correction = .false.
            if (present(profile)) start = wall_time()
            call system%solve(matrix, normal, g1, rhs, info)
            if (present(profile)) profile%linear = &
                profile%linear + (wall_time()-start)
            if (info < 0) return
            associate (s => this%solution%statistics)
                s%jacobian_evaluations = s%jacobian_evaluations + 1
                s%matrix_factorizations = s%matrix_factorizations + 1
            end associate
            if (info /= 0) then
                code = VI_SINGULAR
                return
            end if
            correction = .true.
        end function
    end subroutine
end module
