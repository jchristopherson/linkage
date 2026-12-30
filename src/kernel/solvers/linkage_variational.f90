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
    use linkage_equations, only : nonlinear_equations, SOLVE_SUCCESS, &
        SOLVE_SINGULAR
    use linkage_nonlinear_solver, only : nonlinear_solver
    use nonlin_types, only : iteration_behavior
    use linkage_nonlin_solvers, only : linkage_full_newton_solver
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
            !! External loads and velocity tangents.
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
        class(nonlinear_solver), allocatable :: solver
            !! Iteration for both endpoint solves; unallocated selects
            !! linkage_full_newton_solver. The tolerance and max_iterations
            !! above override those of this solver. A stopped or failed
            !! iteration reports VI_SINGULAR or VI_NO_CONVERGENCE.
        type(ode_results), private :: solution
        type(iteration_behavior), allocatable, private :: failure
            !! Behavior of the stage which ended the latest solve.
    contains
        procedure :: solve
        procedure :: get_ode_results
        procedure :: get_behavior
    end type

    type, abstract, extends(nonlinear_equations) :: step_equations
        !! One implicit stage of a step. Unknowns are n rates then m endpoint
        !! impulses; equations are momentum balance then constraints.
        class(element_set), pointer :: model => null()
            !! Mechanism equations.
        type(ggl_container), pointer :: dae => null()
            !! Constraint and mass callbacks.
        type(step_system), pointer :: system => null()
            !! Structured linear solver.
        type(variational_profile), pointer :: profile => null()
            !! Timings, associated only when requested.
        integer :: n = 0
            !! Coordinate count.
        real(real64) :: h = 0.0d0
            !! Step size.
        real(real64) :: time = 0.0d0
            !! End of the step.
        real(real64) :: constraint_scale = 1.0d0
            !! Factor on the constraint rows of the Jacobian.
        real(real64), allocatable, dimension(:) :: q
            !! Coordinates at which this stage starts.
        real(real64), allocatable, dimension(:) :: momentum
            !! Momentum to be matched.
        real(real64), allocatable, dimension(:,:) :: mass
            !! Mass matrix.
        real(real64), allocatable, dimension(:,:) :: matrix
            !! Momentum derivative with respect to the rates.
        real(real64), allocatable, dimension(:,:) :: normal
            !! Constraint Jacobian along which the impulses act.
        real(real64), allocatable, dimension(:,:) :: g1
            !! Constraint Jacobian at the end of the step.
        real(real64), allocatable, dimension(:) :: x
            !! Unknowns of the cached evaluation.
        real(real64), allocatable, dimension(:) :: f
            !! Cached residual.
        logical :: valid = .false.
            !! Cached validity.
        logical :: cached = .false.
            !! True once x, f and valid describe the current step.
        integer :: load_evaluations = 0
            !! External load evaluations.
        integer :: jacobians = 0
            !! Jacobians formed.
        integer :: factorizations = 0
            !! Structured factorizations performed.
    contains
        procedure :: prepare => prepare_step
        procedure :: evaluate => step_evaluate
        procedure :: differentiate => step_differentiate
        procedure :: linear_step => step_linear
        procedure(step_residual), deferred :: assemble
        procedure(step_update), deferred :: tangent
    end type

    type, extends(step_equations) :: position_equations
        !! Solve for the chord velocity and the starting impulse.
        real(real64), allocatable, dimension(:) :: q1
            !! Trial coordinates at the end of the step.
        real(real64), allocatable, dimension(:) :: left
            !! Outgoing discrete momentum.
    contains
        procedure :: assemble => position_assemble
        procedure :: tangent => position_tangent
    end type

    type, extends(step_equations) :: velocity_equations
        !! Solve for the endpoint velocity and its impulse.
        real(real64), allocatable, dimension(:) :: gt
            !! Constraint time derivative.
        real(real64), allocatable, dimension(:) :: gtt
            !! Second time derivative, required by the model interface.
    contains
        procedure :: assemble => velocity_assemble
        procedure :: tangent => velocity_tangent
    end type

    abstract interface
        subroutine step_residual(this, x, f, valid)
            !! Evaluate a stage and retain what its tangent needs.
            import step_equations
            import real64
            class(step_equations), intent(inout) :: this
                !! Stage equations.
            real(real64), intent(in), dimension(:) :: x
                !! Stage unknowns.
            real(real64), intent(out), dimension(:) :: f
                !! Residual.
            logical, intent(out) :: valid
                !! False where the step is undefined.
        end subroutine

        subroutine step_update(this, x)
            !! Bring the momentum derivative up to date at x.
            import step_equations
            import real64
            class(step_equations), intent(inout) :: this
                !! Stage equations, evaluated at x.
            real(real64), intent(in), dimension(:) :: x
                !! Stage unknowns.
        end subroutine
    end interface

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
    function get_behavior(this) result(behavior)
        !! Behavior of the stage solve which failed in the latest solve.
        !! Counts and flags are zero and false if no stage solve failed.
        class(variational_integrator), intent(in) :: this
            !! Solver owning the record.
        type(iteration_behavior) :: behavior
            !! See nonlinear_solver%get_behavior. History is present if
            !! solver%record_history was set.

        if (allocated(this%failure)) then
            behavior = this%failure
        else
            behavior = iteration_behavior(1)
        end if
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
        class(nonlinear_solver), allocatable :: solver
        real(real64), allocatable, dimension(:) :: state
        type(position_equations) :: position
        type(velocity_equations) :: velocity
        real(real64) :: interval, h, t, next, roundoff, begin, mark
        integer :: i, j, n, m, code
        logical :: consistent

        if (present(profile)) begin = wall_time()
        call this%solution%clear_all()
        if (allocated(this%failure)) deallocate(this%failure)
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
            if (allocated(this%solver)) then
                allocate(solver, source=this%solver)
            else
                allocate(linkage_full_newton_solver :: solver)
            end if
            solver%tolerance = this%tolerance
            solver%max_iterations = this%max_iterations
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
                        call advance(this, solver, model, dae, system, &
                            position, velocity, n, m, t, next, h, state(:n), &
                            state(n+1:2*n), code, profile)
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
    subroutine advance(this, solver, model, dae, system, position, velocity, &
        n, m, t, next, h, q, v, code, profile)
        !! Solve the two forced discrete Legendre transforms. For planar
        !! bodies this reduces to RATTLE with trapezoidal endpoint forces.
        class(variational_integrator), intent(inout) :: this
            !! Cumulative integration statistics.
        class(nonlinear_solver), intent(inout) :: solver
            !! Iteration used for both stages.
        class(element_set), intent(in), target :: model
            !! Equations shared with the DAE adapter.
        type(ggl_container), intent(in), target :: dae
            !! Provides the model's constraint and mass callbacks.
        type(step_system), intent(inout), target :: system
            !! Ordering and factor storage shared across both Newton stages.
        type(position_equations), intent(inout), target :: position
            !! First stage, its storage reused between steps.
        type(velocity_equations), intent(inout), target :: velocity
            !! Second stage, its storage reused between steps.
        integer, intent(in) :: n
            !! Coordinate count.
        integer, intent(in) :: m
            !! Constraint count.
        real(real64), intent(in) :: t
            !! Start of the step.
        real(real64), intent(in) :: next
            !! End of the step.
        real(real64), intent(in) :: h
            !! Fixed step size.
        real(real64), intent(inout), dimension(:) :: q
            !! Coordinates, changed only after both stages converge.
        real(real64), intent(inout), dimension(:) :: v
            !! Physical rates, changed with q.
        integer, intent(out) :: code
            !! VI_SUCCESS, VI_SINGULAR or VI_NO_CONVERGENCE.
        type(variational_profile), intent(inout), optional, target :: profile
            !! Accumulate disjoint step operation times if requested.
        real(real64) :: force(n), x(n+m), mark
        integer :: k

        code = VI_NO_CONVERGENCE
        call position%prepare(model, dae, system, n, m, h, profile)
        position%q = q
        position%time = next
        if (present(profile)) mark = wall_time()
        call dae%mass_matrix(t, q, position%mass, model)
        if (present(profile)) call lap(profile%inertia, mark)
        call dae%constraint_jacobian(t, q, position%normal, model)
        if (present(profile)) call lap(profile%constraints, mark)
        call external_loads(model, t, q, v, force)
        call count_evaluations(1)
        if (present(profile)) call lap(profile%forces, mark)
        position%momentum = matmul(position%mass,v) + 0.5d0*h*force
        if (present(profile)) call lap(profile%residuals, mark)

        ! Solve for the chord velocity rather than subtracting nearby poses
        ! to reconstruct momentum after a small step.
        x(:n) = v
        x(n+1:) = 0.0d0
        if (.not.solved(position)) return

        ! D2 supplies the incoming momentum. The final impulse is normal
        ! to the NEW configuration and enforces G v + g_t = 0.
        call velocity%prepare(model, dae, system, n, m, h, profile)
        velocity%q = position%q1
        velocity%time = next
        ! The position stage recomputes its arrays every step, so exchange
        ! storage with it rather than copying dense matrices.
        call swap(velocity%g1, position%g1)
        velocity%normal = velocity%g1
        if (present(profile)) mark = wall_time()
        select type (model)
        type is (spatial_mechanism)
            do k = 7, n, 7
                ! Stay on the local branch of the rotational Legendre map.
                if (dot_product(q(k-3:k),position%q1(k-3:k)) <= sqrt(0.5d0)) &
                    return
            end do
            call model%discrete_momentum(q, x(:n), 0.0d0, velocity%momentum)
            call dae%mass_matrix(next, velocity%q, velocity%mass, model)
        type is (planar_mechanism)
            velocity%momentum = position%left
            call swap(velocity%mass, position%mass)
        end select
        if (present(profile)) call lap(profile%inertia, mark)
        call model%time_derivatives(next, velocity%gt, velocity%gtt)
        if (present(profile)) call lap(profile%constraints, mark)
        x(n+1:) = 0.0d0
        if (.not.solved(velocity)) return
        q = velocity%q
        v = x(:n)
        code = VI_SUCCESS
    contains
        subroutine count_evaluations(evaluations)
            !! Add load evaluations to the solver statistics.
            integer, intent(in) :: evaluations
                !! Number of new evaluations.

            associate (s => this%solution%statistics)
                s%function_evaluations = s%function_evaluations + evaluations
            end associate
        end subroutine

        logical function solved(equations)
            !! Solve one stage in x and collect its statistics.
            class(step_equations), intent(inout), target :: equations
                !! Prepared stage equations.
            real(real64) :: f(n+m)
            logical :: valid
            integer :: status

            solved = .false.
            ! An undefined starting point is a step failure, not singularity.
            call equations%residual(x, f, valid)
            if (valid) then
                call solver%solve_equations(equations, x, status)
                solved = status == SOLVE_SUCCESS
                if (status == SOLVE_SINGULAR) code = VI_SINGULAR
                if (.not.solved) this%failure = solver%get_behavior()
            end if
            call count_evaluations(equations%load_evaluations)
            associate (s => this%solution%statistics)
                s%jacobian_evaluations = s%jacobian_evaluations + &
                    equations%jacobians
                s%matrix_factorizations = s%matrix_factorizations + &
                    equations%factorizations
            end associate
        end function
    end subroutine

! ------------------------------------------------------------------------------
    subroutine lap(elapsed, mark)
        !! Adjacent operations share a single clock reading.
        real(real64), intent(inout) :: elapsed
            !! Accumulated wall seconds.
        real(real64), intent(inout) :: mark
            !! Start of the operation, replaced by the current time.
        real(real64) :: now

        now = wall_time()
        elapsed = elapsed + (now-mark)
        mark = now
    end subroutine

! ------------------------------------------------------------------------------
    subroutine swap(a, b)
        !! Exchange the storage of two matrices without copying elements.
        real(real64), allocatable, intent(inout), dimension(:,:) :: a
            !! First matrix.
        real(real64), allocatable, intent(inout), dimension(:,:) :: b
            !! Second matrix.
        real(real64), allocatable, dimension(:,:) :: held

        call move_alloc(a, held)
        call move_alloc(b, a)
        call move_alloc(held, b)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine external_loads(model, t, q, v, force)
        !! Evaluate only external loads, not continuous gyroscopic terms.
        class(element_set), intent(in) :: model
            !! planar_mechanism or spatial_mechanism.
        real(real64), intent(in) :: t
            !! Motor command time.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates.
        real(real64), intent(in), dimension(:) :: v
            !! Physical rates.
        real(real64), intent(out), dimension(:) :: force
            !! Generalized force.

        select type (model)
        type is (planar_mechanism)
            call model%applied_force(force, q, v, t)
        type is (spatial_mechanism)
            call model%external_force(q, v, force, t)
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare_step(this, model, dae, system, n, m, h, profile)
        !! Associate the shared data and reset one stage for a new step. Its
        !! storage is sized on first use.
        class(step_equations), intent(inout) :: this
            !! Stage to set up.
        class(element_set), intent(in), target :: model
            !! Mechanism equations.
        type(ggl_container), intent(in), target :: dae
            !! Constraint and mass callbacks.
        type(step_system), intent(inout), target :: system
            !! Structured linear solver.
        integer, intent(in) :: n
            !! Coordinate count.
        integer, intent(in) :: m
            !! Constraint count.
        real(real64), intent(in) :: h
            !! Step size.
        type(variational_profile), intent(inout), optional, target :: profile
            !! Timings to accumulate.

        this%model => model
        this%dae => dae
        this%system => system
        if (present(profile)) this%profile => profile
        this%n = n
        this%h = h
        this%equation_count = n+m
        this%unknown_count = n+m
        this%cached = .false.
        this%load_evaluations = 0
        this%jacobians = 0
        this%factorizations = 0
        if (allocated(this%q)) return
        allocate( &
            this%q(n), &
            this%momentum(n), &
            this%mass(n,n), &
            this%matrix(n,n), &
            this%normal(m,n), &
            this%g1(m,n) &
        )
        select type (this)
        type is (position_equations)
            allocate(this%q1(n), this%left(n))
            ! dg/dw = h G1. Scale only the linear system, not the
            ! convergence check: g/h amplifies roundoff at small steps.
            this%constraint_scale = h
        type is (velocity_equations)
            allocate(this%gt(m), this%gtt(m))
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine step_evaluate(this, x, f, valid)
        !! Evaluate the stage residual, reusing the previous evaluation when x
        !! is unchanged so verification costs nothing.
        class(step_equations), intent(inout) :: this
            !! Stage equations.
        real(real64), intent(in), dimension(:) :: x
            !! Stage unknowns, rates then impulses.
        real(real64), intent(out), dimension(:) :: f
            !! Momentum and constraint errors.
        logical, intent(out) :: valid
            !! False where the step is undefined.

        if (this%cached) then
            if (all(x == this%x)) then
                f = this%f
                valid = this%valid
                return
            end if
        end if
        call this%assemble(x, f, valid)
        this%x = x
        this%f = f
        this%valid = valid
        this%cached = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine step_differentiate(this, x, jac)
        !! Form the dense saddle-point Jacobian for general solvers.
        class(step_equations), intent(inout) :: this
            !! Stage equations.
        real(real64), intent(in), dimension(:) :: x
            !! Stage unknowns.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Order n+m matrix.
        real(real64) :: f(size(x))
        logical :: valid
        integer :: n

        n = this%n
        call this%evaluate(x, f, valid)
        call this%tangent(x)
        jac = 0.0d0
        jac(:n,:n) = this%matrix
        jac(:n,n+1:) = transpose(this%normal)
        jac(n+1:,:n) = this%constraint_scale*this%g1
        this%jacobians = this%jacobians + 1
    end subroutine

! ------------------------------------------------------------------------------
    subroutine step_linear(this, x, f, step, info)
        !! Solve the Newton system with the ordering selected for this run.
        class(step_equations), intent(inout) :: this
            !! Stage equations.
        real(real64), intent(in), dimension(:) :: x
            !! Stage unknowns.
        real(real64), intent(in), dimension(:) :: f
            !! Residual at x.
        real(real64), intent(out), dimension(:) :: step
            !! Correction to add to x.
        integer, intent(out) :: info
            !! LAPACK status; -1 for nonfinite data.
        real(real64) :: current(size(f)), rhs(size(f),1), start
        logical :: valid
        integer :: n

        n = this%n
        call this%evaluate(x, current, valid)
        call this%tangent(x)
        rhs(:n,1) = -f(:n)
        rhs(n+1:,1) = -f(n+1:)/this%constraint_scale
        if (associated(this%profile)) start = wall_time()
        call this%system%solve(this%matrix, this%normal, this%g1, rhs, info)
        if (associated(this%profile)) this%profile%linear = &
            this%profile%linear + (wall_time()-start)
        step = rhs(:,1)
        if (info < 0) return
        this%jacobians = this%jacobians + 1
        this%factorizations = this%factorizations + 1
    end subroutine

! ------------------------------------------------------------------------------
    subroutine position_assemble(this, x, f, valid)
        !! Outgoing momentum balance and closure at the new pose.
        class(position_equations), intent(inout) :: this
            !! Position stage.
        real(real64), intent(in), dimension(:) :: x
            !! Chord velocity then impulses.
        real(real64), intent(out), dimension(:) :: f
            !! Momentum errors then constraint values.
        logical, intent(out) :: valid
            !! False for a nonfinite or degenerate trial pose.
        real(real64) :: g(size(this%normal,1)), mark
        integer :: k, n

        n = this%n
        f = 0.0d0
        valid = .false.
        this%q1 = this%q + this%h*x(:n)
        if (.not.all(ieee_is_finite(this%q1))) return
        if (associated(this%profile)) mark = wall_time()
        select type (model => this%model)
        type is (spatial_mechanism)
            do k = 7, n, 7
                if (norm2(this%q1(k-3:k)) < sqrt(epsilon(1.0d0))) return
            end do
            call model%discrete_momentum( &
                this%q, &
                x(:n), &
                this%h, &
                this%left, &
                this%matrix &
            )
        type is (planar_mechanism)
            this%left = matmul(this%mass, x(:n))
            this%matrix = this%mass
        end select
        if (associated(this%profile)) call lap(this%profile%inertia, mark)
        call this%dae%constraints(this%time, this%q1, g, this%model)
        call this%dae%constraint_jacobian( &
            this%time, &
            this%q1, &
            this%g1, &
            this%model &
        )
        if (associated(this%profile)) call lap(this%profile%constraints, mark)
        f(:n) = this%left + matmul(x(n+1:), this%normal) - this%momentum
        f(n+1:) = g
        if (associated(this%profile)) call lap(this%profile%residuals, mark)
        valid = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine position_tangent(this, x)
        !! The momentum tangent is already formed with the residual.
        class(position_equations), intent(inout) :: this
            !! Position stage.
        real(real64), intent(in), dimension(:) :: x
            !! Stage unknowns.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine velocity_assemble(this, x, f, valid)
        !! Endpoint momentum balance and tangent velocity constraints.
        class(velocity_equations), intent(inout) :: this
            !! Velocity stage.
        real(real64), intent(in), dimension(:) :: x
            !! Endpoint rates then impulses.
        real(real64), intent(out), dimension(:) :: f
            !! Momentum errors then constraint rate errors.
        logical, intent(out) :: valid
            !! Always true for finite rates.
        real(real64) :: force(this%n), mark
        integer :: n

        n = this%n
        if (associated(this%profile)) mark = wall_time()
        call external_loads(this%model, this%time, this%q, x(:n), force)
        this%load_evaluations = this%load_evaluations + 1
        if (associated(this%profile)) call lap(this%profile%forces, mark)
        f(:n) = matmul(this%mass, x(:n)) + matmul(x(n+1:), this%g1) - &
            this%momentum - 0.5d0*this%h*force
        f(n+1:) = matmul(this%g1, x(:n)) + this%gt
        if (associated(this%profile)) call lap(this%profile%residuals, mark)
        valid = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine velocity_tangent(this, x)
        !! Mass matrix less the trapezoidal share of the load derivative.
        class(velocity_equations), intent(inout) :: this
            !! Velocity stage.
        real(real64), intent(in), dimension(:) :: x
            !! Endpoint rates then impulses.
        real(real64) :: slope(this%n,this%n), mark

        if (associated(this%profile)) mark = wall_time()
        this%matrix = this%mass
        if (associated(this%profile)) call lap(this%profile%inertia, mark)
        if (.not.this%model%velocity_dependent()) return
        call this%model%velocity_jacobian( &
            this%q, &
            x(:this%n), &
            this%time, &
            slope &
        )
        this%matrix = this%matrix - 0.5d0*this%h*slope
        if (associated(this%profile)) call lap(this%profile%forces, mark)
    end subroutine
! ------------------------------------------------------------------------------
end module
