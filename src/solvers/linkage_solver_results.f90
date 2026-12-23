! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_solver_results
    !! Mechanical histories over the stored output points of a planar GGL
    !! solve. A sample index is not an internal integrator step number.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use diffeq_containers, only : ode_results, ode_results_statistics
    use linkage_planar, only : planar_mechanism, planar_revolute_joint
    use linkage_reactions, only : joint_reaction, recover_joint_reaction
    implicit none
    private
    public :: linkage_results

    type :: linkage_results
        !! Owned model and numerical solution. Derived quantities are evaluated
        !! on demand, not stored as a second copy of the entire trajectory.
        private
        type(planar_mechanism) :: model
        type(ode_results) :: solution
    contains
        procedure :: initialize
        procedure :: count => result_count
        procedure :: time
        procedure :: statistics
        procedure :: get_ode_results
        procedure :: joint_reaction => reaction_at
        procedure :: joint_force_history
        procedure :: joint_moment_history
        procedure :: joint_angle
        procedure :: body_position
        procedure :: body_velocity
        procedure :: body_acceleration
        procedure :: kinetic_energy
        procedure :: potential_energy
        procedure :: constraint_error
    end type

contains
! ------------------------------------------------------------------------------
    subroutine initialize(this, model, solution)
        !! Capture a successful planar solve. Empty, nonfinite or incorrectly
        !! sized results cause error stop. The caller must supply the same
        !! model used for integration; dimensions alone cannot establish this.
        class(linkage_results), intent(inout) :: this
            !! Snapshot to replace.
        type(planar_mechanism), intent(in) :: model
            !! Initialized model with independent constraints.
        type(ode_results), intent(in) :: solution
            !! GGL samples ordered [q, v, lambda, mu], excluding time.
        integer :: i, n, m

        n = model%coordinate_count()
        m = model%constraint_count()
        if (m == 0 .or. m > n) error stop "results: invalid planar model"
        if (solution%count() == 0) error stop "results: empty solution"
        if (solution%state_variable_count() /= 2*(n+m)) &
            error stop "results: incorrect GGL state size"
        do i = 1, solution%count()
            if (.not.ieee_is_finite(solution%solution_point(i)) .or. &
                .not.all(ieee_is_finite(solution%selected_state(i)))) &
                error stop "results: nonfinite sample"
        end do
        this%model = model
        this%solution = solution
    end subroutine

! ------------------------------------------------------------------------------
    integer function result_count(this) result(n)
        !! Number of stored samples, zero before initialization.
        class(linkage_results), intent(in) :: this
            !! Snapshot to inspect.
        n = this%solution%count()
    end function

! ------------------------------------------------------------------------------
    function time(this) result(t)
        !! Return output times. Uninitialized results cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        real(real64), allocatable, dimension(:) :: t
            !! One time per sample in solver order.
        if (this%count() == 0) error stop "results: not initialized"
        t = this%solution%solution_points()
    end function

! ------------------------------------------------------------------------------
    function statistics(this) result(info)
        !! Return solver counters. Uninitialized results cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        type(ode_results_statistics) :: info
            !! Original diffeq statistics, excluding postprocessing.
        if (this%count() == 0) error stop "results: not initialized"
        info = this%solution%statistics
    end function

! ------------------------------------------------------------------------------
    function get_ode_results(this) result(raw)
        !! Return a copy of the solve. Uninitialized results cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        type(ode_results) :: raw
            !! All numerical states, time points and solver statistics.
        if (this%count() == 0) error stop "results: not initialized"
        raw = this%solution
    end function

! ------------------------------------------------------------------------------
    function reaction_at(this, id, sample, on_a, local, about_com) result(load)
        !! Recover one joint load. Invalid indices and a ground mass-center
        !! request cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based joint index.
        integer, intent(in) :: sample
            !! One-based output index.
        logical, intent(in), optional :: on_a
            !! True for side A; default B.
        logical, intent(in), optional :: local
            !! True for the chosen attachment's axes; default world.
        logical, intent(in), optional :: about_com
            !! True for the selected mass center; default pin center.
        type(joint_reaction) :: load
            !! Force and moment in model units.
        real(real64), allocatable, dimension(:) :: state
        integer :: n, m

        if (sample < 1 .or. sample > this%count()) &
            error stop "results: invalid sample index"
        n = this%model%coordinate_count()
        m = this%model%constraint_count()
        state = this%solution%selected_state(sample)
        load = recover_joint_reaction( &
            this%model, &
            id, &
            state(:n), &
            state(2*n+1:2*n+m), &
            on_a, &
            local, &
            about_com &
        )
    end function

! ------------------------------------------------------------------------------
    function joint_force_history(this, id, on_a, local) result(f)
        !! Return a pin force history. Invalid joint indices cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based joint index.
        logical, intent(in), optional :: on_a
            !! True for side A; default B.
        logical, intent(in), optional :: local
            !! True for the chosen attachment's axes; default world.
        real(real64), allocatable, dimension(:,:) :: f
            !! Sample-by-three Cartesian forces.
        type(joint_reaction) :: load
        integer :: i

        if (this%count() == 0) error stop "results: not initialized"
        allocate(f(this%count(),3))
        do i = 1, this%count()
            load = this%joint_reaction(id, i, on_a, local)
            f(i,:) = load%force
        end do
    end function

! ------------------------------------------------------------------------------
    function joint_moment_history(this, id, on_a, local, about_com) result(tau)
        !! Invalid indices or a ground mass-center request cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based joint index.
        logical, intent(in), optional :: on_a
            !! True for side A; default B.
        logical, intent(in), optional :: local
            !! True for the chosen attachment's axes; default world.
        logical, intent(in), optional :: about_com
            !! True for the selected mass center; default pin center.
        real(real64), allocatable, dimension(:,:) :: tau
            !! Sample-by-three moments in force times length.
        type(joint_reaction) :: load
        integer :: i

        if (this%count() == 0) error stop "results: not initialized"
        allocate(tau(this%count(),3))
        do i = 1, this%count()
            load = this%joint_reaction(id, i, on_a, local, about_com)
            tau(i,:) = load%moment
        end do
    end function

! ------------------------------------------------------------------------------
    function joint_angle(this, id) result(angle)
        !! Relative rotation about A's local z axis. Invalid indices cause
        !! error stop. Retain full turns in the stored body coordinates.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based joint index.
        real(real64), allocatable, dimension(:) :: angle
            !! Radians per sample including the principal attachment offset.
        type(planar_revolute_joint) :: edge
        real(real64) :: a(3,3), offset(3,3)

        edge = this%model%get_joint(id)
        a = edge%orientation_a%to_matrix()
        offset = matmul(transpose(a), edge%orientation_b%to_matrix())
        allocate(angle(this%count()))
        angle = 0.0d0
        if (edge%body_b /= 0) angle = this%solution%state(3*edge%body_b)
        if (edge%body_a /= 0) angle = angle - this%solution%state(3*edge%body_a)
        angle = sign(1.0d0, a(3,3))*angle + atan2(offset(2,1), offset(1,1))
    end function

! ------------------------------------------------------------------------------
    subroutine check_body(this, id)
        !! Reject ground and invalid moving-body indices with error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based moving-body index.
        if (id < 1 .or. id > this%model%coordinate_count()/3) &
            error stop "results: invalid moving body"
    end subroutine

! ------------------------------------------------------------------------------
    function body_position(this, id) result(q)
        !! Return body coordinates. Invalid body indices cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based moving-body index.
        real(real64), allocatable, dimension(:,:) :: q
            !! Sample rows of [x_cm, y_cm, theta] in world lengths and radians.
        integer :: j

        call check_body(this, id)
        allocate(q(this%count(),3))
        do j = 1, 3
            q(:,j) = this%solution%state(3*(id-1)+j)
        end do
    end function

! ------------------------------------------------------------------------------
    function body_velocity(this, id) result(v)
        !! Return physical velocities, not corrected GGL coordinate rates.
        !! Invalid body indices cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based moving-body index.
        real(real64), allocatable, dimension(:,:) :: v
            !! Sample rows of [vx_cm, vy_cm, omega_z] in world axes.
        integer :: j, k

        call check_body(this, id)
        k = this%model%coordinate_count() + 3*(id-1)
        allocate(v(this%count(),3))
        do j = 1, 3
            v(:,j) = this%solution%state(k+j)
        end do
    end function

! ------------------------------------------------------------------------------
    function body_acceleration(this, id) result(acc)
        !! Solve the planar momentum balance using the stored force
        !! multipliers. Invalid body indices cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot using the model's gravity load.
        integer, intent(in) :: id
            !! One-based moving-body index.
        real(real64), allocatable, dimension(:,:) :: acc
            !! Sample rows of [ax_cm, ay_cm, alpha_z] in world axes.
        real(real64), allocatable, dimension(:) :: mass, force, state
        real(real64), allocatable, dimension(:,:) :: jac
        integer :: i, k, n, m

        call check_body(this, id)
        n = this%model%coordinate_count()
        m = this%model%constraint_count()
        k = 3*id
        allocate(acc(this%count(),3), jac(m,n), force(n))
        mass = this%model%mass_diagonal()
        call this%model%applied_force(force)
        do i = 1, this%count()
            state = this%solution%selected_state(i)
            call this%model%jacobian(state(:n), jac)
            acc(i,:) = (force(k-2:k) - matmul(state(2*n+1:2*n+m), &
                jac(:,k-2:k))) / mass(k-2:k)
        end do
    end function

! ------------------------------------------------------------------------------
    function kinetic_energy(this) result(energy)
        !! Total translational and rotational energy. Uninitialized results
        !! cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        real(real64), allocatable, dimension(:) :: energy
            !! Kinetic energy per sample in model energy units.
        real(real64), allocatable, dimension(:) :: mass
        integer :: j, n

        mass = this%model%mass_diagonal()
        n = size(mass)
        allocate(energy(this%count()))
        energy = 0.0d0
        do j = 1, n
            energy = energy + 0.5d0*mass(j)*this%solution%state(n+j)**2
        end do
    end function

! ------------------------------------------------------------------------------
    function potential_energy(this) result(energy)
        !! Gravitational potential relative to the world origin.
        !! Uninitialized results cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        real(real64), allocatable, dimension(:) :: energy
            !! Potential energy per sample in model energy units.
        real(real64), allocatable, dimension(:) :: force
        integer :: j

        allocate(force(this%model%coordinate_count()), energy(this%count()))
        call this%model%applied_force(force)
        energy = 0.0d0
        do j = 1, size(force)
            energy = energy - force(j)*this%solution%state(j)
        end do
    end function

! ------------------------------------------------------------------------------
    function constraint_error(this) result(errors)
        !! Maximum absolute position and velocity constraint violations.
        !! Uninitialized results cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        real(real64), allocatable, dimension(:,:) :: errors
            !! Per-sample columns: max |g| (length), max |Gv| (length/time).
        real(real64), allocatable, dimension(:) :: state, g
        real(real64), allocatable, dimension(:,:) :: jac
        integer :: i, n, m

        if (this%count() == 0) error stop "results: not initialized"
        n = this%model%coordinate_count()
        m = this%model%constraint_count()
        allocate(errors(this%count(),2), g(m), jac(m,n))
        do i = 1, this%count()
            state = this%solution%selected_state(i)
            call this%model%constraints(state(:n), g)
            call this%model%jacobian(state(:n), jac)
            errors(i,1) = maxval(abs(g))
            errors(i,2) = maxval(abs(matmul(jac, state(n+1:2*n))))
        end do
    end function
! ------------------------------------------------------------------------------
end module
