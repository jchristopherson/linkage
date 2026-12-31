! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_solver_results
    !! Mechanical histories over the stored output points of a GGL
    !! solve. A sample index is not an internal integrator step number.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use diffeq_containers, only : ode_results, ode_results_statistics
    use linkage_planar, only : planar_mechanism, planar_revolute_joint
    use linkage_joints, only : revolute_joint, prismatic_joint
    use linkage_spatial, only : spatial_mechanism, angular_velocity
    use linkage_quaternions, only : quaternion
    use linkage_reactions, only : joint_reaction, recover_joint_reaction
    implicit none
    private
    public :: linkage_results

    type :: linkage_results
        !! Owned model and numerical solution. Derived quantities are evaluated
        !! on demand, not stored as a second copy of the entire trajectory.
        private
        type(planar_mechanism) :: model
        type(spatial_mechanism), allocatable :: spatial
        integer :: n = 0, m = 0
        type(ode_results) :: solution
    contains
        procedure, private :: initialize_planar
        procedure, private :: initialize_spatial
        generic :: initialize => initialize_planar, initialize_spatial
        procedure :: count => result_count
        procedure :: time
        procedure :: statistics
        procedure :: get_ode_results
        procedure :: joint_reaction => reaction_at
        procedure :: joint_force_history
        procedure :: joint_moment_history
        procedure :: element_effort
        procedure :: joint_angle
        procedure :: joint_slide
        procedure :: body_position
        procedure :: body_velocity
        procedure :: body_acceleration
        procedure :: kinetic_energy
        procedure :: potential_energy
        procedure :: constraint_error
    end type

contains
! ------------------------------------------------------------------------------
    subroutine initialize_planar(this, model, solution)
        !! Capture a successful planar solve. Empty, nonfinite or incorrectly
        !! sized results cause error stop. The caller must supply the same
        !! model used for integration; dimensions alone cannot establish this.
        class(linkage_results), intent(inout) :: this
            !! Snapshot to replace.
        type(planar_mechanism), intent(in) :: model
            !! Initialized model with independent constraints.
        type(ode_results), intent(in) :: solution
            !! GGL samples ordered [q, v, lambda, mu], excluding time.
        this%n = model%coordinate_count()
        this%m = model%constraint_count()
        call capture(this, solution)
        if (allocated(this%spatial)) deallocate(this%spatial)
        this%model = model
    end subroutine

! ------------------------------------------------------------------------------
    subroutine initialize_spatial(this, model, solution)
        !! Capture a spatial GGL solve. Invalid data cause error stop.
        class(linkage_results), intent(inout) :: this
            !! Snapshot to replace.
        type(spatial_mechanism), intent(in) :: model
            !! Same spatial equations used for integration.
        type(ode_results), intent(in) :: solution
            !! State samples including all norm and joint multipliers.

        this%n = model%coordinate_count()
        this%m = model%constraint_count()
        call capture(this, solution)
        this%model = planar_mechanism()
        this%spatial = model
    end subroutine

! ------------------------------------------------------------------------------
    subroutine capture(this, solution)
        !! Validate GGL dimensions and sample finiteness before copying.
        class(linkage_results), intent(inout) :: this
            !! Snapshot with model dimensions already set.
        type(ode_results), intent(in) :: solution
            !! Nonempty GGL solution.
        integer :: i

        if (this%m == 0 .or. this%m > this%n) error stop "results: model size"
        if (solution%count() == 0) error stop "results: empty solution"
        if (solution%state_variable_count() /= 2*(this%n+this%m)) &
            error stop "results: incorrect GGL state size"
        do i = 1, solution%count()
            if (.not.ieee_is_finite(solution%solution_point(i)) .or. &
                .not.all(ieee_is_finite(solution%selected_state(i)))) &
                error stop "results: nonfinite sample"
        end do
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
    function joint_slide(this, id) result(displacement)
        !! Signed translation of B along A's prismatic axis at each sample.
        class(linkage_results), intent(in) :: this
        integer, intent(in) :: id
        real(real64), allocatable :: displacement(:)
        real(real64), allocatable :: state(:)
        real(real64) :: gradient(this%n)
        type(planar_revolute_joint) :: edge
        integer :: i

        if (this%count() == 0) error stop "results: not initialized"
        allocate(displacement(this%count()))
        if (allocated(this%spatial)) then
            do i = 1, this%count()
                state = this%solution%selected_state(i)
                displacement(i) = this%spatial%joint_slide(id,state(:this%n))
            end do
        else
            edge = this%model%get_joint(id)
            if (edge%kind /= prismatic_joint) &
                error stop "results: expected prismatic joint"
            do i = 1, this%count()
                state = this%solution%selected_state(i)
                call this%model%joint_coordinate(id,state(:this%n), &
                    displacement(i),gradient)
            end do
        end if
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
        n = this%n
        m = this%m
        state = this%solution%selected_state(sample)
        if (allocated(this%spatial)) then
            load = recover_joint_reaction( &
                this%spatial, &
                id, &
                state(:n), &
                state(2*n+1:2*n+m), &
                on_a, &
                local, &
                about_com &
            )
            return
        end if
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
    function element_effort(this, id) result(load)
        !! Return signed effort in element order, not bearing reactions.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based ID: force elements first, then prescribed motions.
        real(real64), allocatable, dimension(:) :: load, s
            !! Force or torque history and sample workspace.
        integer :: i, n, m
        real(real64) :: t

        if (this%count() == 0) error stop "results: not initialized"
        n = this%n
        m = this%m
        allocate(load(this%count()))
        do i = 1, this%count()
            t = this%solution%solution_point(i)
            s = this%solution%selected_state(i)
            if (allocated(this%spatial)) then
                load(i) = this%spatial%element_effort(id, t, s(:n), &
                    s(n+1:2*n), s(2*n+1:2*n+m))
            else
                load(i) = this%model%element_effort(id, t, s(:n), &
                    s(n+1:2*n), s(2*n+1:2*n+m))
            end if
        end do
    end function

! ------------------------------------------------------------------------------
    function joint_angle(this, id) result(angle)
        !! Relative rotation about A's local z axis. Invalid indices cause
        !! error stop. Spatial revolute angles are principal values; only
        !! planar angles retain full turns. Other spatial joint kinds stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        integer, intent(in) :: id
            !! One-based joint index.
        real(real64), allocatable, dimension(:) :: angle
            !! Radians per sample including the principal attachment offset.
        type(planar_revolute_joint) :: edge
        real(real64) :: a(3,3), offset(3,3)
        real(real64), allocatable, dimension(:) :: state
        integer :: i

        allocate(angle(this%count()))
        if (allocated(this%spatial)) then
            do i = 1, this%count()
                state = this%solution%selected_state(i)
                angle(i) = this%spatial%joint_angle(id, state(:this%n))
            end do
            return
        end if
        edge = this%model%get_joint(id)
        if (edge%kind /= revolute_joint) error stop "results: expected revolute joint"
        a = edge%orientation_a%to_matrix()
        offset = matmul(transpose(a), edge%orientation_b%to_matrix())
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
        if (id < 1 .or. id > this%n/merge(7,3,allocated(this%spatial))) &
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
            !! Planar [x_cm,y_cm,theta] or spatial [x_cm,y_cm,z_cm,w,x,y,z].
        integer :: j, width

        call check_body(this, id)
        width = merge(7,3,allocated(this%spatial))
        allocate(q(this%count(),width))
        do j = 1, width
            q(:,j) = this%solution%state(width*(id-1)+j)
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
            !! World linear then angular velocities (3 planar or 6 spatial).
        integer :: j, k
        real(real64), allocatable, dimension(:) :: state

        call check_body(this, id)
        if (allocated(this%spatial)) then
            allocate(v(this%count(),6))
            k = 7*id
            do j = 1, this%count()
                state = this%solution%selected_state(j)
                v(j,1:3) = state(this%n+k-6:this%n+k-4)
                v(j,4:6) = angular_velocity(quaternion(state(k-3:k)), &
                    state(this%n+k-3:this%n+k))
            end do
            return
        end if
        k = this%model%coordinate_count() + 3*(id-1)
        allocate(v(this%count(),3))
        do j = 1, 3
            v(:,j) = this%solution%state(k+j)
        end do
    end function

! ------------------------------------------------------------------------------
    function body_acceleration(this, id) result(acc)
        !! Solve the momentum balance using the stored force
        !! multipliers. Invalid body indices cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot including applied and prescribed loads.
        integer, intent(in) :: id
            !! One-based moving-body index.
        real(real64), allocatable, dimension(:,:) :: acc
            !! World linear then angular accelerations (3 planar or 6 spatial).
        real(real64), allocatable, dimension(:) :: mass, force, state
        real(real64), allocatable, dimension(:,:) :: jac
        integer :: i, k, n, m

        call check_body(this, id)
        if (allocated(this%spatial)) then
            n = this%n
            m = this%m
            allocate(acc(this%count(),6))
            do i = 1, this%count()
                state = this%solution%selected_state(i)
                acc(i,:) = this%spatial%acceleration( &
                    id, &
                    state(:n), &
                    state(n+1:2*n), &
                    state(2*n+1:2*n+m), &
                    this%solution%solution_point(i) &
                )
            end do
            return
        end if
        n = this%model%coordinate_count()
        m = this%model%constraint_count()
        k = 3*id
        allocate(acc(this%count(),3), jac(m,n), force(n))
        mass = this%model%mass_diagonal()
        do i = 1, this%count()
            state = this%solution%selected_state(i)
            call this%model%applied_force(force, state(:n), state(n+1:2*n), &
                this%solution%solution_point(i))
            call this%model%jacobian(state(:n), jac)
            acc(i,:) = (force(k-2:k) - matmul(state(2*n+1:2*n+m), &
                jac(:,k-2:k))) / mass(k-2:k)
        end do
    end function

! ------------------------------------------------------------------------------
    function spatial_energy(this, kinetic) result(values)
        !! Select a physical energy history, excluding radial inertia.
        class(linkage_results), intent(in) :: this
            !! Initialized spatial snapshot.
        logical, intent(in) :: kinetic
            !! Select kinetic rather than potential energy.
        real(real64), allocatable, dimension(:) :: values, state
        real(real64) :: t, u
        integer :: i, n

        n = this%n
        allocate(values(this%count()))
        do i = 1, this%count()
            state = this%solution%selected_state(i)
            call this%spatial%energy(state(:n), state(n+1:2*n), t, u, &
                this%solution%solution_point(i), .not.kinetic)
            values(i) = merge(t, u, kinetic)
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

        if (allocated(this%spatial)) then
            energy = spatial_energy(this, .true.)
            return
        end if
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
        !! Gravitational potential relative to the world origin plus law
        !! potentials. Uninitialized results or unavailable law potentials
        !! cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        real(real64), allocatable, dimension(:) :: energy
            !! Potential energy per sample in model energy units.
        real(real64), allocatable, dimension(:) :: force, state
        integer :: j

        if (allocated(this%spatial)) then
            energy = spatial_energy(this, .false.)
            return
        end if
        allocate(force(this%model%coordinate_count()), energy(this%count()))
        call this%model%gravity_force(force)
        energy = 0.0d0
        do j = 1, size(force)
            energy = energy - force(j)*this%solution%state(j)
        end do
        if (this%model%element_count() == 0) return
        do j = 1, this%count()
            state = this%solution%selected_state(j)
            energy(j) = energy(j) + this%model%spring_energy(state(:this%n), &
                this%solution%solution_point(j))
        end do
    end function

! ------------------------------------------------------------------------------
    function constraint_error(this) result(errors)
        !! Maximum absolute position and velocity constraint violations.
        !! Uninitialized results cause error stop.
        class(linkage_results), intent(in) :: this
            !! Initialized snapshot.
        real(real64), allocatable, dimension(:,:) :: errors
            !! Max |g| and max |Gv+gt|. Spatial rows mix lengths and unitless
            !! rotational residuals; these are unscaled numerical maxima.
        real(real64), allocatable, dimension(:) :: state, g, gt, gtt
        real(real64) :: t
        real(real64), allocatable, dimension(:,:) :: jac
        integer :: i, n, m

        if (this%count() == 0) error stop "results: not initialized"
        n = this%n
        m = this%m
        allocate(errors(this%count(),2), g(m), gt(m), gtt(m), jac(m,n))
        do i = 1, this%count()
            state = this%solution%selected_state(i)
            t = this%solution%solution_point(i)
            if (allocated(this%spatial)) then
                call this%spatial%constraints(state(:n), g, t)
                call this%spatial%time_derivatives(t, gt, gtt)
                call this%spatial%jacobian(state(:n), jac)
            else
                call this%model%constraints(state(:n), g, t)
                call this%model%time_derivatives(t, gt, gtt)
                call this%model%jacobian(state(:n), jac)
            end if
            errors(i,1) = maxval(abs(g))
            errors(i,2) = maxval(abs(matmul(jac, state(n+1:2*n)) + gt))
        end do
    end function
! ------------------------------------------------------------------------------
end module
