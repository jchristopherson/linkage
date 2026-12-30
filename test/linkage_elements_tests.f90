! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module custom_element_test_laws
    !! Test laws for polymorphic copying and optional derivatives.
    use iso_fortran_env, only : real64
    use linkage, only : force_law
    implicit none
    private
    public :: cubic_law
    public :: analytic_cubic_law
    public :: unknown_energy_law

    type, extends(force_law) :: cubic_law
        !! Nonlinear spring and damper with allocatable parameters.
        real(real64), allocatable :: coefficients(:)
            !! Stiffness and damping coefficients.
    contains
        procedure :: effort => cubic_effort
        procedure :: potential => cubic_potential
    end type
    type, extends(cubic_law) :: analytic_cubic_law
        !! Cubic law with an analytic speed derivative.
    contains
        procedure :: speed_slope => cubic_slope
    end type
    type, extends(force_law) :: unknown_energy_law
        !! Force law deliberately omitting its potential.
    contains
        procedure :: effort => unknown_effort
    end type
contains
! ------------------------------------------------------------------------------
    function cubic_effort(this, t, position, speed, periodic) result(effort)
        !! Evaluate the cubic spring and damping contributions.
        class(cubic_law), intent(in) :: this
            !! Law parameters.
        real(real64), intent(in) :: t
            !! Sample time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! Whether the mount uses a principal hinge angle.
        real(real64) :: effort
            !! Signed effort.
        effort = -this%coefficients(1)*position**3 - &
            this%coefficients(2)*speed**3
    end function

! ------------------------------------------------------------------------------
    function cubic_potential(this, t, position, periodic) result(energy)
        !! Return the cubic spring potential with a time-dependent offset.
        class(cubic_law), intent(in) :: this
            !! Law parameters.
        real(real64), intent(in) :: t
            !! Sample time.
        real(real64), intent(in) :: position
            !! Element position.
        logical, intent(in) :: periodic
            !! Whether the mount uses a principal hinge angle.
        real(real64) :: energy
            !! Potential energy.
        energy = t + this%coefficients(1)*position**4/4
    end function

! ------------------------------------------------------------------------------
    function cubic_slope(this, t, position, speed, periodic) result(slope)
        !! Evaluate the analytic speed derivative.
        class(analytic_cubic_law), intent(in) :: this
            !! Law parameters.
        real(real64), intent(in) :: t
            !! Sample time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! Whether the mount uses a principal hinge angle.
        real(real64) :: slope
            !! Speed derivative of effort.
        slope = -3*this%coefficients(2)*speed**2
    end function

! ------------------------------------------------------------------------------
    function unknown_effort(this, t, position, speed, periodic) result(effort)
        !! Return effort while leaving potential unavailable.
        class(unknown_energy_law), intent(in) :: this
            !! Law parameters.
        real(real64), intent(in) :: t
            !! Sample time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! Whether the mount uses a principal hinge angle.
        real(real64) :: effort
            !! Signed effort.
        effort = -position
    end function
end module

program linkage_elements_tests
    !! Exercise mounted laws, prescribed motions and recovered efforts.
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : kennedy_carpenter_4, ggl_container, ode_callback_error
    use test_support, only : check_close, finish_tests
    use custom_element_test_laws, only : cubic_law, analytic_cubic_law, &
        unknown_energy_law
    implicit none
    real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
    real(real64), parameter :: y(3) = [0.0d0,1.0d0,0.0d0]
    real(real64), parameter :: z(3) = [0.0d0,0.0d0,1.0d0]
    real(real64), parameter :: zero(3) = 0.0d0
    real(real64), parameter :: times(3) = [0.0d0,0.05d0,0.1d0]
    character(32) :: argument

    call get_command_argument(1, argument)
    if (argument == "unknown_energy") call check_unknown_energy()
    call check_custom_laws()
    call check_kinetic_without_potential()
    call check_axial()
    call check_free_motor()
    call check_rotor(.false.)
    call check_rotor(.true.)
    call check_slider()
    call finish_tests()
contains
! ------------------------------------------------------------------------------
    subroutine check_custom_laws()
        !! Custom laws retain independent state and support both slope paths.
        type(rigid_body) :: body(1)
        type(force_element) :: e(2)
        type(cubic_law) :: numerical
        type(analytic_cubic_law) :: analytic
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        type(variational_integrator) :: vi
        type(linkage_results) :: history
        type(quaternion) :: orientation
        real(real64) :: q(3), v(3), f(3), jac(3,3)
        real(real64) :: angle(3)

        body(1)%frames = [rigid_pose()]
        numerical%coefficients = [2.0d0,3.0d0]
        analytic%coefficients = [4.0d0,1.0d0]
        e(1) = force_element(hinge=1, law=numerical)
        e(2) = force_element(hinge=1, law=analytic)
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, e)
        numerical%coefficients = 100.0d0
        analytic%coefficients = 100.0d0
        call e(1)%set_law(unknown_energy_law())
        call e(2)%set_law(unknown_energy_law())
        call plane%initialize(assembly)
        call space%initialize(assembly)
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero)
        q = 0.5d0*z
        v = 0.2d0*z
        call plane%applied_force(f, q, v, 0.0d0)
        call check_close("custom law snapshot", f, -0.782d0*z, 1.0d-10)
        call plane%velocity_jacobian(q, v, 0.0d0, jac)
        call check_close("custom law speed derivatives", [jac(3,3)], &
            [-0.48d0], 1.0d-9)
        call check_close("custom potential", [plane%spring_energy(q)], &
            [0.09375d0], 1.0d-10)
        call check_close("time-dependent potential", &
            [plane%spring_energy(q, 2.0d0)], [4.09375d0], 1.0d-10)
        call vi%solve(plane, times, [q,v])
        call history%initialize(plane, vi%get_ode_results())
        call plane%initialize(assembly)
        angle = history%joint_angle(1)
        call check_close("planar potential times", history%potential_energy(), &
            2*times + 1.5d0*angle**4, 1.0d-9)
        orientation = quaternion(0.5d0,z)
        call vi%solve(space, times, [zero,orientation%to_array(),zero, &
            quaternion_rate(orientation,0.2d0*z)])
        call history%initialize(space, vi%get_ode_results())
        angle = history%joint_angle(1)
        call check_close( &
            "spatial potential times", &
            history%potential_energy(), &
            2*times + 1.5d0*angle**4, &
            1.0d-9 &
        )
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_kinetic_without_potential()
        !! Spatial kinetic energy does not require a law's potential.
        type(rigid_body) :: body(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: space
        type(variational_integrator) :: vi
        type(linkage_results) :: history

        body(1)%frames = [rigid_pose()]
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, &
            [force_element(hinge=1, law=unknown_energy_law())])
        call space%initialize(assembly)
        call vi%solve(space, times, [zero,1.0d0,zero,zero,0.0d0,zero])
        call history%initialize(space, vi%get_ode_results())
        call check_close("kinetic energy without potential", &
            history%kinetic_energy(), [0.0d0,0.0d0,0.0d0])
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_unknown_energy()
        !! An unspecified potential must not be reported as zero.
        type(rigid_body) :: body(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        real(real64) :: energy

        body(1)%frames = [rigid_pose()]
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, &
            [force_element(hinge=1, law=unknown_energy_law())])
        call plane%initialize(assembly)
        energy = plane%spring_energy(z)
        print *, energy
        error stop "missing unknown-potential error"
    end subroutine

! ------------------------------------------------------------------------------
    function command(t, position, speed) result(effort)
        !! Depend on every callback argument to detect stale samples.
        real(real64), intent(in) :: t, position, speed
        real(real64) :: effort
        effort = t + position + speed
    end function

! ------------------------------------------------------------------------------
    function profile(t) result(target)
        !! Accelerating drive with a nonzero initial speed.
        real(real64), intent(in) :: t
        real(real64) :: target(3)
        target = [1.0d0+t+t*t, 1.0d0+2.0d0*t, 2.0d0]
    end function

! ------------------------------------------------------------------------------
    subroutine check_axial()
        !! A pair of eccentric moving frames. Positive rotation of A
        !! lengthens the element. Check equal/opposite forces and moments.
        type(rigid_body) :: bodies(2)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        type(force_element) :: e(3)
        type(effort_motor) :: motor
        type(motion_constraint) :: drive(1)
        type(cubic_law) :: custom
        real(real64) :: q(6), v(6), f(6), qs(14), vs(14), fs(14)
        real(real64) :: jp(3,6), jm(3,6), curvature(3), d(6)
        real(real64) :: tangent(6,6), fp(6), fm(6), dv(6)
        logical :: adjacent(2,2)
        integer :: endpoints(2,2)
        real(real64), parameter :: h = 1.0d-5
        integer :: i

        bodies(1)%center_of_mass = x
        bodies(1)%frames = [rigid_pose(x), rigid_pose(x+y)]
        bodies(2)%frames = [rigid_pose(-2*x), rigid_pose(y)]
        motor%motor = 1.0d0
        motor%command => command
        e(1) = force_element(body_a=1, body_b=2, frame_a=2, frame_b=2, &
            law=linear_spring(stiffness=10.0d0, rest=1.0d0))
        e(2) = force_element(body_a=1, body_b=2, frame_a=2, frame_b=2, &
            law=viscous_damper(damping=2.0d0))
        e(3) = force_element(body_a=1, body_b=2, frame_a=2, frame_b=2, &
            law=motor)
        call assembly%initialize(bodies, [joint(revolute_joint,1,2)], &
            [rigid_pose ::], zero, e)
        call plane%initialize(assembly)
        call space%initialize(assembly)
        q = [zero, 2*x]
        v = [z, zero]
        qs = [zero, 1.0d0, zero, 2*x, 1.0d0, zero]
        vs = 0.0d0
        vs(7) = 0.5d0
        call plane%applied_force(f, q, v, 1.0d0)
        call space%applied_force(qs, vs, fs, 1.0d0)
        call check_close("eccentric axial load", f, [7*(x-z), 7*(z-x)])
        call plane%velocity_jacobian(q, v, 1.0d0, tangent)
        do i = 1, 6
            dv = 0.0d0
            dv(i) = h
            call plane%applied_force(fp, q, v+dv, 1.0d0)
            call plane%applied_force(fm, q, v-dv, 1.0d0)
            call check_close("element velocity Jacobian", tangent(:,i), &
                (fp-fm)/(2*h), 1.0d-8)
        end do
        call check_close("spatial axial forces", [fs(:3),fs(8:10)], &
            [7*x,-7*x])
        call check_close("spatial central torques", [fs(7),fs(14)]/2, &
            [-7.0d0,7.0d0])
        call check_close("elastic energy", [plane%spring_energy(q), &
            space%spring_energy(qs)], [5.0d0,5.0d0])

        drive(1)%body_a = 1
        drive(1)%body_b = 2
        drive(1)%frame_a = 2
        drive(1)%frame_b = 2
        drive(1)%profile => profile
        call assembly%initialize(bodies, [joint(revolute_joint,1,2)], &
            [rigid_pose ::], zero, motions=drive)
        call plane%initialize(assembly)
        d = [y+z,x-y]
        v = [x+y,z-y]
        call plane%jacobian(q+h*d, jp)
        call plane%jacobian(q-h*d, jm)
        call plane%curvature(q, d, v, curvature)
        call check_close("distance curvature", curvature, &
            matmul(jp-jm,v)/(2*h), 1.0d-8)

        custom%coefficients = [1.0d0,1.0d0]
        e(1) = force_element(body_a=1, body_b=2, frame_a=2, frame_b=2, &
            law=custom)
        call assembly%initialize(bodies, [joint(revolute_joint,1,2)], &
            [rigid_pose ::], zero, e(:1))
        call plane%initialize(assembly)
        adjacent = .false.
        endpoints = 0
        call plane%element_connectivity(endpoints, adjacent, .false.)
        if (.not.adjacent(1,2) .or. .not.adjacent(2,1)) &
            error stop "missing custom law velocity coupling"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine integrate(model, dae, initial, result)
        !! Exercise the public GGL initialization and integration route.
        class(*), intent(in) :: model
        type(ggl_container), intent(inout) :: dae
        real(real64), intent(in), dimension(:) :: initial
        type(linkage_results), intent(out) :: result
        type(kennedy_carpenter_4) :: solver
        type(ode_callback_error) :: err
        real(real64), allocatable, dimension(:) :: state
        real(real64), allocatable, dimension(:,:) :: drift

        allocate(state(dae%get_state_count()))
        state = 0.0d0
        state(:size(initial)) = initial
        call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
        if (err%error_flag /= 0) error stop "element initialization failed"
        if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-9, &
            args=model)) error stop "inconsistent drive"
        call solver%set_absolute_tolerance(1.0d-10)
        call solver%set_relative_tolerance(1.0d-10)
        call solver%set_maximum_step_size(0.005d0)
        call solver%solve(dae, times, state, args=model, err=err)
        if (err%error_flag /= 0) error stop "element integration failed"
        select type (model)
        type is (planar_mechanism)
            call result%initialize(model, solver%get_ode_results())
        type is (spatial_mechanism)
            call result%initialize(model, solver%get_ode_results())
        end select
        drift = result%constraint_error()
        call check_close("moving constraint drift", maxval(drift,dim=1), &
            [0.0d0,0.0d0], 1.0d-7)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_free_motor()
        !! Unlike a motion profile, a motor leaves the angle free. With
        !! unit inertia and torque 2 + time, integrate the cubic trajectory.
        type(rigid_body) :: body(1)
        type(force_element) :: e(3)
        type(effort_motor) :: motor
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(ggl_container) :: dae
        type(linkage_results) :: history
        real(real64) :: acc(3,3)

        body(1)%frames = [rigid_pose()]
        motor%motor = 2.0d0
        motor%command => command
        e(1) = force_element(hinge=1, law=linear_spring(stiffness=1.0d0))
        e(2) = force_element(hinge=1, law=viscous_damper(damping=1.0d0))
        e(3) = force_element(hinge=1, law=motor)
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, e)
        call plane%initialize(assembly)
        call configure_planar_dae(plane, dae)
        call integrate(plane, dae, [zero,zero], history)
        call check_close("motor response", history%joint_angle(1), &
            times**2 + times**3/6, 1.0d-8)
        acc = history%body_acceleration(1)
        call check_close("motor acceleration", acc(:,3), 2+times, 1.0d-8)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_rotor(spatial)
        !! Unit central inertia: drive torque plus applied torque equals
        !! prescribed acceleration. Neither is a bearing moment.
        logical, intent(in) :: spatial
        type(force_element) :: e(3)
        type(effort_motor) :: motor
        type(motion_constraint) :: drive(1)
        type(rigid_body) :: body(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        type(ggl_container) :: dae
        type(linkage_results) :: history
        type(variational_integrator) :: vi
        type(quaternion) :: p
        type(constraint_row), allocatable :: rows(:)
        real(real64) :: angle(3), speed(3), applied(3)
        real(real64), allocatable, dimension(:,:) :: acc, moments

        body(1)%frames = [rigid_pose()]
        motor%motor = 0.5d0
        motor%command => command
        e(1) = force_element(hinge=1, &
            law=linear_spring(stiffness=3.0d0, rest=0.2d0))
        e(2) = force_element(hinge=1, law=viscous_damper(damping=2.0d0))
        e(3) = force_element(hinge=1, law=motor)
        drive(1)%hinge = 1
        drive(1)%profile => profile
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, e, drive)
        if (spatial) then
            call space%initialize(assembly)
            rows = space%constraint_map()
            call configure_spatial_dae(space, dae)
            p = quaternion(1.0d0,z)
            call integrate(space, dae, [zero,p%to_array(),zero, &
                quaternion_rate(p,z)], history)
        else
            call plane%initialize(assembly)
            rows = plane%constraint_map()
            call configure_planar_dae(plane, dae)
            call integrate(plane, dae, [z,z], history)
        end if
        if (rows(size(rows))%index /= 1) error stop "motion source index"
        angle = 1.0d0 + times + times**2
        speed = 1.0d0 + 2*times
        applied = 1.1d0 + times - 2*angle - speed
        call check_close("prescribed angle", history%joint_angle(1), &
            angle, 1.0d-7)
        call check_close("torsion", history%element_effort(1) + &
            history%element_effort(2) + history%element_effort(3), &
            applied, 1.0d-7)
        call check_close("drive torque", history%element_effort(4), &
            2.0d0-applied, 1.0d-7)
        call check_close("torsional energy", history%potential_energy(), &
            1.5d0*(angle-0.2d0)**2, 1.0d-7)
        acc = history%body_acceleration(1)
        call check_close("rotor acceleration", acc(:,size(acc,2)), &
            [2.0d0,2.0d0,2.0d0], 1.0d-7)
        moments = history%joint_moment_history(1)
        call check_close("ideal bearing", maxval(abs(moments),dim=1), zero)

        ! A prescribed angle determines the trajectory exactly. Both
        ! solvers should recover the same instantaneous drive effort.
        vi%linear_solver = VI_BANDED
        vi%substeps = 4
        if (spatial) then
            call vi%solve(space, times, [zero,p%to_array(),zero, &
                quaternion_rate(p,z)])
            call history%initialize(space, vi%get_ode_results())
        else
            call vi%solve(plane, times, [z,z])
            call history%initialize(plane, vi%get_ode_results())
        end if
        call check_close("variational drive tracking", history%joint_angle(1), &
            angle, 1.0d-10)
        call check_close("variational drive torque", &
            history%element_effort(4), 2.0d0-applied, 1.0d-9)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_slider()
        !! A driven prismatic slide must accelerate against gravity.
        type(motion_constraint) :: e(1)
        type(rigid_body) :: body(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: space
        type(ggl_container) :: dae
        type(linkage_results) :: history
        real(real64) :: acc(3,6), pose(3,7)

        body(1)%mass = 2.0d0
        body(1)%frames = [rigid_pose()]
        e(1)%body_b = 1
        e(1)%profile => profile
        call assembly%initialize(body, [joint(prismatic_joint,0,1)], &
            [rigid_pose()], -3*z, motions=e)
        call space%initialize(assembly)
        call configure_spatial_dae(space, dae)
        call integrate(space, dae, [z,1.0d0,zero,z,0.0d0,zero], history)
        pose = history%body_position(1)
        acc = history%body_acceleration(1)
        call check_close("slide position", pose(:,3), &
            1.0d0+times+times**2, 1.0d-7)
        call check_close("linear drive", history%element_effort(1), &
            [10.0d0,10.0d0,10.0d0], 1.0d-7)
        call check_close("slide acceleration", acc(:,3), &
            [2.0d0,2.0d0,2.0d0], 1.0d-7)
    end subroutine
end program
