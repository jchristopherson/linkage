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
    use diffeq, only : kennedy_carpenter_4, rosenbrock, ode_integrator, &
        ode_results, ggl_container, ode_callback_error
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
    if (argument == "invalid_stop") call check_invalid_stop()
    if (argument == "invalid_stop_mount") call check_invalid_stop_mount()
    if (argument == "invalid_stop_angle") call check_invalid_stop_angle()
    call check_custom_laws()
    call check_compliant_stops()
    call check_slider_stop_coupling()
    call check_stop_integration()
    call check_kinetic_without_potential()
    call check_axial()
    call check_free_motor()
    call check_rotor(.false.)
    call check_rotor(.true.)
    call check_slider()
    call finish_tests()
contains
! ------------------------------------------------------------------------------
    subroutine check_slider_stop_coupling()
        type(rigid_body) :: bodies(2)
        type(force_element) :: element(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: space
        real(real64) :: q(14), v(14), force(14), fp(14), fm(14), dv(14)
        real(real64) :: jac(14,14)
        real(real64), parameter :: step = 1.0d-6
        integer :: i

        bodies(1)%frames = [rigid_pose(0.3d0*x)]
        bodies(2)%frames = [rigid_pose(0.3d0*x)]
        element(1) = force_element(joint_id=1, &
            law=compliant_stop(limit=-0.5d0,stiffness=100.0d0, &
                damping=10.0d0,upper=.false.))
        call assembly%initialize(bodies, [joint(prismatic_joint,1,2)], &
            [rigid_pose ::], zero, element)
        call space%initialize(assembly)
        q = [zero, 1.0d0, zero, -0.6d0*z, 1.0d0, zero]
        v = 0.0d0
        v(3) = 0.1d0
        v(10) = -0.4d0
        call space%external_force(q, v, force, 0.0d0)
        call check_close("slider stop endpoint forces", &
            [force(:3),force(8:10)], [-15.0d0*z,15.0d0*z])
        call space%velocity_jacobian(q, v, 0.0d0, jac)
        do i = 1, 14
            dv = 0.0d0
            dv(i) = step
            call space%external_force(q, v+dv, fp, 0.0d0)
            call space%external_force(q, v-dv, fm, 0.0d0)
            call check_close("slider stop velocity Jacobian", jac(:,i), &
                (fp-fm)/(2*step), 1.0d-8)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_invalid_stop()
        type(compliant_stop) :: stop
        stop%damping = -1.0d0
        call stop%validate(.false.)
        error stop "invalid stop accepted"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_invalid_stop_mount()
        type(rigid_body) :: body(1)
        type(force_element) :: element(1)
        type(mechanism) :: assembly
        body(1)%frames = [rigid_pose()]
        element(1) = force_element(hinge=1, joint_id=1, law=compliant_stop())
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, element)
        error stop "conflicting stop mount accepted"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_invalid_stop_angle()
        type(compliant_stop) :: stop
        real(real64) :: effort
        stop%limit = acos(-1.0d0)
        effort = stop%effort(0.0d0, 0.0d0, 0.0d0, .true.)
        error stop "invalid spatial stop angle accepted"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_stop_integration()
        type(rigid_body) :: body(1)
        type(force_element) :: element(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        type(ggl_container) :: dae
        type(ode_callback_error) :: err
        type(variational_integrator) :: vi
        type(ode_results) :: raw
        class(ode_integrator), allocatable :: solver
        real(real64) :: grid(41), exact(41), exact_speed(41), initial(6), time, release
        real(real64), allocatable :: state(:), matrix(:,:)
        integer :: i, method, status

        body(1)%frames = [rigid_pose()]
        element(1) = force_element(hinge=1, &
            law=compliant_stop(limit=0.1d0,stiffness=10000.0d0))
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, element)
        call plane%initialize(assembly)
        release = 0.1d0 + acos(-1.0d0)/100.0d0
        do i = 1, size(grid)
            time = 0.005d0*(i-1)
            grid(i) = time
            if (time <= 0.1d0) then
                exact(i) = time
                exact_speed(i) = 1.0d0
            else if (time < release) then
                exact(i) = 0.1d0 + sin(100.0d0*(time-0.1d0))/100.0d0
                exact_speed(i) = cos(100.0d0*(time-0.1d0))
            else
                exact(i) = 0.1d0 - (time-release)
                exact_speed(i) = -1.0d0
            end if
        end do
        initial = [zero,zero]
        initial(6) = 1.0d0
        do method = 1, 3
            select case (method)
            case (1)
                allocate(kennedy_carpenter_4 :: solver)
            case (2)
                allocate(rosenbrock :: solver)
            case (3)
                vi%substeps = 10
                call vi%solve(plane, grid, initial, status)
                if (status /= VI_SUCCESS) error stop "stop variational solve"
                raw = vi%get_ode_results()
            end select
            if (method < 3) then
                call configure_planar_dae(plane, dae)
                allocate(state(dae%get_state_count()), source=0.0d0)
                state(:6) = initial
                call dae%initialize_multipliers(0.0d0, state, args=plane, err=err)
                if (err%error_flag /= 0) error stop "stop initial multipliers"
                call solver%set_absolute_tolerance(1.0d-9)
                call solver%set_relative_tolerance(1.0d-9)
                call solver%set_maximum_step_size(0.002d0)
                call solver%solve(dae, grid, state, args=plane, err=err)
                if (err%error_flag /= 0) error stop "stop adaptive solve"
                raw = solver%get_ode_results()
                deallocate(state, solver)
            end if
            matrix = raw%to_matrix()
            call check_close("undamped stop trajectory", matrix(:,4), exact, &
                2.0d-5)
            call check_close("undamped stop velocity", matrix(:,7), exact_speed, &
                3.0d-4)
            call check_close("undamped peak-phase stop torque", &
                [plane%element_effort(1,grid(24),matrix(24,2:4),matrix(24,5:7))], &
                [-100.0d0*sin(1.5d0)], 5.0d-4)
        end do

        element(1) = force_element(joint_id=1, &
            law=compliant_stop(limit=0.1d0,stiffness=10000.0d0))
        call assembly%initialize(body, [joint(prismatic_joint,0,1)], &
            [rigid_pose()], zero, element)
        call space%initialize(assembly)
        call configure_spatial_dae(space, dae)
        allocate(kennedy_carpenter_4 :: solver)
        allocate(state(dae%get_state_count()), source=0.0d0)
        state(4) = 1.0d0
        state(10) = 1.0d0
        call dae%initialize_multipliers(0.0d0, state, args=space, err=err)
        if (err%error_flag /= 0) error stop "slider stop initial multipliers"
        call solver%set_absolute_tolerance(1.0d-9)
        call solver%set_relative_tolerance(1.0d-9)
        call solver%set_maximum_step_size(0.002d0)
        call solver%solve(dae, grid, state, args=space, err=err)
        if (err%error_flag /= 0) error stop "slider stop adaptive solve"
        raw = solver%get_ode_results()
        matrix = raw%to_matrix()
        call check_close("spatial slider stop trajectory", matrix(:,4), exact, &
            2.0d-5)
        call check_close("spatial slider stop velocity", matrix(:,11), exact_speed, &
            3.0d-4)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_compliant_stops()
        type(compliant_stop) :: upper, lower
        type(rigid_body) :: body(1)
        type(force_element) :: elements(2)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        type(quaternion) :: orientation
        type(rigid_pose) :: ground
        real(real64) :: q(7), v(7), force(7), jac(7,7), qp(3), vp(3), fp(3)
        real(real64) :: rate, power
        integer :: i

        upper = compliant_stop(limit=0.5d0, stiffness=100.0d0, damping=10.0d0)
        lower = compliant_stop(limit=-0.5d0, stiffness=100.0d0, &
            damping=10.0d0, upper=.false.)
        call upper%validate(.false.)
        call lower%validate(.false.)
        call check_close("stop free and onset", &
            [upper%effort(0.0d0,0.4d0,1.0d0,.false.), &
             upper%effort(0.0d0,0.5d0,1.0d0,.false.), &
             upper%effort(0.0d0,0.500000001d0,1.0d0,.false.)], &
            [0.0d0,0.0d0,-0.0000002d0], 1.0d-12)
        call check_close("stop loading and rebound", &
            [upper%effort(0.0d0,0.6d0,0.5d0,.false.), &
             upper%effort(0.0d0,0.6d0,2.0d0,.false.), &
             upper%effort(0.0d0,0.6d0,-2.0d0,.false.), &
             lower%effort(0.0d0,-0.6d0,-0.5d0,.false.)], &
            [-15.0d0,-20.0d0,0.0d0,15.0d0])
        call check_close("stop potential and slopes", &
            [upper%potential(0.0d0,0.6d0,.false.), &
             upper%speed_slope(0.0d0,0.6d0,0.5d0,.false.), &
             upper%speed_slope(0.0d0,0.6d0,2.0d0,.false.), &
             lower%speed_slope(0.0d0,-0.6d0,-0.5d0,.false.)], &
            [0.5d0,-10.0d0,0.0d0,-10.0d0])
        do i = -4, 4
            rate = real(i,real64)
            power = upper%effort(0.0d0,0.6d0,rate,.false.)*rate + 10.0d0*rate
            if (power > 1.0d-12) error stop "stop damping generated energy"
            power = lower%effort(0.0d0,-0.6d0,rate,.false.)*rate - 10.0d0*rate
            if (power > 1.0d-12) error stop "lower stop damping generated energy"
        end do

        body(1)%frames = [rigid_pose()]
        elements(1) = force_element(hinge=1, law=upper)
        elements(2) = force_element(hinge=1, law=lower)
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, elements)
        call plane%initialize(assembly)
        qp = 0.6d0*z
        vp = 0.5d0*z
        call plane%applied_force(fp, qp, vp, 0.0d0)
        call check_close("planar stop torque", fp, -15.0d0*z)
        call check_close("planar stop energy", [plane%spring_energy(qp)], [0.5d0])
        call space%initialize(assembly)
        orientation = quaternion(0.6d0,z)
        q = [zero, orientation%to_array()]
        v = 0.0d0
        v(4:7) = quaternion_rate(orientation, 0.5d0*z)
        call check_close("spatial stop effort", &
            [space%element_effort(1,0.0d0,q,v)], [-15.0d0])

        elements(1) = force_element(joint_id=1, law=upper)
        elements(2) = force_element(joint_id=1, law=lower)
        call assembly%initialize(body, [joint(prismatic_joint,0,1)], &
            [rigid_pose()], zero, elements)
        call space%initialize(assembly)
        q = [-0.6d0*z, 1.0d0, zero]
        v = [-0.5d0*z, 0.0d0, zero]
        call space%applied_force(q, v, force, 0.0d0)
        call space%velocity_jacobian(q, v, 0.0d0, jac)
        call check_close("signed slider stop force", force(:3), 15.0d0*z)
        call check_close("signed slider stop energy and slope", &
            [space%spring_energy(q),jac(3,3)], [0.5d0,-10.0d0])
        q(3) = 0.6d0
        v(3) = 0.5d0
        call check_close("upper slider stop effort", &
            [space%element_effort(1,0.0d0,q,v)], [-15.0d0])
        orientation = quaternion(acos(0.0d0), y)
        ground%orientation = orientation
        call assembly%initialize(body, [joint(prismatic_joint,0,1)], &
            [ground], zero, elements)
        call space%initialize(assembly)
        q = [-0.6d0*x, orientation%to_array()]
        v = [-0.5d0*x, 0.0d0, zero]
        call space%applied_force(q, v, force, 0.0d0)
        call check_close("rotated slider stop force", force(:3), 15.0d0*x)
    end subroutine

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
