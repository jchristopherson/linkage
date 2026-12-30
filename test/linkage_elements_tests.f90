! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_elements_tests
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : kennedy_carpenter_4, ggl_container, ode_callback_error
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
    real(real64), parameter :: y(3) = [0.0d0,1.0d0,0.0d0]
    real(real64), parameter :: z(3) = [0.0d0,0.0d0,1.0d0]
    real(real64), parameter :: zero(3) = 0.0d0
    real(real64), parameter :: times(3) = [0.0d0,0.05d0,0.1d0]

    call check_axial()
    call check_free_motor()
    call check_rotor(.false.)
    call check_rotor(.true.)
    call check_slider()
    call finish_tests()
contains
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
        type(force_element) :: e(1)
        real(real64) :: q(6), v(6), f(6), qs(14), vs(14), fs(14)
        real(real64) :: jp(3,6), jm(3,6), curvature(3), d(6)
        real(real64) :: tangent(6,6), fp(6), fm(6), dv(6)
        real(real64), parameter :: h = 1.0d-5
        integer :: i

        bodies(1)%center_of_mass = x
        bodies(1)%frames = [rigid_pose(x), rigid_pose(x+y)]
        bodies(2)%frames = [rigid_pose(-2*x), rigid_pose(y)]
        e(1) = force_element(body_a=1, body_b=2, frame_a=2, frame_b=2, &
            stiffness=10.0d0, rest=1.0d0, damping=2.0d0, motor=1.0d0)
        e(1)%command => command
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

        e(1) = force_element(body_a=1, body_b=2, frame_a=2, frame_b=2)
        e(1)%motion => profile
        call assembly%initialize(bodies, [joint(revolute_joint,1,2)], &
            [rigid_pose ::], zero, e)
        call plane%initialize(assembly)
        d = [y+z,x-y]
        v = [x+y,z-y]
        call plane%jacobian(q+h*d, jp)
        call plane%jacobian(q-h*d, jm)
        call plane%curvature(q, d, v, curvature)
        call check_close("distance curvature", curvature, &
            matmul(jp-jm,v)/(2*h), 1.0d-8)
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
        type(force_element) :: e(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(ggl_container) :: dae
        type(linkage_results) :: history
        real(real64) :: acc(3,3)

        body(1)%frames = [rigid_pose()]
        e(1) = force_element(hinge=1, stiffness=1.0d0, damping=1.0d0, &
            motor=2.0d0)
        e(1)%command => command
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
        type(force_element) :: e(2)
        type(rigid_body) :: body(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        type(ggl_container) :: dae
        type(linkage_results) :: history
        type(variational_integrator) :: vi
        type(quaternion) :: p
        real(real64) :: angle(3), speed(3), applied(3)
        real(real64), allocatable, dimension(:,:) :: acc, moments

        body(1)%frames = [rigid_pose()]
        e(1) = force_element(hinge=1, stiffness=3.0d0, damping=2.0d0, &
            motor=0.5d0, rest=0.2d0)
        e(1)%command => command
        e(2)%hinge = 1
        e(2)%motion => profile
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, e)
        if (spatial) then
            call space%initialize(assembly)
            call configure_spatial_dae(space, dae)
            p = quaternion(1.0d0,z)
            call integrate(space, dae, [zero,p%to_array(),zero, &
                quaternion_rate(p,z)], history)
        else
            call plane%initialize(assembly)
            call configure_planar_dae(plane, dae)
            call integrate(plane, dae, [z,z], history)
        end if
        angle = 1.0d0 + times + times**2
        speed = 1.0d0 + 2*times
        applied = 1.1d0 + times - 2*angle - speed
        call check_close("prescribed angle", history%joint_angle(1), &
            angle, 1.0d-7)
        call check_close("torsion", history%element_effort(1), applied, 1.0d-7)
        call check_close("drive torque", history%element_effort(2), &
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
            history%element_effort(2), 2.0d0-applied, 1.0d-9)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_slider()
        !! A driven prismatic slide must accelerate against gravity.
        type(force_element) :: e(1)
        type(rigid_body) :: body(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: space
        type(ggl_container) :: dae
        type(linkage_results) :: history
        real(real64) :: acc(3,6), pose(3,7)

        body(1)%mass = 2.0d0
        body(1)%frames = [rigid_pose()]
        e(1)%body_b = 1
        e(1)%motion => profile
        call assembly%initialize(body, [joint(prismatic_joint,0,1)], &
            [rigid_pose()], -3*z, e)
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
