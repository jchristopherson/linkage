! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program joint_stop_benchmark
    !! Compare sampled stop responses with a refined KC4 reference.
    use iso_fortran_env, only : real64, int64, compiler_version
    use ieee_arithmetic, only : ieee_is_finite
    use linkage
    use diffeq, only : ode_results, ode_integrator, ggl_container, &
        ode_callback_error, bdf, rosenbrock, kennedy_carpenter_4
    implicit none
    integer, parameter :: samples = 401
    real(real64), parameter :: zero(3) = 0.0d0
    real(real64) :: times(samples), initial(6), elapsed, damping, stiffness, gap
    real(real64), allocatable :: reference(:,:), refined(:,:), result(:,:)
    type(rigid_body) :: body(1)
    type(force_element) :: elements(1)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    integer :: i, scenario, method, level, steps, failures
    character(12), parameter :: names(4) = [character(12) :: &
        "BDF", "Rosenbrock", "KC4", "Variational"]

    do i = 1, samples
        times(i) = 0.0005d0*(i-1)
    end do
    body(1)%frames = [rigid_pose()]
    initial = [zero, zero]
    initial(6) = 1.0d0
    print '(a)', compiler_version()
    print '(a)', "case method setting steps failed ms max_angle_error max_speed_error " // &
        "max_effort_error sampled_penetration sampled_peak_effort peak_time " // &
        "final_energy position_residual velocity_residual"
    do scenario = 1, 4
        stiffness = merge(10000.0d0, 1000000.0d0, scenario <= 2)
        damping = 0.0d0
        if (mod(scenario,2) == 0) damping = 0.2d0*sqrt(stiffness)
        print '(a,i0,a,es10.3,a,es10.3)', "case ", scenario, &
            " stiffness ", stiffness, " damping ", damping
        elements(1) = force_element(hinge=1, &
            law=compliant_stop(limit=0.1d0,stiffness=stiffness,damping=damping))
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, elements)
        call model%initialize(assembly)
        call run(3, 1.0d-11, 0.00005d0, reference, elapsed, steps, failures)
        call run(3, 1.0d-11, 0.000025d0, refined, elapsed, steps, failures)
        gap = maxval(abs(reference(:,2:7)-refined(:,2:7)))
        print '(a,i0,a,es12.4)', "case ", scenario, " reference state gap ", gap
        if (gap > 1.0d-6) error stop "stop reference did not converge"
        reference = refined
        call run(2, 1.0d-11, 0.000025d0, result, elapsed, steps, failures)
        gap = maxval(abs(result(:,2:7)-reference(:,2:7)))
        print '(a,i0,a,es12.4)', "case ", scenario, " independent state gap ", gap
        if (gap > 1.0d-6) error stop "stop reference disagrees with Rosenbrock"
        do method = 1, 4
            do level = 1, merge(4,2,method==4)
                if (method == 4) then
                    call run(method, real(2**(level-1),real64), &
                        0.0d0, result, elapsed, steps, failures)
                else
                    call run(method, 10.0d0**(-3-3*level), &
                        0.002d0, result, elapsed, steps, failures)
                end if
                call report(names(method), scenario, method, level, result, &
                    reference, elapsed, steps, failures)
            end do
        end do
    end do
contains
! ------------------------------------------------------------------------------
    subroutine run(method, setting, max_step, result, seconds, steps, failures)
        integer, intent(in) :: method
        real(real64), intent(in) :: setting, max_step
        real(real64), allocatable, intent(out) :: result(:,:)
        real(real64), intent(out) :: seconds
        integer, intent(out) :: steps, failures
        class(ode_integrator), allocatable :: adaptive
        type(variational_integrator) :: fixed
        type(ggl_container) :: dae
        type(ode_callback_error) :: err
        type(ode_results) :: raw
        real(real64), allocatable :: state(:)
        integer(int64) :: start, finish, rate
        integer :: status

        call system_clock(start, rate)
        if (method == 4) then
            fixed%substeps = nint(setting)
            call fixed%solve(model, times, initial, status)
            if (status /= VI_SUCCESS) then
                print '(a,i0)', "variational failure: ", status
                error stop "stop benchmark failed"
            end if
            raw = fixed%get_ode_results()
        else
            select case (method)
            case (1)
                allocate(bdf :: adaptive)
            case (2)
                allocate(rosenbrock :: adaptive)
            case (3)
                allocate(kennedy_carpenter_4 :: adaptive)
            end select
            call configure_planar_dae(model, dae)
            allocate(state(dae%get_state_count()), source=0.0d0)
            state(:size(initial)) = initial
            call dae%initialize_multipliers(times(1), state, args=model, err=err)
            if (err%error_flag /= 0) error stop "stop multiplier initialization"
            call adaptive%set_absolute_tolerance(setting)
            call adaptive%set_relative_tolerance(setting)
            call adaptive%set_maximum_step_size(max_step)
            call adaptive%solve(dae, times, state, args=model, err=err)
            if (err%error_flag /= 0) then
                print '(a,i0,a,i0)', "adaptive method ", method, &
                    " failure: ", err%error_flag
                error stop "stop benchmark failed"
            end if
            raw = adaptive%get_ode_results()
        end if
        call system_clock(finish)
        seconds = real(finish-start,real64)/rate
        steps = raw%statistics%successful_steps
        failures = raw%statistics%failed_steps
        result = raw%to_matrix()
        if (size(result,1) /= samples .or. size(result,2) /= 11) &
            error stop "stop benchmark incomplete history"
        if (.not.all(ieee_is_finite(result))) error stop "stop benchmark nonfinite"
        if (any(abs(result(:,1)-times) > 1.0d-12)) &
            error stop "stop benchmark incorrect output times"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine report(name, scenario, method, level, result, reference, seconds, steps, failures)
        character(*), intent(in) :: name
        integer, intent(in) :: scenario, method, level, steps, failures
        real(real64), intent(in) :: result(:,:), reference(:,:), seconds
        real(real64) :: efforts(samples), expected(samples), penetration, energy, setting
        real(real64) :: g(2), jac(2,3), position_error, velocity_error
        integer :: j

        position_error = 0.0d0
        velocity_error = 0.0d0
        do j = 1, samples
            efforts(j) = model%element_effort(1,times(j),result(j,2:4),result(j,5:7))
            expected(j) = model%element_effort(1,times(j),reference(j,2:4), &
                reference(j,5:7))
            call model%constraints(result(j,2:4), g)
            call model%jacobian(result(j,2:4), jac)
            position_error = max(position_error,maxval(abs(g)))
            velocity_error = max(velocity_error,maxval(abs(matmul(jac,result(j,5:7)))))
        end do
        penetration = max(0.0d0,maxval(result(:,4))-0.1d0)
        energy = 0.5d0*result(samples,7)**2 + &
            model%spring_energy(result(samples,2:4))
        if (method == 4) then
            setting = real(2**(level-1),real64)
        else
            setting = 10.0d0**(-3-3*level)
        end if
        print '(i0,1x,a,1x,es9.2,1x,i0,1x,i0,1x,f10.3,1x,9(es11.3,1x))', &
            scenario, trim(name), setting, steps, failures, 1000*seconds, &
            maxval(abs(result(:,4)-reference(:,4))), &
            maxval(abs(result(:,7)-reference(:,7))), &
            maxval(abs(efforts-expected)), penetration, maxval(abs(efforts)), &
            times(maxloc(abs(efforts),dim=1)), energy, position_error, velocity_error
    end subroutine
end program
