! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_variational_tests
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : ode_results, ode_results_statistics
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: zero(3) = 0.0d0
    real(real64), parameter :: z(3) = [0.0d0,0.0d0,1.0d0]

    call oscillator()
    call damped_rotor()
    call spinning_body()
    call conical_pendulum()
    call graph_recovery()
    call failures()
    call finish_tests()
contains
! ------------------------------------------------------------------------------
    subroutine oscillator()
        !! A centered pin and unit inertia reduce to theta'' = -4 theta.
        !! Halving h should cut the angle error by a factor of four.
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(rigid_body) :: body(1)
        type(force_element) :: spring(1)
        type(variational_integrator) :: solver
        type(linkage_results) :: history
        type(ode_results_statistics) :: stats
        real(real64) :: errors(2), theta(3), energy(401), times(401)
        integer :: i

        body(1)%frames = [rigid_pose()]
        spring(1) = force_element(hinge=1, law=linear_spring(stiffness=4.0d0))
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, spring)
        call model%initialize(assembly)
        do i = 1, 2
            solver%substeps = 10*i
            call solver%solve(model, [0.0d0,0.5d0,1.0d0], [z,zero])
            call history%initialize(model, solver%get_ode_results())
            theta = history%joint_angle(1)
            errors(i) = abs(theta(3)-cos(2.0d0))
            stats = history%statistics()
            if (stats%successful_steps /= 20*i .or. stats%failed_steps /= 0) &
                error stop "incorrect substep count"
            if (stats%matrix_factorizations < 1 .or. &
                stats%function_evaluations < 2*stats%successful_steps) &
                error stop "missing variational statistics"
        end do
        if (errors(2) <= 0.0d0) error stop "missing oscillator error"
        call check_close("second-order oscillator", [errors(1)/errors(2)], &
            [4.0d0], 0.005d0)
        if (errors(2) > 2.0d-4) error stop "oscillator error"

        times = [(0.25d0*(i-1), i=1,size(times))]
        solver%substeps = 5
        call solver%solve(model, times, [z,zero])
        call history%initialize(model, solver%get_ode_results())
        energy = history%kinetic_energy() + history%potential_energy()
        call check_close("bounded energy over 100 seconds", &
            [maxval(abs(energy-2.0d0))], [0.0d0], 0.00501d0)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine damped_rotor()
        !! With unit inertia and damping 2, the endpoint force depends on
        !! the unknown velocity. One step has the trapezoidal decay factor.
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(rigid_body) :: body(1)
        type(variational_integrator) :: solver
        type(linkage_results) :: history
        real(real64) :: rates(3,3)
        real(real64), parameter :: ratio = 0.9d0/1.1d0

        body(1)%frames = [rigid_pose()]
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], zero, &
            [force_element(hinge=1, law=viscous_damper(damping=2.0d0))])
        call model%initialize(assembly)
        call solver%solve(model, [0.0d0,0.1d0,0.2d0], [zero,z])
        call history%initialize(model, solver%get_ode_results())
        rates = history%body_velocity(1)
        call check_close("implicit damping", rates(:,3), &
            [1.0d0,ratio,ratio**2], 1.0d-10)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine spinning_body()
        !! Asymmetric torque-free motion preserves WORLD angular momentum.
        !! A componentwise constant angular velocity would fail this check.
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(rigid_body) :: body(1)
        type(variational_integrator) :: solver
        type(linkage_results) :: history
        type(quaternion) :: p
        real(real64) :: pose(11,7), v(11,6), times(11), r(3,3), spin(3)
        real(real64) :: initial(14), drift(11,2)
        integer :: i

        body(1)%inertia(2,2) = 2.0d0
        body(1)%inertia(3,3) = 2.5d0
        call assembly%initialize(body, [joint ::], [rigid_pose ::], zero)
        call model%initialize(assembly)
        initial = [zero,1.0d0,zero,zero,0.0d0,0.5d0,1.0d0,1.5d0]
        times = [(0.1d0*(i-1), i=1,size(times))]
        solver%substeps = 20
        call solver%solve(model, times, initial)
        call history%initialize(model, solver%get_ode_results())
        pose = history%body_position(1)
        v = history%body_velocity(1)
        drift = history%constraint_error()
        call check_close("quaternion norm and tangency", maxval(drift,dim=1), &
            [0.0d0,0.0d0], 1.0d-10)
        do i = 1, size(times)
            p = quaternion(pose(i,4:7))
            r = p%to_matrix()
            spin = matmul(body(1)%inertia, matmul(transpose(r),v(i,4:6)))
            call check_close("world angular momentum", matmul(r,spin), &
                [1.0d0,4.0d0,7.5d0], 1.0d-8)
        end do
        if (abs(v(2,4)-1.0d0) < 0.1d0) error stop "missing gyroscopic motion"

        ! At small h the quaternion norm residual can reach roundoff
        ! before its quotient by h reaches the Newton tolerance.
        solver%substeps = 10
        call solver%solve(model, [0.0d0,1.0d-4], initial)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine conical_pendulum()
        !! Check a nonlinear spatial joint against steady precession.
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(rigid_body) :: body(1)
        type(variational_integrator) :: solver
        type(linkage_results) :: history
        type(joint_reaction) :: load
        real(real64) :: center(3), pose(3,7), radial(3), drift(3,2)

        center = [0.6d0,0.0d0,-0.8d0]
        body(1)%frames = [rigid_pose(-center)]
        call assembly%initialize(body, [joint(spherical_joint,0,1)], &
            [rigid_pose()], -6.4d0*z)
        call model%initialize(assembly)
        solver%substeps = 100
        call solver%solve(model, [0.0d0,0.2d0,0.4d0], &
            [center,1.0d0,zero,0.0d0,1.2d0,0.0d0,0.0d0,z+0.8d0*center])
        call history%initialize(model, solver%get_ode_results())
        drift = history%constraint_error()
        call check_close("spatial joint drift", maxval(drift,dim=1), &
            [0.0d0,0.0d0], 1.0d-10)
        pose = history%body_position(1)
        radial = [cos(0.8d0), sin(0.8d0), 0.0d0]
        call check_close("spatial precession", pose(3,:3), &
            0.6d0*radial-0.8d0*z, 5.0d-6)
        load = history%joint_reaction(1, 3)
        call check_close("instantaneous spherical reaction", load%force, &
            6.4d0*z-2.4d0*radial, 1.0d-5)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine graph_recovery()
        !! Scramble link IDs and add a disconnected grounded rotor. The
        !! damper spans non-neighboring links, not just the pin graph.
        integer, parameter :: ids(12) = [1,8,2,9,3,10,4,11,5,12,6,7]
        real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
        real(real64), parameter :: y(3) = [0.0d0,1.0d0,0.0d0]
        real(real64), parameter :: times(3) = [0.0d0,0.01d0,0.02d0]
        type(rigid_body) :: bodies(13)
        type(joint) :: edges(13)
        type(force_element) :: damper(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(variational_integrator) :: solver
        type(variational_profile) :: profile
        type(ode_results) :: raw
        real(real64) :: initial(78)
        real(real64), allocatable :: dense(:,:), band(:,:)
        integer :: i, j, prev, status

        initial = 0.0d0
        prev = 0
        do i = 1, size(ids)
            j = ids(i)
            bodies(j)%frames = [rigid_pose(-x),rigid_pose(x),rigid_pose(y)]
            edges(i) = joint(revolute_joint,prev,j,merge(1,2,i==1),1)
            initial(3*j-2) = 2*i-1
            prev = j
        end do
        bodies(13)%frames = [rigid_pose()]
        edges(13) = joint(revolute_joint,0,13)
        damper(1) = force_element(body_a=ids(1),body_b=ids(12), &
            frame_a=3,frame_b=3,law=viscous_damper(damping=4.0d0))
        call assembly%initialize(bodies, edges, [rigid_pose()], -9.81d0*y, &
            damper)
        call model%initialize(assembly)
        ! A small admissible pin error makes the sign of mu observable.
        solver%tolerance = 1.0d-9
        initial(37) = 5.0d-10
        solver%linear_solver = VI_DENSE
        call solver%solve(model, times, initial)
        raw = solver%get_ode_results()
        dense = raw%to_matrix()
        solver%linear_solver = VI_AUTO
        call solver%solve(model, times, initial, profile=profile)
        if (profile%method /= VI_BANDED) error stop "narrow graph"
        if (profile%steps < profile%linear + profile%inertia + &
            profile%constraints + profile%forces + profile%residuals .or. &
            profile%total < profile%steps) error stop "profile overlap"
        raw = solver%get_ode_results()
        band = raw%to_matrix()
        do i = 1, size(times)
            call check_close("graph state and loads", band(i,:), &
                dense(i,:), 1.0d-11)
        end do

        ! A star has a wide front. Reusing the solver must not reuse the
        ! previous ordering even though the matrix dimensions are unchanged.
        do i = 2, 13
            edges(i) = joint(revolute_joint,1,i,2,1)
            initial(3*i-2) = 3.0d0
        end do
        initial(37) = 2.0d0
        call assembly%initialize(bodies, edges, [rigid_pose()], -y)
        call model%initialize(assembly)
        call solver%solve(model, times, initial, profile=profile)
        if (profile%method /= VI_DENSE) error stop "wide graph"

        ! Duplicate rows make the first sample's multiplier solve singular.
        edges(3) = edges(2)
        call assembly%initialize(bodies, edges, [rigid_pose()], -y)
        call model%initialize(assembly)
        solver%linear_solver = VI_BANDED
        call solver%solve(model, times, initial, status)
        raw = solver%get_ode_results()
        if (status /= VI_LOAD_FAILURE .or. raw%count() /= 0) &
            error stop "singular graph recovery"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine failures()
        !! Reject inconsistent input and never publish an unconverged step.
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(rigid_body) :: body(1)
        type(variational_integrator) :: solver
        type(ode_results) :: raw
        real(real64) :: initial(14)
        integer :: status

        call assembly%initialize(body, [joint ::], [rigid_pose ::], zero)
        call model%initialize(assembly)
        initial = [zero,1.0d0,zero,zero,0.0d0,z]
        solver%linear_solver = -1
        call solver%solve(model, [0.0d0,0.1d0], initial, status)
        if (status /= VI_INVALID_INPUT) error stop "invalid factorization"
        solver%linear_solver = VI_BANDED
        solver%max_iterations = 1
        call solver%solve(model, [0.0d0,0.1d0], initial, status)
        raw = solver%get_ode_results()
        if (status /= VI_NO_CONVERGENCE .or. raw%count() /= 1 .or. &
            raw%statistics%failed_steps /= 1) error stop "partial history"
        call solver%solve(model, [0.0d0,0.1d0,0.3d0], initial, status)
        raw = solver%get_ode_results()
        if (status /= VI_INVALID_INPUT .or. raw%count() /= 0) &
            error stop "nonuniform grid or stale history"
        initial(11) = 1.0d0
        call solver%solve(model, [0.0d0,0.1d0], initial, status)
        if (status /= VI_INCONSISTENT_STATE) error stop "nontangent rate"
    end subroutine
end program
