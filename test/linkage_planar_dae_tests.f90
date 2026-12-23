! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_planar_dae_tests
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : ggl_container, bdf, ode_callback_error, ode_results
    use test_support, only : check_close, finish_tests
    implicit none
    type(rigid_body) :: bodies(3)
    type(rigid_pose) :: pose
    type(planar_revolute_joint) :: joints(4)
    type(mechanism) :: assembly
    type(joint) :: edges(4)
    type(rigid_pose) :: ground(2)
    type(planar_mechanism) :: model
    type(planar_mechanism) :: offset_model
    type(planar_mechanism) :: translated_model
    type(ggl_container) :: dae
    type(bdf) :: integrator
    type(ode_callback_error) :: err
    type(ode_results) :: results
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: h = 1.0d-5
    real(real64) :: q(9), v(9), direction(9), state(34), estimate(9)
    real(real64) :: g(8), gp(8), gm(8), gradient(8,9), jp(8,9), jm(8,9)
    real(real64) :: curvature(8), numerical(8), rhs(34), initial_energy
    real(real64) :: q_offset(3), g_offset(2), j_offset(2,3)
    real(real64) :: mass_offset(3,3), force_offset(3)
    real(real64) :: translated_q(6)
    real(real64), allocatable :: solution(:,:)
    integer :: i, status

    pose%position = [1.0d0, 2.0d0, 3.0d0]
    pose%orientation = quaternion(pi / 2.0d0, [0.0d0, 0.0d0, 1.0d0])
    call check_close('spatial body point', &
        pose%point_position([1.0d0, 0.0d0, 2.0d0]), &
        [1.0d0, 3.0d0, 5.0d0])

    bodies(1)%inertia(3,3) = 1.0d0 / 12.0d0
    bodies(2)%inertia(3,3) = 4.0d0 / 12.0d0
    bodies(3)%inertia(3,3) = 1.0d0 / 12.0d0
    joints(1) = planar_revolute_joint(0, 1, &
        [0.0d0, 0.0d0, 0.0d0], [-0.5d0, 0.0d0, 0.0d0])
    joints(2) = planar_revolute_joint(1, 2, &
        [0.5d0, 0.0d0, 0.0d0], [-1.0d0, 0.0d0, 0.0d0])
    joints(3) = planar_revolute_joint(2, 3, &
        [1.0d0, 0.0d0, 0.0d0], [0.5d0, 0.0d0, 0.0d0])
    joints(4) = planar_revolute_joint(3, 0, &
        [-0.5d0, 0.0d0, 0.0d0], [2.0d0, 0.0d0, 0.0d0])
    call model%initialize(bodies, joints, [0.0d0, -9.81d0])
    q = [0.0d0, 0.5d0, pi/2.0d0, 1.0d0, 1.0d0, 0.0d0, &
        2.0d0, 0.5d0, pi/2.0d0]
    v = [-0.1d0, 0.0d0, 0.2d0, -0.2d0, 0.0d0, 0.0d0, &
        -0.1d0, 0.0d0, 0.2d0]
    direction = [0.4d0, 0.3d0, -0.2d0, -0.1d0, 0.2d0, 0.5d0, &
        -0.3d0, 0.7d0, 0.4d0]
    call model%constraints(q, g)
    call model%jacobian(q, gradient)
    call check_close('four-bar closure', g, 0.0d0*g)
    call check_close('four-bar velocity closure', matmul(gradient, v), 0.0d0*g)

    estimate = q
    estimate(3) = estimate(3) + 0.15d0
    call model%solve_configuration(estimate, [1,2,4,5,6,7,8,9], &
        1.0d-12, 30, status)
    if (status /= PLANAR_SOLVE_SUCCESS) &
        error stop 'four-bar configuration solve failed'
    call model%constraints(estimate, g)
    call check_close('solved configuration closure', g, 0.0d0*g, 1.0d-12)
    call check_close('solved configuration geometry', estimate, &
        [-0.5d0*sin(0.15d0), 0.5d0*cos(0.15d0), pi/2.0d0+0.15d0, &
        1.0d0-sin(0.15d0), cos(0.15d0), 0.0d0, &
        2.0d0-0.5d0*sin(0.15d0), 0.5d0*cos(0.15d0), &
        pi/2.0d0+0.15d0], 1.0d-11)
    estimate = q
    estimate(3) = estimate(3) + 0.15d0
    direction = estimate
    call model%solve_configuration(estimate, [1,2,4,5,6,7,8,9], &
        1.0d-15, 1, status)
    if (status /= PLANAR_SOLVE_NO_CONVERGENCE) &
        error stop 'expected configuration nonconvergence'
    call check_close('failed solve retains estimate', estimate, direction)

    ! Check derivatives away from the constraint manifold as used by Newton.
    direction = [0.4d0, 0.3d0, -0.2d0, -0.1d0, 0.2d0, 0.5d0, &
        -0.3d0, 0.7d0, 0.4d0]
    q = q + 0.03d0 * direction
    call model%jacobian(q, gradient)
    do i = 1, 9
        direction = 0.0d0
        direction(i) = 1.0d0
        call model%constraints(q + h*direction, gp)
        call model%constraints(q - h*direction, gm)
        call check_close('constraint Jacobian', gradient(:,i), &
            (gp-gm)/(2.0d0*h), 1.0d-9)
    end do
    direction = [0.4d0, 0.3d0, -0.2d0, -0.1d0, 0.2d0, 0.5d0, &
        -0.3d0, 0.7d0, 0.4d0]
    call model%curvature(q, direction, v, curvature)
    call model%jacobian(q + h*direction, jp)
    call model%jacobian(q - h*direction, jm)
    numerical = matmul((jp-jm)/(2.0d0*h), v)
    call check_close('constraint curvature', curvature, numerical, 1.0d-9)
    q = q - 0.03d0 * direction

    ! Integrate the same loop through the spatial model's planar reduction.
    ground = [rigid_pose(joints(1)%point_a), rigid_pose(joints(4)%point_b)]
    bodies(1)%frames = [rigid_pose(joints(1)%point_b), &
        rigid_pose(joints(2)%point_a)]
    bodies(2)%frames = [rigid_pose(joints(2)%point_b), &
        rigid_pose(joints(3)%point_a)]
    bodies(3)%frames = [rigid_pose(joints(3)%point_b), &
        rigid_pose(joints(4)%point_a)]
    edges(1) = joint(revolute_joint, 0, 1, 1, 1)
    edges(2) = joint(revolute_joint, 1, 2, 2, 1)
    edges(3) = joint(revolute_joint, 2, 3, 2, 1)
    edges(4) = joint(revolute_joint, 3, 0, 2, 2)
    call assembly%initialize(bodies, edges, ground, [0.0d0, -9.81d0, 0.0d0])
    call model%initialize(assembly)
    call configure_planar_dae(model, dae)
    state = 0.0d0
    state(1:9) = q
    state(10:18) = v
    call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
    if (err%error_flag /= 0) error stop 'multiplier initialization failed'
    if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-10, &
        args=model)) error stop 'inconsistent initial state'
    call dae%compute_rhs(0.0d0, state, rhs, args=model, err=err)
    if (err%error_flag /= 0) error stop 'DAE evaluation failed'
    call check_close('initial algebraic residual', rhs(19:34), &
        0.0d0*rhs(19:34), 1.0d-9)
    call check_close('four-bar initial inertial force', rhs(10:18), &
        [0.0d0, -0.02d0, 0.0d0, 0.0d0, -0.04d0, 0.0d0, &
        0.0d0, -0.02d0, 0.0d0], 1.0d-9)
    initial_energy = energy(q, v)
    call integrator%set_absolute_tolerance(1.0d-9)
    call integrator%set_relative_tolerance(1.0d-9)
    call integrator%set_maximum_step_size(0.005d0)
    call integrator%solve(dae, [0.0d0, 0.05d0, 0.1d0], state, &
        args=model, err=err)
    if (err%error_flag /= 0) error stop 'four-bar integration failed'
    solution = integrator%get_solution()
    results = integrator%get_ode_results()
    if (results%count() /= 3 .or. results%statistics%successful_steps < 1) &
        error stop 'missing integration results or statistics'
    if (size(solution,1) /= 3 .or. size(solution,2) /= 35) &
        error stop 'four-bar integration did not return requested states'
    call check_close('integration end time', solution(3,1:1), [0.1d0])
    do i = 1, size(solution,1)
        call model%constraints(solution(i,2:10), g)
        call model%jacobian(solution(i,2:10), gradient)
        call check_close('integrated closure', g, 0.0d0*g, 1.0d-6)
        call check_close('integrated velocity closure', &
            matmul(gradient, solution(i,11:19)), 0.0d0*g, 1.0d-6)
        call check_close('integrated energy', &
            [energy(solution(i,2:10), solution(i,11:19))], &
            [initial_energy], 1.0d-6)
    end do
    bodies(1)%mass = 2.0d0
    bodies(1)%center_of_mass = [1.0d0, 0.0d0, 2.0d0]
    bodies(1)%inertia(3,3) = 3.0d0
    joints(1) = planar_revolute_joint(0, 1, &
        [0.0d0, 0.0d0, 0.0d0], [0.0d0, 0.0d0, 2.0d0])
    call offset_model%initialize(bodies(1:1), joints(1:1), [0.0d0, -9.81d0])
    q_offset = [0.0d0, 1.0d0, pi/2.0d0]
    call offset_model%constraints(q_offset, g_offset)
    call check_close('offset center of mass closure', g_offset, [0.0d0, 0.0d0])
    call offset_model%mass_matrix(mass_offset)
    call offset_model%applied_force(force_offset)
    call check_close('offset body mass matrix', reshape(mass_offset, [9]), &
        [2.0d0, 0.0d0, 0.0d0, 0.0d0, 2.0d0, 0.0d0, &
        0.0d0, 0.0d0, 3.0d0])
    call check_close('offset body gravity', force_offset, &
        [0.0d0, -19.62d0, 0.0d0])
    q_offset(1) = 1.0d16
    call offset_model%jacobian(q_offset, j_offset)
    call check_close('large translation retains angular Jacobian', &
        j_offset(:,3), [-1.0d0, 0.0d0])
    q_offset = [0.0d0, 0.0d0, 0.0d0]
    call offset_model%solve_configuration(q_offset, [2,3], &
        1.0d-12, 10, status)
    if (status /= PLANAR_SOLVE_SINGULAR) &
        error stop 'expected singular configuration Jacobian'
    call check_close('singular solve retains estimate', q_offset, &
        [0.0d0, 0.0d0, 0.0d0])
    bodies(1:2) = rigid_body()
    joints(1) = planar_revolute_joint(1, 2, &
        [0.5d0, 0.0d0, 0.0d0], [-0.5d0, 0.0d0, 0.0d0])
    call translated_model%initialize(bodies(1:2), joints(1:1), &
        [0.0d0, 0.0d0])
    translated_q = [1.0d16, 0.0d0, 0.0d0, 1.0d16, 0.0d0, 0.0d0]
    call translated_model%constraints(translated_q, g_offset)
    call check_close('large translation retains closure offset', &
        g_offset, [1.0d0, 0.0d0])
    call finish_tests()
contains
    function energy(position, velocity) result(e)
        real(real64), intent(in) :: position(9)
        real(real64), intent(in) :: velocity(9)
        real(real64) :: e
        integer :: j, k

        e = 0.0d0
        do j = 1, 3
            k = 3 * (j - 1)
            e = e + 0.5d0 * bodies(j)%mass * &
                sum(velocity(k+1:k+2)**2) + &
                0.5d0 * bodies(j)%inertia(3,3) * velocity(k+3)**2 + &
                9.81d0 * bodies(j)%mass * position(k+2)
        end do
    end function
end program
