! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_planar_dae_tests
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : ggl_container, bdf, ode_callback_error, ode_results, &
        ode_results_statistics
    use test_support, only : check_close, finish_tests
    implicit none
    type(rigid_body) :: bodies(3)
    type(rigid_body) :: translated_bodies(2)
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
    type(variational_integrator) :: vi
    type(linkage_newton_solver) :: configuration
    type(ode_callback_error) :: err
    type(ode_results) :: results
    type(linkage_results) :: history
    type(ode_results_statistics) :: info
    type(joint_reaction) :: left, right
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: h = 1.0d-5
    real(real64) :: q(9), v(9), direction(9), state(34), estimate(9)
    real(real64) :: g(8), gp(8), gm(8), gradient(8,9), jp(8,9), jm(8,9)
    real(real64) :: curvature(8), numerical(8), rhs(34), initial_energy
    real(real64) :: q_offset(3), g_offset(2), j_offset(2,3)
    real(real64) :: mass_offset(3,3), force_offset(3)
    real(real64) :: translated_q(6)
    real(real64), allocatable :: solution(:,:)
    real(real64), allocatable, dimension(:,:) :: acc, drift
    integer :: i, status
    character(16) :: scenario

    call get_command_argument(1, scenario)
    call check_pendulum_loads()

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
    configuration%tolerance = 1.0d-12
    call configuration%solve(model, estimate, [1,2,4,5,6,7,8,9], status)
    if (status /= SOLVE_SUCCESS) &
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
    configuration%tolerance = 1.0d-15
    configuration%max_iterations = 1
    call configuration%solve(model, estimate, [1,2,4,5,6,7,8,9], status)
    if (status /= SOLVE_NO_CONVERGENCE) &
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
    call history%initialize(model, results)
    call results%clear_all()
    info = history%statistics()
    if (info%successful_steps < 1) error stop "missing solver statistics"
    call check_close("stored times", history%time(), solution(:,1))
    acc = history%body_acceleration(2)
    call check_close("centripetal acceleration", acc(1,:), &
        [0.0d0, -0.04d0, 0.0d0], 1.0d-9)
    drift = history%constraint_error()
    call check_close("position and velocity drift", maxval(drift, dim=1), &
        [0.0d0, 0.0d0], 1.0d-6)
    call check_close("mechanical energy", history%kinetic_energy() + &
        history%potential_energy(), [initial_energy, initial_energy, &
        initial_energy], 1.0d-6)
    do i = 1, size(solution,1)
        ! The coupler is joint 2's B side and joint 3's A side.
        left = history%joint_reaction(2, i, about_com=.true.)
        right = history%joint_reaction(3, i, on_a=.true., about_com=.true.)
        call check_close("coupler force balance", left%force + right%force, &
            [acc(i,1), acc(i,2) + 9.81d0, 0.0d0])
        call check_close("coupler moment balance", left%moment + right%moment, &
            [0.0d0, 0.0d0, bodies(2)%inertia(3,3)*acc(i,3)])
        call model%constraints(solution(i,2:10), g)
        call model%jacobian(solution(i,2:10), gradient)
        call check_close('integrated closure', g, 0.0d0*g, 1.0d-6)
        call check_close('integrated velocity closure', &
            matmul(gradient, solution(i,11:19)), 0.0d0*g, 1.0d-6)
        call check_close('integrated energy', &
            [energy(solution(i,2:10), solution(i,11:19))], &
            [initial_energy], 1.0d-6)
    end do
    ! Compare the closed loop against the BDF solution at identical times.
    ! The variational solver reconstructs loads, not just the trajectory.
    vi%substeps = 50
    vi%linear_solver = VI_BANDED
    call vi%solve(model, solution(:,1), solution(1,2:), status)
    if (status /= VI_SUCCESS) error stop "variational loop failure"
    results = vi%get_ode_results()
    call history%initialize(model, results)
    drift = history%constraint_error()
    call check_close("variational loop drift", maxval(drift,dim=1), &
        [0.0d0,0.0d0], 1.0d-10)
    do i = 1, 3
        call check_close("four-bar motion and force multipliers", &
            results%selected_state(i), solution(i,2:), 1.0d-5)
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
    configuration%tolerance = 1.0d-12
    configuration%max_iterations = 10
    call configuration%solve(offset_model, q_offset, [2,3], status)
    if (status /= SOLVE_SINGULAR) &
        error stop 'expected singular configuration Jacobian'
    call check_close('singular solve retains estimate', q_offset, &
        [0.0d0, 0.0d0, 0.0d0])
    joints(1) = planar_revolute_joint(1, 2, &
        [0.5d0, 0.0d0, 0.0d0], [-0.5d0, 0.0d0, 0.0d0])
    call translated_model%initialize(translated_bodies, joints(1:1), &
        [0.0d0, 0.0d0])
    translated_q = [1.0d16, 0.0d0, 0.0d0, 1.0d16, 0.0d0, 0.0d0]
    call translated_model%constraints(translated_q, g_offset)
    call check_close('large translation retains closure offset', &
        g_offset, [1.0d0, 0.0d0])
    call check_sparse_bdf()
    call finish_tests()
contains
! ------------------------------------------------------------------------------
    subroutine check_sparse_bdf()
        !! A position-only spring crosses several pins. Its contribution to
        !! neighboring acceleration rows must survive column coloring.
        use linalg, only : csr_matrix, csr_to_dense
        integer, parameter :: nb = 12, total = 10*nb
        real(real64), parameter :: x(3) = [0.5d0,0.0d0,0.0d0]
        real(real64), parameter :: grid(3) = [0.0d0,0.01d0,0.02d0]
        type(rigid_body) :: links(nb)
        type(joint) :: pins(nb)
        type(force_element) :: spring(1)
        type(mechanism) :: mechanism_data
        type(planar_mechanism) :: chain
        type(sparse_linkage_dae) :: sparse
        type(ggl_container) :: dense
        type(bdf) :: custom, reference
        type(csr_matrix) :: jac
        real(real64) :: initial(total),trial(total),plus(total),minus(total)
        real(real64), allocatable :: matrix(:,:),actual(:,:),expected(:,:)
        integer :: j

        initial = 0.0d0
        do j = 1,nb
            links(j)%frames = [rigid_pose(-x),rigid_pose(x)]
            pins(j) = joint(revolute_joint,j-1,j,merge(1,2,j==1),1)
            initial(3*j-2) = j-0.5d0
        end do
        spring(1) = force_element(body_a=1,body_b=7,frame_a=1,frame_b=2, &
            law=linear_spring(stiffness=2.0d0,rest=6.0d0))
        call mechanism_data%initialize(links,pins,[rigid_pose()], &
            [0.0d0,-9.81d0,0.0d0],spring)
        call chain%initialize(mechanism_data)
        call configure_planar_dae(chain,dense)
        call configure_sparse_bdf(chain,sparse,custom)
        if (.not.custom%has_custom_sparse_solver()) error stop "missing LU"
        call sparse%initialize_multipliers(0.0d0,initial,args=chain,err=err)
        if (err%error_flag /= 0) error stop "chain initialization"

        ! Move off the straight pose and exercise nonzero lambda and mu.
        trial = initial+[(0.1d0*sin(real(j,real64)),j=1,total)]
        call sparse%compute_sparse_jacobian(0.0d0,trial,jac,args=chain,err=err)
        if (err%error_flag /= 0) error stop "colored Jacobian"
        matrix = csr_to_dense(jac)
        do j = 1,total
            trial(j) = trial(j)+h
            call dense%compute_rhs(0.0d0,trial,plus,args=chain,err=err)
            if (err%error_flag /= 0) error stop "positive perturbation"
            trial(j) = trial(j)-2*h
            call dense%compute_rhs(0.0d0,trial,minus,args=chain,err=err)
            if (err%error_flag /= 0) error stop "negative perturbation"
            trial(j) = trial(j)+h
            call check_close("full GGL column",matrix(:,j), &
                (plus-minus)/(2*h),1.0d-7)
        end do
        call reference%solve(dense,grid,initial,args=chain,err=err)
        if (err%error_flag /= 0) error stop "dense chain"
        call custom%solve(sparse,grid,initial,args=chain,err=err)
        if (err%error_flag /= 0) error stop "sparse chain"
        actual = custom%get_solution()
        expected = reference%get_solution()
        if (size(actual,1) /= size(grid)) error stop "sparse chain samples"
        do j = 1,size(grid)
            call check_close("chain BDF",actual(j,:),expected(j,:),1.0d-6)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_pendulum_loads()
        !! A horizontal pendulum has mass 2, radius 1 and central inertia 3.
        !! With gravity 10 and speed 2, alpha = -20/(3+2) and ax = -4.
        type(rigid_body) :: link(1)
        type(rigid_pose) :: pivot(1)
        type(mechanism) :: pendulum
        type(planar_mechanism) :: planar
        type(ggl_container) :: system
        type(ode_results) :: raw
        type(linkage_results) :: output
        type(joint_reaction) :: load
        real(real64) :: initial(10), values(1,3)

        link(1)%mass = 2.0d0
        link(1)%inertia(3,3) = 3.0d0
        link(1)%center_of_mass = [0.0d0, -0.5d0, 0.0d0]
        pivot(1)%orientation = quaternion(pi/2.0d0, [0.0d0, 0.0d0, 1.0d0])
        link(1)%frames = pivot
        link(1)%frames(1)%position(2) = 0.5d0
        call pendulum%initialize( &
            link, &
            [joint(revolute_joint, 0, 1)], &
            pivot, &
            [0.0d0, -10.0d0, 0.0d0] &
        )
        call planar%initialize(pendulum)
        call configure_planar_dae(planar, system)
        initial = 0.0d0
        initial(:6) = [1.0d0, 0.0d0, pi/2.0d0, 0.0d0, 2.0d0, 2.0d0]
        call system%initialize_multipliers(0.0d0, initial, args=planar)
        if (scenario == "layout") then
            call raw%push(0.0d0, initial(:8))
            call output%initialize(planar, raw)
            error stop "accepted truncated results"
        end if
        call raw%push(0.0d0, initial)
        call output%initialize(planar, raw)
        if (scenario == "ground") then
            load = output%joint_reaction(1, 1, on_a=.true., about_com=.true.)
            error stop "accepted ground mass center"
        end if
        load = output%joint_reaction(1, 1)
        call check_close("pin reaction", load%force, [-8.0d0, 12.0d0, 0.0d0])
        call check_close("free pin couple", load%moment, [0.0d0, 0.0d0, 0.0d0])
        values = output%joint_force_history(1, on_a=.true.)
        call check_close("ground reaction", values(1,:), -load%force)
        values = output%joint_force_history(1, local=.true.)
        call check_close("moving axes", values(1,:), [8.0d0, -12.0d0, 0.0d0])
        load = output%joint_reaction(1, 1, on_a=.true., local=.true.)
        call check_close("ground axes", load%force, [-12.0d0, -8.0d0, 0.0d0])
        values = output%joint_moment_history(1, about_com=.true.)
        call check_close("offset pin", values(1,:), [0.0d0, 0.0d0, -12.0d0])
        values = output%body_position(1)
        call check_close("mass center", values(1,:), initial(1:3))
        values = output%body_velocity(1)
        call check_close("velocity", values(1,:), initial(4:6))
        values = output%body_acceleration(1)
        call check_close("acceleration", values(1,:), [-4.0d0,-4.0d0,-4.0d0])
        call check_close("joint rotation", output%joint_angle(1), [pi/2.0d0])

        ! Legacy models default to body-aligned frames. Reversing the joint
        ! makes B ground; its force changes sign and its axes stay fixed.
        call planar%initialize( &
            link, &
            [planar_revolute_joint(1, 0, link(1)%frames(1)%position)], &
            [0.0d0, -10.0d0] &
        )
        call configure_planar_dae(planar, system)
        call system%initialize_multipliers(0.0d0, initial, args=planar)
        call raw%clear_all()
        call raw%push(0.0d0, initial)
        call output%initialize(planar, raw)
        load = output%joint_reaction(1, 1, local=.true.)
        call check_close("reversed pin", load%force, [8.0d0, -12.0d0, 0.0d0])
        load = output%joint_reaction(1, 1, on_a=.true., about_com=.true.)
        call check_close("side A offset", load%moment, [0.0d0, 0.0d0, -12.0d0])
    end subroutine

! ------------------------------------------------------------------------------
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
