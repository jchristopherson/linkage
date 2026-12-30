! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_robotics_tests
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use linkage
    use linkage_elements, only : element_set
    use test_support, only : check_close, finish_tests
    implicit none
    character(32) :: argument
    type(dh_chain) :: invalid_chain
    type(dh_link) :: invalid_links(1)
    type(rigid_body) :: invalid_bodies(2)
    type(mechanism) :: invalid_assembly
    type(rigid_pose), allocatable :: invalid_poses(:)

    call get_command_argument(1, argument)
    select case (argument)
    case ("kind")
        invalid_links(1)%kind = fixed_joint
        call invalid_chain%initialize(invalid_links)
        error stop "invalid joint kind accepted"
    case ("convention")
        call invalid_chain%initialize(invalid_links, convention=-1)
        error stop "invalid convention accepted"
    case ("coordinates")
        call invalid_chain%initialize(invalid_links)
        invalid_poses = invalid_chain%forward([0.0d0, 0.0d0])
        error stop "invalid coordinate count accepted"
    case ("bodies")
        call invalid_chain%initialize(invalid_links)
        call invalid_chain%build_mechanism(invalid_bodies, &
            [0.0d0,0.0d0,0.0d0], invalid_assembly)
        error stop "invalid body count accepted"
    case ("body_poses")
        call invalid_chain%initialize(invalid_links)
        call invalid_chain%build_mechanism(invalid_bodies(:1), &
            [0.0d0,0.0d0,0.0d0], invalid_assembly, [rigid_pose(),rigid_pose()])
        error stop "invalid body pose count accepted"
    case ("nonfinite")
        invalid_links(1)%a = ieee_value(0.0d0, ieee_quiet_nan)
        call invalid_chain%initialize(invalid_links)
        error stop "nonfinite parameter accepted"
    end select

    call check_planar_forward()
    call check_modified_convention()
    call check_spatial_chain(DH_STANDARD)
    call check_spatial_chain(DH_MODIFIED)
    call check_inverse_kinematics(DH_STANDARD)
    call check_inverse_kinematics(DH_MODIFIED)
    call check_ik_limits()
    call check_ik_special_cases()
    call finish_tests()
contains
    subroutine check_ik_special_cases()
        type(dh_chain) :: chain
        type(dh_link) :: links(4)
        type(rigid_pose) :: target
        type(rigid_pose), allocatable :: poses(:)
        type(ik_result) :: answer
        type(ik_options) :: options
        type(force_element) :: stops(2)
        real(real64) :: pi

        pi = acos(-1.0d0)
        call chain%initialize(links(:1))
        target%orientation = quaternion(pi, [0.0d0,0.0d0,1.0d0])
        answer = solve_ik(chain, target, [0.0d0])
        if (answer%status /= SOLVE_SUCCESS) error stop "half turn IK failed"
        target%orientation = quaternion(-target%orientation%to_array())
        answer = solve_ik(chain, target, [0.0d0])
        if (answer%status /= SOLVE_SUCCESS) error stop "negative half turn IK failed"

        links(:3)%a = 1.0d0
        call chain%initialize(links)
        poses = chain%forward([0.5d0,-0.4d0,0.2d0,0.1d0])
        options%position_only = .true.
        answer = solve_ik(chain, poses(5), [0.1d0,0.0d0,-0.1d0,0.0d0], options)
        if (answer%status /= SOLVE_SUCCESS) error stop "redundant position IK failed"
        stops(1) = force_element(hinge=1, &
            law=compliant_stop(limit=0.1d0, upper=.false.))
        stops(2) = force_element(hinge=1, law=compliant_stop(limit=-0.1d0))
        answer = solve_ik(chain, poses(5), [0.0d0,0.0d0,0.0d0,0.0d0], options, stops)
        if (answer%status /= SOLVE_INVALID_INPUT) error stop "conflicting IK bounds accepted"

        links(1)%a = 1.0d0
        links(2)%a = 0.5d0
        call chain%initialize(links(:2))
        stops(1) = force_element(hinge=1, &
            law=compliant_stop(limit=-1.0d0, stiffness=1000.0d0, upper=.false.))
        stops(2) = force_element(hinge=1, &
            law=compliant_stop(limit=1.0d0, stiffness=1000.0d0))
        poses = chain%forward([0.3d0,-0.5d0])
        answer = solve_ik(chain, poses(3), [0.0d0,0.0d0], options, stops)
        if (answer%status /= SOLVE_SUCCESS) error stop "documented IK example failed"
        stops(1) = force_element(hinge=1, &
            law=compliant_stop(limit=0.3d0, upper=.false.))
        stops(2) = force_element(hinge=1, law=compliant_stop(limit=0.3d0))
        answer = solve_ik(chain, poses(3), [0.3d0,0.0d0], options, stops)
        if (answer%status /= SOLVE_SUCCESS) error stop "fixed joint bound IK failed"
        if (answer%coordinates(1) /= 0.3d0) error stop "fixed joint bound moved"
        stops(1) = force_element(joint_id=1, law=compliant_stop())
        answer = solve_ik(chain, poses(3), [0.0d0,0.0d0], options, stops)
        if (answer%status /= SOLVE_INVALID_INPUT) error stop "wrong stop mount accepted"
    end subroutine

    subroutine check_inverse_kinematics(convention)
        integer, intent(in) :: convention
        type(dh_chain) :: chain
        type(dh_link) :: links(3)
        type(rigid_pose) :: base, tool, target
        type(rigid_pose), allocatable :: poses(:)
        type(ik_result) :: answer, negative
        type(ik_options) :: options
        real(real64) :: q(3)

        links(1) = dh_link(0.7d0, 0.4d0, 0.3d0, -0.2d0, revolute_joint)
        links(2) = dh_link(-0.2d0, -0.6d0, 0.5d0, 0.3d0, prismatic_joint)
        links(3) = dh_link(0.4d0, 0.2d0, -0.1d0, 0.15d0, revolute_joint)
        base = rigid_pose([0.4d0,-0.5d0,0.6d0], quaternion(0.3d0,[0.0d0,1.0d0,0.0d0]))
        tool = rigid_pose([0.1d0,0.2d0,-0.3d0], quaternion(-0.25d0,[1.0d0,0.0d0,0.0d0]))
        q = [0.35d0, -0.12d0, -0.4d0]
        call chain%initialize(links, base, tool, convention)
        poses = chain%forward(q)
        target = poses(4)
        answer = solve_ik(chain, target, [0.1d0, 0.0d0, -0.1d0])
        if (answer%status /= SOLVE_SUCCESS) error stop "full pose IK failed"
        if (answer%position_error > 1.0d-8 .or. answer%orientation_error > 1.0d-8) &
            error stop "full pose IK tolerance"
        target%orientation = quaternion(-target%orientation%to_array())
        negative = solve_ik(chain, target, [0.1d0, 0.0d0, -0.1d0])
        if (negative%status /= SOLVE_SUCCESS) error stop "quaternion sign IK failed"
        call check_close("quaternion sign IK", answer%coordinates, negative%coordinates)
        options%position_only = .true.
        answer = solve_ik(chain, target, [0.1d0, 0.0d0, -0.1d0], options)
        if (answer%status /= SOLVE_SUCCESS) error stop "position IK failed"
        target%position = [100.0d0, 100.0d0, 100.0d0]
        answer = solve_ik(chain, target, q, options)
        if (answer%status == SOLVE_SUCCESS) error stop "unreachable IK succeeded"
    end subroutine

    subroutine check_ik_limits()
        type(dh_chain) :: chain
        type(dh_link) :: links(2)
        type(rigid_pose) :: target
        type(rigid_pose), allocatable :: poses(:)
        type(ik_result) :: answer
        type(ik_options) :: options
        type(force_element) :: stops(3)

        links(1)%a = 1.0d0
        links(2)%a = 1.0d0
        call chain%initialize(links)
        poses = chain%forward([0.7d0,-0.4d0])
        target = poses(3)
        stops(1) = force_element(hinge=1, &
            law=compliant_stop(limit=0.4d0, stiffness=10.0d0))
        stops(2) = force_element(hinge=1, &
            law=compliant_stop(limit=-0.5d0, stiffness=10.0d0, upper=.false.))
        stops(3) = force_element(hinge=2, law=linear_spring(stiffness=1.0d0))
        answer = solve_ik(chain, target, [0.5d0,0.0d0], elements=stops)
        if (answer%status /= SOLVE_INVALID_INPUT .or. allocated(answer%coordinates)) &
            error stop "invalid IK seed accepted"
        answer = solve_ik(chain, target, [0.0d0,0.0d0], elements=stops)
        if (answer%status == SOLVE_SUCCESS) error stop "IK violated stop"
        if (answer%coordinates(1) > 0.4d0 .or. answer%coordinates(1) < -0.5d0) &
            error stop "IK iterate outside stop"
        poses = chain%forward([0.3d0,-0.4d0])
        answer = solve_ik(chain, poses(3), [0.4d0,0.0d0], elements=stops)
        if (answer%status /= SOLVE_SUCCESS) error stop "bounded IK failed"

        links(2)%kind = prismatic_joint
        call chain%initialize(links)
        stops(1) = force_element(joint_id=2, law=compliant_stop(limit=0.2d0, stiffness=5.0d0))
        stops(2) = force_element(joint_id=2, &
            law=compliant_stop(limit=-0.1d0, stiffness=5.0d0, upper=.false.))
        poses = chain%forward([0.2d0,0.15d0])
        answer = solve_ik(chain, poses(3), [0.0d0,0.0d0], elements=stops)
        if (answer%status /= SOLVE_SUCCESS) error stop "prismatic bounded IK failed"
        if (answer%coordinates(2) > 0.2d0) error stop "prismatic limit violated"
        options%position_only = .true.
        answer = solve_ik(chain, poses(3), [0.0d0,0.0d0], options, stops)
        if (answer%status /= SOLVE_SUCCESS) error stop "position bounded IK failed"
    end subroutine

    subroutine check_planar_forward()
        type(dh_chain) :: chain
        type(dh_link) :: links(2)
        type(rigid_pose), allocatable :: poses(:)
        real(real64) :: q(2), angle

        links(1)%a = 1.2d0
        links(2)%a = 0.7d0
        links(1)%theta = 0.2d0
        q = [0.4d0, -0.5d0]
        call chain%initialize(links, tool=rigid_pose([0.3d0,0.0d0,0.0d0]))
        poses = chain%forward(q)
        if (size(poses) /= 3) error stop "incorrect DH pose count"
        angle = q(1) + links(1)%theta
        call check_close("planar first link", poses(1)%position, &
            [1.2d0*cos(angle), 1.2d0*sin(angle), 0.0d0])
        call check_close("planar tool", poses(3)%position, &
            [1.2d0*cos(angle) + cos(angle+q(2)), &
             1.2d0*sin(angle) + sin(angle+q(2)), 0.0d0])
        call chain%initialize(links)
        poses = chain%forward(q)
        call check_close("reinitialization resets tool", poses(3)%position, &
            poses(2)%position)
    end subroutine

    subroutine check_modified_convention()
        type(dh_chain) :: chain
        type(dh_link) :: links(1)
        type(rigid_body) :: bodies(1)
        type(mechanism) :: assembly
        type(rigid_pose), allocatable :: poses(:)
        type(rigid_pose) :: pose
        real(real64) :: q(1)

        links(1)%a = 1.2d0
        q = [acos(-1.0d0)/2]
        call chain%initialize(links, convention=DH_MODIFIED)
        poses = chain%forward(q)
        call check_close("modified one-link position", poses(1)%position, &
            [1.2d0, 0.0d0, 0.0d0])
        call chain%build_mechanism(bodies, [0.0d0,0.0d0,0.0d0], assembly)
        pose = assembly%relative_pose(1, q)
        call check_pose("modified one-link mechanism", pose, poses(1))

        call chain%initialize(links)
        poses = chain%forward(q)
        call check_close("reinitialization defaults to standard", poses(1)%position, &
            [0.0d0, 1.2d0, 0.0d0])
    end subroutine

    subroutine check_spatial_chain(convention)
        integer, intent(in) :: convention
        type(dh_chain) :: chain
        type(dh_link) :: links(3)
        type(rigid_body) :: bodies(3), built_body
        type(rigid_pose) :: base, tool, offsets(3), pose, expected
        type(quaternion) :: orientation
        type(rigid_pose), allocatable :: poses(:), plus(:), minus(:)
        type(mechanism) :: assembly, default_assembly
        type(element_set) :: compiled_elements
        type(spatial_mechanism) :: model
        type(linkage_newton_solver) :: solver
        type(linkage_results) :: history
        type(linkage_solve_status) :: result
        type(force_element) :: elements(1)
        type(motion_constraint) :: motions(1)
        type(joint) :: edge
        real(real64) :: coordinates(3), speeds(3), held(3), matrix(4,4), step(4,4)
        real(real64) :: expected_position(3), expected_rotation(3,3)
        real(real64) :: plus_state(7), minus_state(7), reference(4)
        real(real64), parameter :: h = 1.0d-6
        real(real64), allocatable :: state(:), velocity(:), constraints(:), drift(:,:)
        real(real64), allocatable :: effort(:), reaction(:,:)
        integer :: i, j, status, expected_size, ground_frame, parent_frame

        links(1) = dh_link(0.7d0, 0.4d0, 0.3d0, -0.2d0, revolute_joint)
        links(2) = dh_link(-0.2d0, -0.6d0, 0.5d0, 0.3d0, prismatic_joint)
        links(3) = dh_link(0.4d0, 0.2d0, -0.1d0, 0.15d0, revolute_joint)
        coordinates = [0.35d0, -0.12d0, -0.4d0]
        speeds = [0.2d0, -0.1d0, 0.15d0]
        base = rigid_pose([0.4d0,-0.5d0,0.6d0], &
            quaternion(0.3d0,[0.0d0,1.0d0,0.0d0]))
        tool = rigid_pose([0.1d0,0.2d0,-0.3d0], &
            quaternion(-0.25d0,[1.0d0,0.0d0,0.0d0]))
        offsets(1) = rigid_pose([0.2d0,-0.1d0,0.3d0], &
            quaternion(0.2d0,[1.0d0,0.0d0,0.0d0]))
        offsets(2) = rigid_pose([-0.1d0,0.3d0,0.2d0], &
            quaternion(-0.3d0,[0.0d0,1.0d0,0.0d0]))
        offsets(3) = rigid_pose([0.3d0,0.1d0,-0.2d0], &
            quaternion(0.4d0,[0.0d0,0.0d0,1.0d0]))
        bodies(1)%frames = [rigid_pose([0.1d0,0.2d0,0.3d0])]
        bodies(2)%center_of_mass = [0.1d0,-0.2d0,0.3d0]
        elements(1) = force_element(hinge=1, &
            law=linear_spring(stiffness=0.5d0))
        call chain%initialize(links, base, tool, convention)
        poses = chain%forward(coordinates)

        matrix = pose_matrix(base)
        do i = 1, 3
            step = dh_matrix(links(i), coordinates(i), convention)
            matrix = matmul(matrix, step)
            expected_position = matrix(1:3,4)
            expected_rotation = matrix(1:3,1:3)
            call check_close("spatial DH position", poses(i)%position, expected_position)
            call check_close("spatial DH orientation", &
                reshape(poses(i)%orientation%to_matrix(),[9]), &
                reshape(expected_rotation,[9]))
        end do
        matrix = matmul(matrix, pose_matrix(tool))
        call check_close("tool position", poses(4)%position, matrix(1:3,4))
        call check_close("tool orientation", reshape(poses(4)%orientation%to_matrix(),[9]), &
            reshape(matrix(1:3,1:3),[9]))

        call chain%build_mechanism(bodies, [0.0d0,-9.81d0,0.0d0], &
            assembly, offsets, elements)
        built_body = assembly%get_body(1)
        expected_size = 3
        ground_frame = 1
        parent_frame = 3
        if (convention == DH_MODIFIED) then
            expected_size = 4
            ground_frame = 2
            parent_frame = 4
        end if
        if (size(built_body%frames) /= expected_size) &
            error stop "existing frame not preserved"
        call check_close("existing attachment", built_body%frames(1)%position, &
            bodies(1)%frames(1)%position)
        expected = offsets(1)%inverse()
        call check_pose("preserved DH attachment", built_body%frames(3), expected)
        expected = assembly%get_frame(0, 1)
        call check_pose("preserved ground attachment", expected, base)
        edge = assembly%get_joint(1)
        if (edge%frame_b /= 2) error stop "incoming attachment index"
        if (edge%frame_a /= ground_frame) error stop "ground joint attachment index"
        edge = assembly%get_joint(2)
        if (edge%frame_a /= parent_frame .or. edge%frame_b /= 1) &
            error stop "outgoing attachment index"
        pose = rigid_pose()
        do i = 1, 3
            expected = assembly%relative_pose(i, coordinates(i:i))
            pose = pose%compose(expected)
            expected = poses(i)%compose(offsets(i))
            call check_pose("body-frame mapping", pose, expected)
        end do

        call chain%build_mechanism(bodies, [0.0d0,0.0d0,0.0d0], default_assembly)
        pose = rigid_pose()
        do i = 1, 3
            expected = default_assembly%relative_pose(i, coordinates(i:i))
            pose = pose%compose(expected)
            call check_pose("default body frame", pose, poses(i))
        end do
        motions(1)%hinge = 1
        motions(1)%profile => hold
        call chain%build_mechanism(bodies, [0.0d0,0.0d0,0.0d0], &
            default_assembly, elements=elements, motions=motions)
        compiled_elements = default_assembly%get_elements()
        if (compiled_elements%element_count() /= 2 .or. &
            compiled_elements%motion_count() /= 1) &
            error stop "DH loads or motion not forwarded"
        held = [0.0d0, coordinates(2:3)]
        call solver%assemble(default_assembly, model, held, [2,3], &
            held(2:3), speeds(2:3), state, velocity, status)
        if (status /= SOLVE_SUCCESS) error stop "DH driven assembly failed"
        call solve_linkage(model, [0.0d0,0.001d0,0.002d0], &
            state, velocity, history, result)
        if (result%code /= SOLVE_SUCCESS) error stop "DH driven solve failed"
        effort = history%joint_angle(1)
        call check_close("DH prescribed hinge", effort, 0.0d0*effort, 1.0d-7)

        call solver%assemble(assembly, model, coordinates, [1,2,3], &
            coordinates, speeds, state, velocity, status)
        if (status /= SOLVE_SUCCESS) error stop "DH spatial assembly failed"
        plus = chain%forward(coordinates + h*speeds)
        minus = chain%forward(coordinates - h*speeds)
        do i = 1, 3
            expected = poses(i)%compose(offsets(i))
            j = 7*i-6
            call check_close("assembled center of mass", state(j:j+2), &
                expected%point_position(bodies(i)%center_of_mass), 1.0d-9)
            orientation = quaternion(state(j+3:j+6))
            call check_close("assembled orientation", &
                reshape(orientation%to_matrix(),[9]), &
                reshape(expected%orientation%to_matrix(),[9]), 1.0d-9)
            pose = plus(i)%compose(offsets(i))
            plus_state = [pose%point_position(bodies(i)%center_of_mass), &
                pose%orientation%to_array()]
            pose = minus(i)%compose(offsets(i))
            minus_state = [pose%point_position(bodies(i)%center_of_mass), &
                pose%orientation%to_array()]
            reference = state(j+3:j+6)
            if (dot_product(plus_state(4:7),reference) < 0.0d0) &
                plus_state(4:7) = -plus_state(4:7)
            if (dot_product(minus_state(4:7),reference) < 0.0d0) &
                minus_state(4:7) = -minus_state(4:7)
            call check_close("assembled velocity", velocity(j:j+6), &
                (plus_state-minus_state)/(2*h), 2.0d-8)
        end do
        allocate(constraints(model%constraint_count()))
        call model%constraints(state, constraints)
        call check_close("assembled constraints", constraints, &
            0.0d0*constraints, 1.0d-9)
        call solve_linkage(model, [0.0d0,0.001d0,0.002d0], &
            state, velocity, history, result)
        if (result%code /= SOLVE_SUCCESS) error stop "DH dynamics solve failed"
        if (history%count() /= 3) error stop "DH dynamics history incomplete"
        drift = history%constraint_error()
        if (maxval(drift) > 1.0d-6) error stop "DH dynamics constraint drift"
        effort = history%element_effort(1)
        reaction = history%joint_force_history(1)
        call check_close("DH spring effort", effort(1:1), &
            [-0.5d0*coordinates(1)], 1.0d-8)
        if (.not.all(ieee_is_finite(reaction))) error stop "DH reaction not finite"
    end subroutine

    function hold(t) result(target)
        real(real64), intent(in) :: t
        real(real64) :: target(3)
        target = [0.0d0*t,0.0d0,0.0d0]
    end function

    subroutine check_pose(name, actual, expected)
        character(*), intent(in) :: name
        type(rigid_pose), intent(in) :: actual, expected
        call check_close(name//" position", actual%position, expected%position)
        call check_close(name//" orientation", &
            reshape(actual%orientation%to_matrix(),[9]), &
            reshape(expected%orientation%to_matrix(),[9]))
    end subroutine

    function pose_matrix(pose) result(matrix)
        type(rigid_pose), intent(in) :: pose
        real(real64) :: matrix(4,4)
        matrix = 0.0d0
        matrix(1:3,1:3) = pose%orientation%to_matrix()
        matrix(1:3,4) = pose%position
        matrix(4,4) = 1.0d0
    end function

    function dh_matrix(link, q, convention) result(matrix)
        type(dh_link), intent(in) :: link
        real(real64), intent(in) :: q
        integer, intent(in) :: convention
        real(real64) :: matrix(4,4), theta, d, ct, st, ca, sa
        theta = link%theta
        d = link%d
        if (link%kind == revolute_joint) theta = theta + q
        if (link%kind == prismatic_joint) d = d + q
        ct = cos(theta)
        st = sin(theta)
        ca = cos(link%alpha)
        sa = sin(link%alpha)
        if (convention == DH_STANDARD) then
            matrix(1,:) = [ct,-st*ca,st*sa,link%a*ct]
            matrix(2,:) = [st,ct*ca,-ct*sa,link%a*st]
            matrix(3,:) = [0.0d0,sa,ca,d]
        else
            matrix(1,:) = [ct,-st,0.0d0,link%a]
            matrix(2,:) = [ca*st,ca*ct,-sa,-d*sa]
            matrix(3,:) = [sa*st,sa*ct,ca,d*ca]
        end if
        matrix(4,:) = [0.0d0,0.0d0,0.0d0,1.0d0]
    end function
end program
