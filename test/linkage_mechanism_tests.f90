! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_mechanism_tests
    use iso_fortran_env, only : real64
    use linkage
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: half_pi = acos(0.0d0)
    real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]
    real(real64), parameter :: y(3) = [0.0d0, 1.0d0, 0.0d0]
    real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]
    type(rigid_body) :: bodies(2)
    type(rigid_pose) :: ground(2), pose, back, frame
    type(joint) :: edges(3), edge
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    real(real64) :: residual(6), force(6)
    integer, allocatable, dimension(:) :: cuts
    character(16) :: scenario

    bodies(1)%frames = [rigid_pose(-x), rigid_pose(x)]
    bodies(2)%frames = bodies(1)%frames
    ground(2)%position = 4.0d0*x
    edges(1) = joint(revolute_joint, 0, 1, 1, 1)
    edges(2) = joint(revolute_joint, 1, 2, 2, 1)
    edges(3) = joint(revolute_joint, 2, 0, 2, 2)
    call get_command_argument(1, scenario)
    select case (scenario)
    case ("frame")
        edges(2)%frame_b = 3
    case ("axis")
        ground(1)%orientation = quaternion(half_pi, x)
    case ("inertia")
        bodies(1)%inertia(1,1) = -1.0d0
    end select

    call assembly%initialize(bodies, edges, ground, z - y)
    cuts = assembly%closure_joints()
    if (size(cuts) /= 1) error stop "expected one independent loop"
    if (cuts(1) /= 3) error stop "wrong closure joint"
    if (assembly%constraint_count() /= 15) error stop "wrong spatial rows"

    ! Editing the builder arrays must not mutate an initialized assembly.
    bodies(1)%frames(1)%position = 3.0d0*y
    ground(2)%position = x
    call model%initialize(assembly)
    call model%constraints([1.0d0, 0.0d0, 0.0d0, 3.0d0, 0.0d0, 0.0d0], &
        residual)
    call check_close("projected loop", residual, 0.0d0*residual)
    call model%applied_force(force)
    call check_close("projected gravity", force, [-y, -y])

    ! A shared frame connects the first body to ground and the slider.
    ! Ground rotates the slider's local z axis onto world x.
    ground(1) = rigid_pose(y, quaternion(half_pi, y))
    bodies(1)%frames(1) = rigid_pose()
    bodies(2)%frames(1) = rigid_pose(z, quaternion(half_pi, x))
    edges(1) = joint(fixed_joint, 0, 1)
    edges(2) = joint(prismatic_joint, 1, 2)
    call assembly%initialize(bodies, edges(:2), ground, -y)
    cuts = assembly%closure_joints()
    if (size(cuts) /= 0) error stop "serial chain has a cut"
    pose = assembly%relative_pose(1, [real(real64) ::])
    pose = pose%compose(assembly%relative_pose(2, [2.0d0]))
    frame = assembly%get_frame(2, 1)
    call check_close("slider attachment", pose%point_position(frame%position), &
        y + 2.0d0*x)
    call check_close("slider body orientation", &
        pose%point_position(z+y), y + x)
    back = pose%inverse()
    call check_close("inverse pose", back%point_position(pose%position), &
        0.0d0*x)

    edge = joint(cylindrical_joint, 1, 2)
    pose = edge%motion([half_pi, 2.0d0])
    call check_close("cylindrical", pose%point_position(x), y + 2.0d0*z)
    edge%kind = universal_joint
    pose = edge%motion([half_pi, half_pi])
    call check_close("universal order", pose%point_position(x), y)
    edge%kind = spherical_joint
    pose = edge%motion([half_pi, half_pi, half_pi])
    call check_close("spherical order", pose%point_position(z), x)
    edge%kind = planar_joint
    pose = edge%motion([1.0d0, 2.0d0, half_pi])
    call check_close("planar translation", pose%point_position(x), x + 3.0d0*y)
    edge%kind = revolute_joint
    pose = edge%motion([half_pi])
    call check_close("revolute", pose%point_position(x), y)
    call finish_tests()
end program
