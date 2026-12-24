! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_simple_tests
    use iso_fortran_env, only : real64
    use linkage
    use test_support, only : check_close, finish_tests
    implicit none
    type(rigid_body) :: bodies(3)
    type(rigid_pose) :: ground(2)
    type(joint) :: pins(4)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(linkage_results) :: history
    type(linkage_solve_status) :: result
    real(real64), allocatable :: q(:), v(:)
    real(real64) :: guess(4), g(8), jac(8,9), t(3)
    real(real64), parameter :: pi = acos(-1.0d0)
    integer :: status

    ! A grounded tree uses joint angles directly, including a reversed edge.
    bodies(1)%frames = [rigid_pose([-0.5d0,0.0d0,0.0d0])]
    pins(1) = joint(revolute_joint, 1, 0)
    call assembly%initialize(bodies(:1), pins(:1), [rigid_pose()], &
        [0.0d0,0.0d0,0.0d0])
    call initialize_planar_state(assembly, model, [-0.5d0], [1], &
        [-0.5d0], [-0.3d0], q, v, status)
    if (status /= INITIAL_SUCCESS) error stop "tree initialization"
    call check_close("tree position", q, &
        [0.5d0*cos(0.5d0),0.5d0*sin(0.5d0),0.5d0], 1.0d-10)
    call check_close("tree velocity", v, &
        [-0.15d0*sin(0.5d0),0.15d0*cos(0.5d0),0.3d0], 1.0d-10)
    t = [0.0d0,0.05d0,0.1d0]
    call solve_linkage(model, t, q, v, history, result)
    if (result%code /= SOLVE_SUCCESS) error stop "simple BDF"
    call check_close("simple BDF times", history%time(), t)
    call check_close("simple BDF joint angle", history%joint_angle(1), &
        [-0.5d0,-0.515d0,-0.53d0], 1.0d-5)
    call solve_linkage(model, t([1,3]), q, v, history, result)
    if (result%code /= SOLVE_SUCCESS) error stop "two-point BDF"
    call check_close("two-point times", history%time(), t([1,3]), 1.0d-12)
    call solve_linkage(model, t, q, v, history, result, &
        method=LINKAGE_METHOD_VARIATIONAL, substeps=2)
    if (result%code /= SOLVE_SUCCESS) error stop "simple variational"
    call check_close("variational times", history%time(), t)
    call solve_linkage(model, [0.0d0,0.05d0,0.11d0], q, v, history, &
        result, method=LINKAGE_METHOD_VARIATIONAL)
    if (result%code /= SOLVE_INVALID_INPUT .or. history%count() /= 0) &
        error stop "nonuniform variational grid"
    call solve_linkage(model, t, q, v+1.0d0, history, result)
    if (result%code /= SOLVE_INCONSISTENT .or. history%count() /= 0) &
        error stop "inconsistent state not reported"
    call solve_linkage(model, [0.0d0,0.0d0], q, v, history, result)
    if (result%code /= SOLVE_INVALID_INPUT) error stop "invalid grid"

    ! Four-bar branch and nonzero speed, both expressed at joint 1.
    bodies(1)%frames = [rigid_pose([-0.5d0,0.0d0,0.0d0]), &
        rigid_pose([0.5d0,0.0d0,0.0d0])]
    bodies(2)%frames = [rigid_pose([-1.5d0,0.0d0,0.0d0]), &
        rigid_pose([1.5d0,0.0d0,0.0d0])]
    bodies(3)%frames = bodies(2)%frames
    ground(2)%position = [4.0d0,0.0d0,0.0d0]
    pins(1) = joint(revolute_joint,0,1,1,1)
    pins(2) = joint(revolute_joint,1,2,2,1)
    pins(3) = joint(revolute_joint,2,3,2,2)
    pins(4) = joint(revolute_joint,3,0,1,2)
    call assembly%initialize(bodies, pins, ground, [0.0d0,0.0d0,0.0d0])
    guess = [0.0d0,pi/3,pi/3,-2*pi/3]
    call initialize_planar_state(assembly, model, guess, [1], [0.1d0], &
        [0.2d0], q, v, status)
    if (status /= INITIAL_SUCCESS) error stop "loop initialization"
    call model%constraints(q, g)
    call model%jacobian(q, jac)
    call check_close("loop closure", g, 0.0d0*g, 1.0d-10)
    call check_close("loop velocity", matmul(jac,v), 0.0d0*g, 1.0d-10)
    call check_close("input angle and speed", [q(3),v(3)], &
        [0.1d0,0.2d0], 1.0d-10)
    if (q(5) <= 0.0d0) error stop "wrong assembly branch"
    call initialize_planar_state(assembly, model, -guess, [1], [0.1d0], &
        [0.2d0], q, v, status)
    if (status /= INITIAL_SUCCESS) error stop "opposite branch initialization"
    if (q(5) >= 0.0d0) error stop "opposite assembly branch"
    call initialize_planar_state(assembly, model, guess, [1,1], &
        [0.0d0,0.0d0], [0.0d0,0.0d0], q, v, status)
    if (status /= INITIAL_INVALID_INPUT .or. allocated(q) .or. allocated(v)) &
        error stop "invalid joint selection"
    call check_driven()
    call check_spatial()
    call check_singular()
    call check_readme_rotor()
    call check_watt()
    call check_frame_conventions()
    call check_planar_floating()
    call check_planar_floating_loop()
    call finish_tests()
contains
    subroutine check_planar_floating_loop()
        type(rigid_body) :: bars(4)
        type(joint) :: edges(4)
        type(mechanism) :: linkage_assembly
        type(planar_mechanism) :: linkage_model
        type(floating_base_state) :: base(1)
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64) :: residual(8), gradient(8,12), guesses(4)
        real(real64), allocatable :: position(:), velocity(:)
        integer :: state

        bars(1)%frames = [rigid_pose(),rigid_pose([4.0d0,0.0d0,0.0d0])]
        bars(2)%frames = [rigid_pose([-0.5d0,0.0d0,0.0d0]), &
            rigid_pose([0.5d0,0.0d0,0.0d0])]
        bars(3)%frames = [rigid_pose([-1.5d0,0.0d0,0.0d0]), &
            rigid_pose([1.5d0,0.0d0,0.0d0])]
        bars(4)%frames = bars(3)%frames
        edges(1) = joint(revolute_joint,1,2,1,1)
        edges(2) = joint(revolute_joint,2,3,2,1)
        edges(3) = joint(revolute_joint,3,4,2,2)
        edges(4) = joint(revolute_joint,4,1,1,2)
        call linkage_assembly%initialize(bars, edges, [rigid_pose ::], &
            [0.0d0,0.0d0,0.0d0])
        base(1)%body = 1
        base(1)%pose = rigid_pose([2.0d0,3.0d0,0.0d0], &
            quaternion(0.2d0,[0.0d0,0.0d0,1.0d0]))
        base(1)%linear_velocity = [0.3d0,-0.1d0,0.0d0]
        base(1)%angular_velocity = [0.0d0,0.0d0,0.4d0]
        guesses = [0.0d0,pi/3,pi/3,-2*pi/3]
        call initialize_planar_state(linkage_assembly, linkage_model, guesses, &
            [1], [0.1d0], [0.2d0], position, velocity, state, bases=base)
        if (state /= INITIAL_SUCCESS) error stop "floating planar loop initialization"
        call linkage_model%constraints(position,residual)
        call linkage_model%jacobian(position,gradient)
        call check_close("floating planar loop closure", residual, 0.0d0*residual, 1.0d-10)
        call check_close("floating planar loop tangent", matmul(gradient,velocity), &
            0.0d0*residual, 1.0d-10)
        call check_close("floating loop input", [position(6)-position(3), &
            velocity(6)-velocity(3)], [0.1d0,0.2d0], 1.0d-10)
        call solve_linkage(linkage_model, [0.0d0,0.005d0,0.01d0], &
            position, velocity, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "floating planar loop solve"
    end subroutine

    subroutine check_planar_floating()
        type(rigid_body) :: bars(2)
        type(mechanism) :: linkage_assembly
        type(planar_mechanism) :: linkage_model
        type(floating_base_state) :: base(1)
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64), parameter :: zero(3) = 0.0d0
        real(real64) :: residual(2), gradient(2,6), arm(3)
        real(real64), allocatable :: position(:), velocity(:), joint_values(:)
        integer :: state

        bars(1)%center_of_mass = [0.2d0,0.1d0,0.0d0]
        bars(1)%frames = [rigid_pose([0.5d0,0.0d0,0.0d0])]
        bars(2)%frames = [rigid_pose([-0.5d0,0.0d0,0.0d0])]
        call linkage_assembly%initialize(bars, [joint(revolute_joint,1,2)], &
            [rigid_pose ::], zero)
        base(1)%body = 1
        base(1)%pose = rigid_pose([1.0d0,2.0d0,0.0d0], &
            quaternion(0.3d0,[0.0d0,0.0d0,1.0d0]))
        base(1)%linear_velocity = [0.2d0,-0.1d0,0.0d0]
        base(1)%angular_velocity = [0.0d0,0.0d0,0.4d0]
        call initialize_planar_state(linkage_assembly, linkage_model, [0.5d0], &
            [1], [0.5d0], [0.6d0], position, velocity, state, bases=base)
        if (state /= INITIAL_SUCCESS) error stop "floating planar initialization"
        arm = matmul(base(1)%pose%orientation%to_matrix(), bars(1)%center_of_mass)
        call check_close("floating planar base position", position(:3), &
            [1.0d0+arm(1),2.0d0+arm(2),0.3d0], 1.0d-10)
        call check_close("floating planar base velocity", velocity(:3), &
            [0.2d0-0.4d0*arm(2),-0.1d0+0.4d0*arm(1),0.4d0], 1.0d-10)
        call linkage_model%constraints(position, residual)
        call linkage_model%jacobian(position, gradient)
        call check_close("floating planar closure", residual, 0*residual, 1.0d-10)
        call check_close("floating planar tangent", matmul(gradient,velocity), &
            0*residual, 1.0d-10)
        call solve_linkage(linkage_model, [0.0d0,0.01d0,0.02d0], &
            position, velocity, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "floating planar solve"
        joint_values = samples%joint_angle(1)
        call check_close("floating planar joint", joint_values(:1), [0.5d0], 1.0d-10)
        call initialize_planar_state(linkage_assembly, linkage_model, [0.5d0], &
            [1], [0.5d0], [0.6d0], position, velocity, state)
        if (state /= INITIAL_DISCONNECTED) error stop "missing floating base"
        call linkage_assembly%initialize(bars(:1), [joint ::], [rigid_pose ::], zero)
        call initialize_planar_state(linkage_assembly, linkage_model, [real(real64) ::], &
            [integer ::], [real(real64) ::], [real(real64) ::], &
            position, velocity, state, bases=base)
        if (state /= INITIAL_SUCCESS) error stop "free planar body initialization"
        call check_close("free planar base velocity", velocity, &
            [0.2d0-0.4d0*arm(2),-0.1d0+0.4d0*arm(1),0.4d0], 1.0d-10)
    end subroutine

    subroutine check_driven()
        type(rigid_body) :: rotor(1)
        type(force_element) :: drive(1)
        type(mechanism) :: driven
        type(planar_mechanism) :: driven_model
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64), allocatable :: position(:), velocity(:)
        real(real64) :: times(3)
        integer :: state

        rotor(1)%frames = [rigid_pose()]
        drive(1)%hinge = 1
        drive(1)%motion => profile
        call driven%initialize(rotor, [joint(revolute_joint,0,1)], &
            [rigid_pose()], [0.0d0,0.0d0,0.0d0], drive)
        call initialize_planar_state(driven, driven_model, [0.25d0], &
            [integer ::], [real(real64) ::], [real(real64) ::], &
            position, velocity, state, time=0.25d0)
        if (state /= INITIAL_SUCCESS) error stop "driven initialization"
        call check_close("driven position and speed", &
            [position(3),velocity(3)], [0.3d0,0.4d0], 1.0d-10)
        times = [0.25d0,0.3d0,0.35d0]
        call solve_linkage(driven_model, times, position, velocity, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "driven solve"
        call check_close("driven trajectory", samples%joint_angle(1), &
            0.2d0+0.4d0*times, 1.0d-7)
    end subroutine

    function profile(time) result(target)
        real(real64), intent(in) :: time
        real(real64) :: target(3)
        target = [0.2d0+0.4d0*time,0.4d0,0.0d0]
    end function

    subroutine check_spatial()
        type(rigid_body) :: rotor(1)
        type(mechanism) :: spatial_assembly
        type(spatial_mechanism) :: spatial
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64) :: position(7), velocity(7)
        real(real64), allocatable :: pose(:,:)

        rotor(1)%frames = [rigid_pose()]
        call spatial_assembly%initialize(rotor, [joint(spherical_joint,0,1)], &
            [rigid_pose()], [0.0d0,0.0d0,0.0d0])
        call spatial%initialize(spatial_assembly)
        position = [0.0d0,0.0d0,0.0d0,1.0d0,0.0d0,0.0d0,0.0d0]
        velocity = [0.0d0,0.0d0,0.0d0,0.0d0,0.0d0,0.0d0,0.05d0]
        call solve_linkage(spatial, [0.0d0,0.05d0,0.1d0], &
            position, velocity, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "spatial simple BDF"
        pose = samples%body_position(1)
        call check_close("spatial rotation", pose(3,4:7), &
            [cos(0.005d0),0.0d0,0.0d0,sin(0.005d0)], 1.0d-6)
        call solve_linkage(spatial, [0.0d0,0.05d0,0.1d0], &
            position, velocity, samples, code, method=LINKAGE_METHOD_VARIATIONAL)
        if (code%code /= SOLVE_SUCCESS) error stop "spatial simple variational"
        pose = samples%body_position(1)
        call check_close("spatial variational rotation", pose(3,4:7), &
            [cos(0.005d0),0.0d0,0.0d0,sin(0.005d0)], 1.0d-6)
        position(4:7) = 0.0d0
        call solve_linkage(spatial, [0.0d0,0.1d0], &
            position, velocity, samples, code)
        if (code%code /= SOLVE_INVALID_INPUT) error stop "invalid quaternion"
    end subroutine

    subroutine check_readme_rotor()
        type(rigid_body) :: rotor(1)
        type(mechanism) :: rotor_assembly
        type(planar_mechanism) :: rotor_model
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64), allocatable :: position(:), velocity(:)
        integer :: state

        rotor(1)%frames = [rigid_pose()]
        call rotor_assembly%initialize(rotor, [joint(revolute_joint,0,1)], &
            [rigid_pose()], [0.0d0,0.0d0,0.0d0], &
            [force_element(hinge=1,stiffness=4.0d0)])
        call initialize_planar_state(rotor_assembly, rotor_model, [1.0d0], &
            [1], [1.0d0], [0.0d0], position, velocity, state)
        if (state /= INITIAL_SUCCESS) error stop "README initialization"
        call solve_linkage(rotor_model, [0.0d0,0.5d0,1.0d0], &
            position, velocity, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "README solve"
        call check_close("README rotor", samples%joint_angle(1), &
            [1.0d0,cos(1.0d0),cos(2.0d0)], 1.0d-6)
    end subroutine

    subroutine check_watt()
        type(rigid_body) :: bars(5)
        type(rigid_pose) :: supports(2)
        type(joint) :: edges(7)
        type(mechanism) :: linkage_assembly
        type(planar_mechanism) :: linkage_model
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
        real(real64) :: lengths(5), angles(7), phi, f(2), g(2)
        real(real64) :: residual(14), gradient(14,15)
        real(real64), allocatable :: position(:), velocity(:), drift(:,:)
        integer :: i, state

        f = [1.75d0,0.75d0*sqrt(3.0d0)]
        g = [0.5d0,1.5d0]
        phi = atan2(f(2)-g(2),f(1)-g(1))
        lengths = [1.0d0,3.0d0,3.0d0,1.5d0,norm2(f-g)]
        do i = 1, 5
            bars(i)%inertia(3,3) = lengths(i)**2/12.0d0
            bars(i)%frames = [rigid_pose(-lengths(i)*x/2), &
                rigid_pose(lengths(i)*x/2)]
        end do
        bars(1)%frames = [bars(1)%frames,rigid_pose()]
        bars(2)%frames = [bars(2)%frames,rigid_pose()]
        supports(2)%position = 4*x
        edges(1) = joint(revolute_joint,0,1,1,1)
        edges(2) = joint(revolute_joint,1,2,2,1)
        edges(3) = joint(revolute_joint,2,3,2,2)
        edges(4) = joint(revolute_joint,3,0,1,2)
        edges(5) = joint(revolute_joint,1,4,3,1)
        edges(6) = joint(revolute_joint,4,5,2,1)
        edges(7) = joint(revolute_joint,5,2,2,3)
        call linkage_assembly%initialize(bars, edges, supports, 0*x)
        angles = [0.0d0,pi/3,pi/3,-2*pi/3,pi/2,phi-pi/2,pi/3-phi]
        call initialize_planar_state(linkage_assembly, linkage_model, angles, &
            [1], [0.1d0], [0.4d0], position, velocity, state)
        if (state /= INITIAL_SUCCESS) error stop "Watt initialization"
        call linkage_model%constraints(position, residual)
        call linkage_model%jacobian(position, gradient)
        call check_close("Watt closure", residual, 0.0d0*residual, 1.0d-10)
        call check_close("Watt velocity closure", matmul(gradient,velocity), &
            0.0d0*residual, 1.0d-10)
        call check_close("Watt joint input", [position(3),velocity(3)], &
            [0.1d0,0.4d0], 1.0d-10)
        call solve_linkage(linkage_model, [0.0d0,0.05d0,0.1d0], &
            position, velocity, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "Watt solve"
        drift = samples%constraint_error()
        if (maxval(drift) > 1.0d-6) error stop "Watt solve drift"
    end subroutine

    subroutine check_frame_conventions()
        type(rigid_body) :: rotor(1)
        type(rigid_pose) :: support(1)
        type(mechanism) :: rotor_assembly
        type(planar_mechanism) :: rotor_model
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64), parameter :: zero(3) = 0.0d0
        real(real64), parameter :: z(3) = [0.0d0,0.0d0,1.0d0]
        real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
        real(real64), allocatable :: position(:), velocity(:)
        integer :: state

        support(1) = rigid_pose(zero, &
            quaternion(0.35d0,z)*quaternion(pi,x))
        rotor(1)%frames = [rigid_pose(zero, &
            quaternion(-0.2d0,z)*quaternion(pi,x))]
        call rotor_assembly%initialize(rotor, [joint(revolute_joint,0,1)], &
            support, zero)
        call initialize_planar_state(rotor_assembly, rotor_model, [0.6d0], &
            [1], [0.6d0], [0.2d0], position, velocity, state)
        if (state /= INITIAL_SUCCESS) error stop "attachment frame initialization"
        call check_close("negative axis rate", velocity(3:3), [-0.2d0], 1.0d-10)
        call solve_linkage(rotor_model, [0.0d0,0.01d0,0.02d0], &
            position, velocity, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "attachment frame solve"
        call check_close("attachment joint angle", samples%joint_angle(1), &
            [0.6d0,0.602d0,0.604d0], 1.0d-7)
    end subroutine

    subroutine check_singular()
        type(rigid_body) :: bars(3)
        type(rigid_pose) :: supports(2)
        type(joint) :: edges(4)
        type(mechanism) :: linkage_assembly
        type(planar_mechanism) :: linkage_model
        real(real64), allocatable :: position(:), velocity(:)
        integer :: state

        bars(1)%frames = [rigid_pose([-0.5d0,0.0d0,0.0d0]), &
            rigid_pose([0.5d0,0.0d0,0.0d0])]
        bars(2)%frames = [rigid_pose([-1.0d0,0.0d0,0.0d0]), &
            rigid_pose([1.0d0,0.0d0,0.0d0])]
        bars(3)%frames = bars(1)%frames
        supports(2)%position = [2.0d0,0.0d0,0.0d0]
        edges(1) = joint(revolute_joint,0,1,1,1)
        edges(2) = joint(revolute_joint,1,2,2,1)
        edges(3) = joint(revolute_joint,2,3,2,2)
        edges(4) = joint(revolute_joint,3,0,1,2)
        call linkage_assembly%initialize(bars, edges, supports, &
            [0.0d0,0.0d0,0.0d0])
        call initialize_planar_state(linkage_assembly, linkage_model, &
            [0.0d0,0.0d0,0.0d0,0.0d0], [1], [0.0d0], [0.1d0], &
            position, velocity, state)
        if (state /= INITIAL_SINGULAR .or. allocated(position) .or. &
            allocated(velocity)) error stop "singularity not reported"
    end subroutine
end program
