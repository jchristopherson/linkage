! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_joint_initial_tests
    use iso_fortran_env, only : real64
    use linkage
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: h = 2.0d-6

    call check_joint_types()
    call check_floating_spatial()
    call check_spatial_loop()
    call check_spatial_drive()
    call check_driven_floating_base()
    call check_multiple_free_bodies()
    call check_documented_example()
    call check_failures()
    call finish_tests()
contains
    subroutine check_joint_types()
        type(rigid_body) :: bodies(1)
        type(rigid_pose) :: ground(1), pose, plus, minus
        type(joint) :: edges(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        real(real64) :: guesses(3), seed(3), rates(3), expected(7), direction(7)
        real(real64) :: qp(7), qm(7)
        real(real64), allocatable :: q(:), v(:), g(:), jac(:,:)
        integer :: kind, count, reverse, ids(3), status

        bodies(1)%center_of_mass = [0.2d0,-0.1d0,0.3d0]
        bodies(1)%frames = [rigid_pose([0.3d0,-0.4d0,0.1d0], &
            quaternion(0.35d0,[0.0d0,1.0d0,0.0d0]))]
        ground(1) = rigid_pose([1.0d0,-0.5d0,0.7d0], &
            quaternion(-0.2d0,[1.0d0,0.0d0,0.0d0]))
        guesses = [0.3d0,-0.2d0,0.4d0]
        seed = guesses + [0.07d0,-0.05d0,0.06d0]
        rates = [0.2d0,-0.1d0,0.15d0]
        ids = [1,2,3]
        do kind = fixed_joint, planar_joint
            do reverse = 0, 1
                if (reverse == 0) then
                    edges(1) = joint(kind,0,1)
                else
                    edges(1) = joint(kind,1,0)
                end if
                count = edges(1)%degrees_of_freedom()
                call assembly%initialize(bodies, edges, ground, [0.0d0,0.0d0,0.0d0])
                call initialize_spatial_state(assembly, model, seed(:count), &
                    ids(:count), guesses(:count), rates(:count), q, v, status)
                if (status /= INITIAL_SUCCESS) then
                    print *, "joint kind, reverse, status:", kind, reverse, status
                    error stop "spatial joint initialization"
                end if
                pose = assembly%relative_pose(1, guesses(:count))
                plus = assembly%relative_pose(1, guesses(:count)+h*rates(:count))
                minus = assembly%relative_pose(1, guesses(:count)-h*rates(:count))
                if (reverse == 1) then
                    pose = pose%inverse()
                    plus = plus%inverse()
                    minus = minus%inverse()
                end if
                expected = pose_state(pose,bodies(1))
                qp = pose_state(plus,bodies(1))
                qm = pose_state(minus,bodies(1))
                if (dot_product(qp(4:7),expected(4:7)) < 0.0d0) qp(4:7) = -qp(4:7)
                if (dot_product(qm(4:7),expected(4:7)) < 0.0d0) qm(4:7) = -qm(4:7)
                direction = (qp-qm)/(2*h)
                call check_close("joint pose", q, expected, 1.0d-9)
                call check_close("joint rate", v, direction, 2.0d-8)
                allocate(g(model%constraint_count()), jac(model%constraint_count(),7))
                call model%constraints(q,g)
                call model%jacobian(q,jac)
                call check_close("joint closure", g, 0.0d0*g, 1.0d-10)
                call check_close("joint tangent", matmul(jac,v), 0.0d0*g, 1.0d-9)
                deallocate(g,jac)
            end do
        end do
    end subroutine

    subroutine check_floating_spatial()
        type(rigid_body) :: bodies(2)
        type(joint) :: edges(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(floating_base_state) :: base(1)
        type(rigid_pose) :: pose, plus_base, minus_base, plus, minus
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64) :: coordinates(3), speeds(3), expected(14), qp(14), qm(14)
        real(real64) :: g(5), jac(5,14), omega(3), magnitude
        real(real64), allocatable :: q(:), v(:)
        integer :: status

        bodies(1)%center_of_mass = [0.1d0,0.2d0,-0.1d0]
        bodies(2)%center_of_mass = [-0.2d0,0.1d0,0.3d0]
        bodies(1)%frames = [rigid_pose([0.4d0,0.2d0,0.1d0])]
        bodies(2)%frames = [rigid_pose([-0.5d0,0.1d0,-0.2d0])]
        edges(1) = joint(spherical_joint,1,2)
        call assembly%initialize(bodies, edges, [rigid_pose ::], [0.0d0,0.0d0,0.0d0])
        base(1)%body = 1
        base(1)%pose = rigid_pose([1.0d0,2.0d0,3.0d0], &
            quaternion(0.5d0,[0.0d0,1.0d0,0.0d0]))
        base(1)%linear_velocity = [0.2d0,-0.1d0,0.3d0]
        base(1)%angular_velocity = [0.3d0,0.2d0,-0.4d0]
        coordinates = [0.3d0,-0.2d0,0.4d0]
        speeds = [0.2d0,-0.1d0,0.15d0]
        call initialize_spatial_state(assembly, model, coordinates, [1,2,3], &
            coordinates, speeds, q, v, status, bases=base)
        if (status /= INITIAL_SUCCESS) error stop "floating spatial initialization"
        pose = base(1)%pose%compose(assembly%relative_pose(1,coordinates))
        expected = [pose_state(base(1)%pose,bodies(1)),pose_state(pose,bodies(2))]
        omega = base(1)%angular_velocity
        magnitude = norm2(omega)
        plus_base = base(1)%pose
        minus_base = base(1)%pose
        plus_base%position = plus_base%position+h*base(1)%linear_velocity
        minus_base%position = minus_base%position-h*base(1)%linear_velocity
        plus_base%orientation = quaternion(h*magnitude,omega/magnitude)* &
            base(1)%pose%orientation
        minus_base%orientation = quaternion(-h*magnitude,omega/magnitude)* &
            base(1)%pose%orientation
        plus = plus_base%compose(assembly%relative_pose(1,coordinates+h*speeds))
        minus = minus_base%compose(assembly%relative_pose(1,coordinates-h*speeds))
        qp = [pose_state(plus_base,bodies(1)),pose_state(plus,bodies(2))]
        qm = [pose_state(minus_base,bodies(1)),pose_state(minus,bodies(2))]
        call check_close("floating spatial pose", q, expected, 1.0d-9)
        call check_close("floating spatial velocity", v, (qp-qm)/(2*h), 2.0d-8)
        call model%constraints(q,g)
        call model%jacobian(q,jac)
        call check_close("floating spatial closure", g, 0.0d0*g, 1.0d-10)
        call check_close("floating spatial tangent", matmul(jac,v), 0.0d0*g, 1.0d-9)
        call solve_linkage(model, [0.0d0,0.005d0,0.01d0], q, v, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "floating spatial solve"
    end subroutine

    function pose_state(pose, body) result(state)
        type(rigid_pose), intent(in) :: pose
        type(rigid_body), intent(in) :: body
        real(real64) :: state(7)
        type(quaternion) :: orientation
        orientation = pose%orientation
        call orientation%normalize()
        state = [pose%point_position(body%center_of_mass),orientation%to_array()]
    end function

    subroutine check_spatial_loop()
        type(rigid_body) :: bodies(2), floating_bodies(3)
        type(rigid_pose) :: ground(2)
        type(joint) :: edges(3)
        type(mechanism) :: assembly, floating_assembly
        type(spatial_mechanism) :: model
        type(floating_base_state) :: base(1)
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64) :: guesses(9), g(11), jac(11,14), length, joints(3)
        real(real64) :: floating_g(12), floating_jac(12,21)
        real(real64), allocatable :: q(:), v(:), drift(:,:)
        integer :: status

        length = sqrt(2.0d0)
        bodies(1)%frames = [rigid_pose([-length/2,0.0d0,0.0d0]), &
            rigid_pose([length/2,0.0d0,0.0d0])]
        bodies(2)%frames = bodies(1)%frames
        ground(2)%position = [2.0d0,0.0d0,0.0d0]
        edges(1) = joint(spherical_joint,0,1,1,1)
        edges(2) = joint(spherical_joint,0,2,2,1)
        edges(3) = joint(spherical_joint,1,2,2,2)
        call assembly%initialize(bodies, edges, ground, [0.0d0,0.0d0,0.0d0])
        guesses = [pi/4,0.0d0,0.0d0,3*pi/4,0.0d0,0.0d0,0.0d0,0.0d0,0.0d0]
        call initialize_spatial_state(assembly, model, guesses, [2,3,6], &
            [0.1d0,0.2d0,-0.3d0], [0.1d0,-0.2d0,0.3d0], q, v, status)
        if (status /= INITIAL_SUCCESS) then
            print *, "spatial loop status:", status
            error stop "spatial loop initialization"
        end if
        call model%constraints(q,g)
        call model%jacobian(q,jac)
        call check_close("spatial loop closure", g, 0.0d0*g, 1.0d-10)
        call check_close("spatial loop tangent", matmul(jac,v), 0.0d0*g, 1.0d-9)
        joints = loop_coordinates(q)
        call check_close("spatial loop coordinates", joints, &
            [0.1d0,0.2d0,-0.3d0], 1.0d-9)
        call check_close("spatial loop coordinate rates", &
            (loop_coordinates(q+h*v)-loop_coordinates(q-h*v))/(2*h), &
            [0.1d0,-0.2d0,0.3d0], 1.0d-8)
        call solve_linkage(model, [0.0d0,0.005d0,0.01d0], q, v, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "spatial loop solve"
        drift = samples%constraint_error()
        if (maxval(drift) > 1.0d-6) error stop "spatial loop drift"
        guesses(1) = -pi/4
        guesses(4) = -3*pi/4
        call initialize_spatial_state(assembly, model, guesses, [2,3,6], &
            [0.1d0,0.2d0,-0.3d0], [0.1d0,-0.2d0,0.3d0], q, v, status)
        if (status /= INITIAL_SUCCESS) error stop "opposite spatial branch"
        if (q(2) >= 0.0d0) error stop "wrong spatial branch"
        call check_close("opposite spatial branch coordinates", loop_coordinates(q), &
            [0.1d0,0.2d0,-0.3d0], 1.0d-9)
        guesses(1) = pi/4
        guesses(4) = 3*pi/4
        call initialize_spatial_state(assembly, model, guesses, [2,3,9], &
            [0.1d0,0.2d0,-0.3d0], [0.1d0,-0.2d0,0.3d0], q, v, status)
        if (status /= INITIAL_SUCCESS) error stop "closing joint coordinate"
        call check_close("closing joint coordinates", loop_closing_coordinates(q), &
            [0.1d0,0.2d0,-0.3d0], 1.0d-9)
        call check_close("closing joint coordinate rates", &
            (loop_closing_coordinates(q+h*v)-loop_closing_coordinates(q-h*v))/(2*h), &
            [0.1d0,-0.2d0,0.3d0], 1.0d-8)
        floating_bodies(:2) = bodies
        floating_bodies(3)%frames = ground
        edges(1) = joint(spherical_joint,3,1,1,1)
        edges(2) = joint(spherical_joint,3,2,2,1)
        call floating_assembly%initialize(floating_bodies, edges, [rigid_pose ::], &
            [0.0d0,0.0d0,0.0d0])
        base(1)%body = 3
        base(1)%pose = rigid_pose([1.0d0,2.0d0,3.0d0], &
            quaternion(0.3d0,[0.0d0,1.0d0,0.0d0]))
        base(1)%linear_velocity = [0.2d0,-0.1d0,0.3d0]
        base(1)%angular_velocity = [0.1d0,0.2d0,-0.3d0]
        call initialize_spatial_state(floating_assembly, model, guesses, [2,3,6], &
            [0.1d0,0.2d0,-0.3d0], [0.1d0,-0.2d0,0.3d0], q, v, status, bases=base)
        if (status /= INITIAL_SUCCESS) error stop "floating spatial loop"
        call model%constraints(q,floating_g)
        call model%jacobian(q,floating_jac)
        call check_close("floating spatial loop closure", floating_g, &
            0.0d0*floating_g, 1.0d-10)
        call check_close("floating spatial loop tangent", matmul(floating_jac,v), &
            0.0d0*floating_g, 1.0d-9)
        call check_close("floating spatial loop base velocity", v(15:17), &
            base(1)%linear_velocity, 1.0d-9)
        call check_close("floating spatial loop base angular velocity", &
            angular_velocity(quaternion(q(18:21)),v(18:21)), &
            base(1)%angular_velocity, 1.0d-9)
        call solve_linkage(model, [0.0d0,0.005d0,0.01d0], q, v, samples, code)
        if (code%code /= SOLVE_SUCCESS) error stop "floating spatial loop solve"
    end subroutine

    function loop_coordinates(q) result(values)
        real(real64), intent(in) :: q(:)
        real(real64) :: values(3), a(3,3), b(3,3)
        type(quaternion) :: p
        p = quaternion(q(4:7))
        a = p%to_matrix()
        p = quaternion(q(11:14))
        b = p%to_matrix()
        values = [atan2(-a(3,1),norm2(a(1:2,1))), &
            atan2(a(3,2),a(3,3)),atan2(b(3,2),b(3,3))]
    end function

    function loop_closing_coordinates(q) result(values)
        real(real64), intent(in) :: q(:)
        real(real64) :: values(3), a(3,3), b(3,3), relative(3,3)
        type(quaternion) :: p
        p = quaternion(q(4:7))
        a = p%to_matrix()
        p = quaternion(q(11:14))
        b = p%to_matrix()
        relative = matmul(transpose(a),b)
        values = [atan2(-a(3,1),norm2(a(1:2,1))), &
            atan2(a(3,2),a(3,3)),atan2(relative(3,2),relative(3,3))]
    end function

    function profile(time) result(target)
        real(real64), intent(in) :: time
        real(real64) :: target(3)
        target = [0.2d0+0.4d0*time,0.4d0,0.0d0]
    end function

    subroutine check_spatial_drive()
        type(rigid_body) :: body(1)
        type(force_element) :: drive(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        real(real64), allocatable :: q(:), v(:)
        real(real64) :: g(7), jac(7,7), gt(7), gtt(7)
        integer :: status

        body(1)%frames = [rigid_pose()]
        drive(1)%hinge = 1
        drive(1)%motion => profile
        call assembly%initialize(body, [joint(revolute_joint,0,1)], &
            [rigid_pose()], [0.0d0,0.0d0,0.0d0], drive)
        call initialize_spatial_state(assembly, model, [0.25d0], [integer ::], &
            [real(real64) ::], [real(real64) ::], q, v, status, time=0.25d0)
        if (status /= INITIAL_SUCCESS) error stop "spatial drive initialization"
        call model%constraints(q,g,0.25d0)
        call model%jacobian(q,jac)
        call model%time_derivatives(0.25d0,gt,gtt)
        call check_close("spatial drive closure", g, 0.0d0*g, 1.0d-10)
        call check_close("spatial drive velocity", matmul(jac,v)+gt, 0.0d0*g, 1.0d-9)
        call check_close("spatial drive angle", [model%joint_angle(1,q)], &
            [0.3d0], 1.0d-10)
    end subroutine

    subroutine check_driven_floating_base()
        type(rigid_body) :: bodies(2)
        type(force_element) :: drive(1)
        type(floating_base_state) :: base(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: planar
        type(spatial_mechanism) :: spatial
        real(real64), allocatable :: q(:), v(:)
        real(real64) :: g(8), jac(8,14), gt(8), gtt(8), rate
        integer :: status

        bodies(1)%frames = [rigid_pose()]
        bodies(2)%frames = [rigid_pose()]
        drive(1)%body_b = 1
        drive(1)%motion => profile
        call assembly%initialize(bodies, [joint(revolute_joint,1,2)], &
            [rigid_pose()], [0.0d0,0.0d0,0.0d0], drive)
        base(1)%body = 1
        base(1)%pose = rigid_pose([0.3d0,0.0d0,0.0d0])
        base(1)%linear_velocity = [0.4d0,0.0d0,0.0d0]

        call initialize_planar_state(assembly, planar, [0.1d0], [1], &
            [0.45d0], [0.2d0], q, v, status, time=0.25d0, bases=base)
        if (status /= INITIAL_SUCCESS) error stop "driven planar floating base"
        call planar%constraints(q,g(:3),0.25d0)
        call planar%jacobian(q,jac(:3,:6))
        call planar%time_derivatives(0.25d0,gt(:3),gtt(:3))
        call check_close("driven planar base closure", g(:3), [0.0d0,0.0d0,0.0d0], 1.0d-10)
        call check_close("driven planar base velocity", matmul(jac(:3,:6),v)+gt(:3), &
            [0.0d0,0.0d0,0.0d0], 1.0d-9)
        call check_close("driven planar coordinates", [q(1),q(6)-q(3),v(1),v(6)-v(3)], &
            [0.3d0,0.45d0,0.4d0,0.2d0], 1.0d-9)

        call initialize_spatial_state(assembly, spatial, [0.1d0], [1], &
            [0.45d0], [0.2d0], q, v, status, time=0.25d0, bases=base)
        if (status /= INITIAL_SUCCESS) error stop "driven spatial floating base"
        call spatial%constraints(q,g,0.25d0)
        call spatial%jacobian(q,jac)
        call spatial%time_derivatives(0.25d0,gt,gtt)
        call check_close("driven spatial base closure", g, 0.0d0*g, 1.0d-10)
        call check_close("driven spatial base velocity", matmul(jac,v)+gt, 0.0d0*g, 1.0d-9)
        rate = (spatial%joint_angle(1,q+h*v)-spatial%joint_angle(1,q-h*v))/(2*h)
        call check_close("driven spatial coordinates", [q(1),spatial%joint_angle(1,q),v(1),rate], &
            [0.3d0,0.45d0,0.4d0,0.2d0], 1.0d-8)

        base(1)%linear_velocity(1) = 0.1d0
        call initialize_planar_state(assembly, planar, [0.1d0], [1], &
            [0.45d0], [0.2d0], q, v, status, time=0.25d0, bases=base)
        if (status /= INITIAL_INCONSISTENT .or. allocated(q) .or. allocated(v)) &
            error stop "incompatible planar base rate"
        call initialize_spatial_state(assembly, spatial, [0.1d0], [1], &
            [0.45d0], [0.2d0], q, v, status, time=0.25d0, bases=base)
        if (status /= INITIAL_INCONSISTENT .or. allocated(q) .or. allocated(v)) &
            error stop "incompatible spatial base rate"

        base(1)%pose%position(1) = 0.4d0
        call initialize_planar_state(assembly, planar, [0.1d0], [1], &
            [0.45d0], [0.2d0], q, v, status, time=0.25d0, bases=base)
        if (status == INITIAL_SUCCESS .or. allocated(q) .or. allocated(v)) &
            error stop "incompatible planar base position"
        call initialize_spatial_state(assembly, spatial, [0.1d0], [1], &
            [0.45d0], [0.2d0], q, v, status, time=0.25d0, bases=base)
        if (status == INITIAL_SUCCESS .or. allocated(q) .or. allocated(v)) &
            error stop "incompatible spatial base position"
    end subroutine

    subroutine check_failures()
        type(rigid_body) :: body(1)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        real(real64), allocatable :: q(:), v(:)
        real(real64) :: qp(7), qm(7)
        type(rigid_pose) :: plus, minus
        integer :: status

        body(1)%frames = [rigid_pose()]
        call assembly%initialize(body, [joint(spherical_joint,0,1)], &
            [rigid_pose()], [0.0d0,0.0d0,0.0d0])
        call initialize_spatial_state(assembly, model, [0.0d0,pi/2,0.0d0], &
            [1,2,3], [0.0d0,pi/2,0.0d0], [0.0d0,0.0d0,0.0d0], q,v,status)
        if (status /= INITIAL_SINGULAR .or. allocated(q) .or. allocated(v)) &
            error stop "spherical chart singularity"
        call initialize_spatial_state(assembly, model, [0.0d0,0.0d0,0.0d0], &
            [1,1,3], [0.0d0,0.0d0,0.0d0], [0.0d0,0.0d0,0.0d0], q,v,status)
        if (status /= INITIAL_INVALID_INPUT) error stop "duplicate spatial coordinate"
        call initialize_spatial_state(assembly, model, [0.1d0,2.0d0,0.3d0], &
            [1,2,3], [0.1d0,2.0d0,0.3d0], [0.1d0,-0.2d0,0.3d0], q,v,status)
        if (status /= INITIAL_SUCCESS) error stop "alternate spherical chart"
        plus = assembly%relative_pose(1, [0.1d0,2.0d0,0.3d0] + &
            h*[0.1d0,-0.2d0,0.3d0])
        minus = assembly%relative_pose(1, [0.1d0,2.0d0,0.3d0] - &
            h*[0.1d0,-0.2d0,0.3d0])
        qp = pose_state(plus,body(1))
        qm = pose_state(minus,body(1))
        call check_close("alternate spherical rates", v, (qp-qm)/(2*h), 2.0d-8)
    end subroutine

    subroutine check_multiple_free_bodies()
        type(rigid_body) :: bodies(2)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(floating_base_state) :: bases(2)
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64), allocatable :: q(:), v(:)
        real(real64) :: g(2), jac(2,14)
        integer :: status

        call assembly%initialize(bodies, [joint ::], [rigid_pose ::], &
            [0.0d0,0.0d0,0.0d0])
        bases(1)%body = 1
        bases(1)%pose%position = [1.0d0,2.0d0,3.0d0]
        bases(1)%linear_velocity = [0.1d0,0.2d0,0.3d0]
        bases(2)%body = 2
        bases(2)%pose%position = [-1.0d0,-2.0d0,-3.0d0]
        bases(2)%angular_velocity = [0.2d0,-0.3d0,0.4d0]
        call initialize_spatial_state(assembly, model, [real(real64) ::], &
            [integer ::], [real(real64) ::], [real(real64) ::], q,v,status, &
            bases=bases)
        if (status /= INITIAL_SUCCESS) error stop "multiple free bodies"
        call model%constraints(q,g)
        call model%jacobian(q,jac)
        call check_close("free body norms", g, [0.0d0,0.0d0], 1.0d-10)
        call check_close("free body tangent", matmul(jac,v), [0.0d0,0.0d0], 1.0d-10)
        call solve_linkage(model, [0.0d0,0.005d0,0.01d0], q,v,samples,code)
        if (code%code /= SOLVE_SUCCESS) error stop "free spatial bodies solve"
        call initialize_spatial_state(assembly, model, [real(real64) ::], &
            [integer ::], [real(real64) ::], [real(real64) ::], q,v,status, &
            bases=bases(:1))
        if (status /= INITIAL_DISCONNECTED) error stop "missing spatial base"
        bases(2)%body = 1
        call initialize_spatial_state(assembly, model, [real(real64) ::], &
            [integer ::], [real(real64) ::], [real(real64) ::], q,v,status, &
            bases=bases)
        if (status /= INITIAL_INVALID_INPUT) error stop "duplicate spatial base"
    end subroutine

    subroutine check_documented_example()
        type(rigid_body) :: bodies(2)
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(floating_base_state) :: base(1)
        type(linkage_results) :: samples
        type(linkage_solve_status) :: code
        real(real64), allocatable :: q(:), v(:)
        integer :: status

        bodies(1)%frames = [rigid_pose([1.0d0,0.0d0,0.0d0])]
        bodies(2)%frames = [rigid_pose([-1.0d0,0.0d0,0.0d0])]
        call assembly%initialize(bodies, [joint(cylindrical_joint,1,2)], &
            [rigid_pose ::], [0.0d0,0.0d0,0.0d0])
        base(1)%body = 1
        base(1)%pose = rigid_pose([1.0d0,2.0d0,3.0d0], &
            quaternion(0.3d0,[0.0d0,1.0d0,0.0d0]))
        base(1)%linear_velocity = [0.2d0,-0.1d0,0.3d0]
        base(1)%angular_velocity = [0.1d0,0.2d0,-0.3d0]
        call initialize_spatial_state(assembly, model, [0.3d0,0.25d0], &
            [1,2], [0.3d0,0.25d0], [0.4d0,0.1d0], q, v, status, bases=base)
        if (status /= INITIAL_SUCCESS) error stop "documented spatial initialization"
        call solve_linkage(model, [0.0d0,0.01d0,0.02d0], q, v, samples, code)
        if (code%code /= SOLVE_SUCCESS .or. samples%count() /= 3) &
            error stop "documented spatial solve"
    end subroutine
end program
