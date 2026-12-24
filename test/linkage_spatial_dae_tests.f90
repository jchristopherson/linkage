! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_spatial_dae_tests
    use iso_fortran_env, only : real64
    use linkage
    use diffeq, only : ggl_container, bdf, ode_callback_error, ode_results
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]
    real(real64), parameter :: y(3) = [0.0d0, 1.0d0, 0.0d0]
    real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]
    real(real64), parameter :: zero(3) = 0.0d0

    call check_edges()
    call check_pendulum()
    call check_free_rotation()
    call check_hinge()
    call check_closed_loop()
    call finish_tests()
contains
! ------------------------------------------------------------------------------
    subroutine check_edges()
        !! Check all motion maps and their derivatives at nontrivial poses.
        integer, parameter :: kinds(7) = [fixed_joint, revolute_joint, &
            prismatic_joint, cylindrical_joint, universal_joint, &
            spherical_joint, planar_joint]
        real(real64), parameter :: h = 1.0d-5
        type(mechanism) :: assembly
        type(spatial_mechanism) :: model
        type(rigid_body) :: bodies(2)
        type(rigid_pose) :: a, b
        type(joint) :: edge
        real(real64) :: q(14), u(3), d(14), v(14)
        real(real64), allocatable, dimension(:,:) :: jac, jp, jm
        real(real64), allocatable, dimension(:) :: g, plus, minus, curvature
        integer :: i, j, m

        bodies(1)%center_of_mass = 0.2d0*y
        bodies(2)%center_of_mass = -0.3d0*x
        bodies(1)%frames = [rigid_pose(x, quaternion(0.4d0, y))]
        bodies(2)%frames = [rigid_pose(z, quaternion(-0.7d0, x))]
        a = rigid_pose(x-y, quaternion(0.2d0, z))
        u = [0.3d0, -0.5d0, 0.6d0]
        d = [(sin(real(j,real64)), j=1,14)]
        v = [(cos(real(j,real64)), j=1,14)]
        do i = 1, size(kinds)
            edge = joint(kinds(i), 1, 2)
            call assembly%initialize(bodies, [edge], [rigid_pose ::], zero)
            call model%initialize(assembly)
            b = a%compose(assembly%relative_pose(1, &
                u(:edge%degrees_of_freedom())))
            q = [a%point_position(bodies(1)%center_of_mass), &
                a%orientation%to_array(), &
                b%point_position(bodies(2)%center_of_mass), &
                b%orientation%to_array()]
            m = model%constraint_count()
            allocate(g(m), plus(m), minus(m), curvature(m))
            allocate(jac(m,14), jp(m,14), jm(m,14))
            call model%constraints(q, g)
            call check_close("allowed joint motion", g, 0.0d0*g)
            call model%jacobian(q, jac)
            ! All joint rows must constrain independent directions.
            call check_rank(jac)

            q = q + 0.03d0*v
            call model%constraints(q+h*d, plus)
            call model%constraints(q-h*d, minus)
            call model%jacobian(q, jac)
            call check_close("G d", matmul(jac,d), (plus-minus)/(2*h), 1.0d-8)
            call model%jacobian(q+h*d, jp)
            call model%jacobian(q-h*d, jm)
            call model%curvature(q, d, v, curvature)
            call check_close("DG[d]v", curvature, &
                matmul(jp-jm,v)/(2*h), 1.0d-8)
            deallocate(g, plus, minus, curvature, jac, jp, jm)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_rank(jac)
        !! Require a positive-definite row Gram matrix at a regular pose.
        use lapack, only : dpotrf
        real(real64), intent(in), dimension(:,:) :: jac
            !! Assembled joint and normalization rows.
        real(real64) :: gram(size(jac,1),size(jac,1))
        integer :: info, m

        m = size(jac,1)
        gram = matmul(jac, transpose(jac))
        call dpotrf('L', m, gram, m, info)
        if (info /= 0) error stop "dependent spatial constraint rows"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine integrate(assembly, q, v, history)
        !! Initialize and integrate consistent spatial initial conditions.
        type(mechanism), intent(in) :: assembly
            !! Assembled mechanism under gravity.
        real(real64), intent(in), dimension(:) :: q
            !! Initial mass-center poses.
        real(real64), intent(in), dimension(:) :: v
            !! Initial velocities and tangent quaternion rates.
        type(linkage_results), intent(out) :: history
            !! Three output samples.
        type(spatial_mechanism) :: model
        type(ggl_container) :: dae
        type(bdf) :: solver
        type(sparse_linkage_dae) :: sparse
        type(bdf) :: custom
        real(real64), allocatable :: expected(:,:), actual(:,:)
        integer :: sample
        type(ode_callback_error) :: err
        real(real64), allocatable, dimension(:) :: state
        real(real64), allocatable, dimension(:,:) :: drift

        call model%initialize(assembly)
        call configure_spatial_dae(model, dae)
        allocate(state(dae%get_state_count()))
        state = 0.0d0
        state(:2*size(q)) = [q,v]
        call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
        if (err%error_flag /= 0) error stop "spatial multiplier failure"
        if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-10, &
            args=model)) error stop "inconsistent spatial state"
        call solver%set_absolute_tolerance(1.0d-9)
        call solver%set_relative_tolerance(1.0d-9)
        call solver%set_maximum_step_size(0.005d0)
        call solver%solve( &
            dae, &
            [0.0d0, 0.05d0, 0.1d0], &
            state, &
            args=model, &
            err=err &
        )
        if (err%error_flag /= 0) error stop "spatial integration failure"
        call history%initialize(model, solver%get_ode_results())
        call check_close("output times", history%time(), [0.0d0,0.05d0,0.1d0])
        drift = history%constraint_error()
        call check_close("spatial drift", maxval(drift,dim=1), &
            [0.0d0,0.0d0], 1.0d-7)

        ! Compare all algebraic variables as well as the trajectory. The
        ! quaternion mass must be reevaluated as the orientation changes.
        call configure_sparse_bdf(model,sparse,custom)
        call sparse%initialize_multipliers(0.0d0,state,args=model,err=err)
        if (err%error_flag /= 0) error stop "sparse spatial initialization"
        call custom%set_absolute_tolerance(1.0d-9)
        call custom%set_relative_tolerance(1.0d-9)
        call custom%set_maximum_step_size(0.005d0)
        call custom%solve(sparse,[0.0d0,0.05d0,0.1d0],state,args=model,err=err)
        if (err%error_flag /= 0) error stop "sparse spatial BDF"
        expected = solver%get_solution()
        actual = custom%get_solution()
        if (any(shape(expected) /= shape(actual))) error stop "sparse samples"
        do sample = 1,size(actual,1)
            call check_close("spatial sparse BDF",actual(sample,:), &
                expected(sample,:),1.0d-7)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_pendulum()
        !! Isotropic inertia, radius one, zero spin about the rod. The mass
        !! center precesses at 2 rad/s with horizontal radius 0.6.
        type(mechanism) :: assembly
        type(rigid_body) :: body(1)
        type(linkage_results) :: history
        type(joint_reaction) :: load
        type(quaternion) :: p
        real(real64) :: center(3), q(7), v(7), position(3,7), speed(3,6)
        real(real64) :: acc(3,6), energy(3), t, radial(3)
        integer :: i

        center = 0.6d0*x - 0.8d0*z
        p = quaternion(0.7d0, x)
        body(1)%frames = [rigid_pose(-matmul(transpose(p%to_matrix()),center))]
        call assembly%initialize( &
            body, &
            [joint(spherical_joint,0,1)], &
            [rigid_pose()], &
            -6.4d0*z &
        )
        q = [center, p%to_array()]
        v = [1.2d0*y, quaternion_rate(p, 2.0d0*z + 1.6d0*center)]
        call integrate(assembly, q, v, history)
        position = history%body_position(1)
        speed = history%body_velocity(1)
        acc = history%body_acceleration(1)
        energy = history%kinetic_energy() + history%potential_energy()
        do i = 1, 3
            t = 0.05d0*(i-1)
            radial = cos(2*t)*x + sin(2*t)*y
            center = 0.6d0*radial - 0.8d0*z
            call check_close("precession", position(i,:3), center, 1.0d-7)
            call check_close("world omega", speed(i,4:6), &
                2.0d0*z + 1.6d0*center, 1.0d-7)
            call check_close("radial acceleration", acc(i,:3), &
                -2.4d0*radial, 1.0d-6)
            call check_close("angular acceleration", acc(i,4:6), &
                1.92d0*(cos(2*t)*y - sin(2*t)*x), 1.0d-6)
            load = history%joint_reaction(1, i)
            call check_close("ball force", load%force, &
                6.4d0*z - 2.4d0*radial, 1.0d-6)
            call check_close("ball couple", load%moment, zero, 1.0d-7)
        end do
        call check_close("conical energy", energy, [-3.68d0,-3.68d0,-3.68d0], &
            1.0d-7)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_free_rotation()
        !! Euler's equations for unequal principal inertias, no joint rows.
        type(mechanism) :: assembly
        type(rigid_body) :: body(1)
        type(linkage_results) :: history
        real(real64) :: acc(3,6), q(7), v(7)

        body(1)%inertia(2,2) = 2.0d0
        body(1)%inertia(3,3) = 2.5d0
        call assembly%initialize(body, [joint ::], [rigid_pose ::], zero)
        q = [zero, 1.0d0, zero]
        v = [zero, 0.0d0, 0.5d0, 1.0d0, 1.5d0]
        call integrate(assembly, q, v, history)
        acc = history%body_acceleration(1)
        call check_close("Euler acceleration", acc(1,4:6), &
            [-3.0d0, 2.25d0, -0.8d0])
        call check_close("free rotation energy", history%kinetic_energy(), &
            [15.75d0, 15.75d0, 15.75d0], 1.0d-7)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_hinge()
        !! A vertical hinge supports an offset mass at rest. The hinge must
        !! resist bending but cannot supply a moment about the vertical axis.
        type(mechanism) :: assembly
        type(rigid_body) :: body(1)
        type(rigid_pose) :: pivot(1)
        type(linkage_results) :: history
        type(joint_reaction) :: load
        type(quaternion) :: p
        real(real64) :: q(7), angle(3)

        pivot(1)%position = x + z
        pivot(1)%orientation = quaternion(0.4d0, z)
        body(1)%frames = [rigid_pose(-x)]
        p = quaternion(acos(0.0d0), z)
        q = [x+y+z, -p%to_array()]
        call assembly%initialize(body, [joint(revolute_joint,0,1)], pivot, -z)
        call integrate(assembly, q, 0.0d0*q, history)
        angle = history%joint_angle(1)
        call check_close("hinge offset", angle, &
            [1.0d0,1.0d0,1.0d0]*(acos(0.0d0)-0.4d0))
        load = history%joint_reaction(1, 3)
        call check_close("bearing bending", load%moment, x)
        load = history%joint_reaction(1, 3, local=.true.)
        call check_close("moving bearing axes", load%moment, -y)
        load = history%joint_reaction(1, 3, on_a=.true.)
        call check_close("support moment", load%moment, -x)
        call check_close("support force", load%force, -z)
        load = history%joint_reaction(1, 3, about_com=.true.)
        call check_close("balanced central moment", load%moment, zero)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_closed_loop()
        !! Two links meet above the midpoint of two fixed spherical supports.
        type(mechanism) :: assembly
        type(rigid_body) :: bodies(2)
        type(joint) :: edges(3)
        type(linkage_results) :: history
        type(joint_reaction) :: a, b
        real(real64) :: q(14), position(3,7)
        type(spatial_mechanism) :: model
        type(variational_integrator) :: vi
        type(ode_results) :: raw
        real(real64), allocatable :: dense(:,:), band(:,:)
        real(real64), parameter :: grid(3) = [0.0d0,0.01d0,0.02d0]
        integer :: i

        bodies(1)%frames = [rigid_pose(-x-y), rigid_pose(x+y)]
        bodies(2)%frames = [rigid_pose(x-y), rigid_pose(y-x)]
        edges(1) = joint(spherical_joint,0,1)
        edges(2) = joint(spherical_joint,1,2,2,2)
        edges(3) = joint(spherical_joint,2,0,1,2)
        call assembly%initialize( &
            bodies, &
            edges, &
            [rigid_pose(-2.0d0*x), rigid_pose(2.0d0*x)], &
            -9.81d0*z &
        )
        q = [y-x, 1.0d0, zero, y+x, 1.0d0, zero]
        call integrate(assembly, q, 0.0d0*q, history)
        position = history%body_position(1)
        if (position(3,3) >= -0.01d0) error stop "loop did not swing"
        a = history%joint_reaction(2, 3, on_a=.true.)
        b = history%joint_reaction(2, 3)
        call check_close("internal balance", a%force, -b%force)

        ! Compare both GGL multiplier blocks, including the norm rows.
        call model%initialize(assembly)
        vi%linear_solver = VI_DENSE
        call vi%solve(model, grid, [q,0.0d0*q])
        raw = vi%get_ode_results()
        dense = raw%to_matrix()
        vi%linear_solver = VI_BANDED
        call vi%solve(model, grid, [q,0.0d0*q])
        raw = vi%get_ode_results()
        band = raw%to_matrix()
        do i = 1, size(grid)
            call check_close("spatial loop graph solve", band(i,:), &
                dense(i,:), 1.0d-10)
        end do
    end subroutine
end program
