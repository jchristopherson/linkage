! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_planar_slider_tests
    use iso_fortran_env, only : real64
    use linkage
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
    real(real64), parameter :: y(3) = [0.0d0,1.0d0,0.0d0]
    real(real64), parameter :: z(3) = [0.0d0,0.0d0,1.0d0]
    real(real64), parameter :: zero(3) = 0.0d0
    character(16) :: scenario

    call get_command_argument(1,scenario)
    if (scenario == "invalid_axes") call invalid_axes()
    call slider_crank()
    call moving_guide()
    call assembly_coordinates()
    call driven_slider()
    call finish_tests()
contains
    subroutine slider_crank()
        type(rigid_body) :: bodies(3)
        type(rigid_pose) :: ground(2)
        type(joint) :: edges(4)
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(linkage_newton_solver) :: solver
        type(variational_integrator) :: vi
        type(linkage_results) :: bdf_history, vi_history
        type(linkage_solve_status) :: code
        type(constraint_row), allocatable :: map(:)
        type(quaternion) :: axis
        real(real64) :: q(9), g(8), theta, slide, tip(2), beta
        real(real64), allocatable :: initial(:), speed(:), p(:,:), pv(:,:), drift(:,:)
        integer :: i, status

        axis = quaternion(pi/2,y)
        bodies(1)%frames = [rigid_pose(-0.5d0*x),rigid_pose(0.5d0*x)]
        bodies(2)%frames = [rigid_pose(-x),rigid_pose(x)]
        bodies(3)%frames = [rigid_pose(),rigid_pose(zero,axis)]
        ground(2) = rigid_pose(zero,axis)
        edges = [joint(revolute_joint,0,1,1,1), &
            joint(revolute_joint,1,2,2,1), joint(revolute_joint,2,3,2,1), &
            joint(prismatic_joint,0,3,2,2)]
        call assembly%initialize(bodies, edges, ground, zero)
        call model%initialize(assembly)
        map = model%constraint_map()
        if (map(7)%joint_kind /= prismatic_joint .or. .not.map(7)%is_length .or. &
            map(8)%is_length) error stop "slider constraint metadata"
        q = [0.5d0,0.0d0,0.0d0,2.0d0,0.0d0,0.0d0,3.0d0,0.0d0,0.0d0]
        do i = 0, 72
            theta = 2*pi*i/72
            q(3) = theta
            call solver%solve(model, q, [1,2,4,5,6,7,8,9], status)
            if (status /= SOLVE_SUCCESS) error stop "slider-crank closure"
            slide = cos(theta) + sqrt(4.0d0-sin(theta)**2)
            tip = [cos(theta),sin(theta)]
            call model%constraints(q,g)
            call check_close("slider-crank constraints",g,0*g,1.0d-10)
            call check_close("slider-crank analytic position", &
                [q(7),q(8),q(4),q(5)], &
                [slide,0.0d0,(tip(1)+slide)/2,tip(2)/2],1.0d-9)
        end do
        theta = 0.4d0
        slide = cos(theta) + sqrt(4.0d0-sin(theta)**2)
        beta = atan2(-sin(theta),slide-cos(theta))
        call solver%assemble(assembly,model,[theta,beta-theta,-beta,slide], &
            [1],[theta],[1.0d0],initial,speed,status)
        if (status /= SOLVE_SUCCESS) error stop "slider-crank assembly"
        call check_close("assembled crank position",initial(7:8),[slide,0.0d0],1.0d-9)
        call solve_linkage(model,[0.0d0,0.01d0,0.02d0],initial,speed, &
            bdf_history,code)
        if (code%code /= SOLVE_SUCCESS) error stop "slider-crank BDF"
        call solve_linkage(model,[0.0d0,0.01d0,0.02d0],initial,speed, &
            vi_history,code,method=LINKAGE_METHOD_VARIATIONAL,substeps=20)
        if (code%code /= SOLVE_SUCCESS) error stop "slider-crank variational"
        p = bdf_history%body_position(3)
        pv = vi_history%body_position(3)
        call check_close("slider-crank integrators",p(:,1),pv(:,1),1.0d-5)
        drift = vi_history%constraint_error()
        call check_close("slider-crank integration drift",maxval(drift,dim=1), &
            [0.0d0,0.0d0],1.0d-8)
        vi%linear_solver = VI_BANDED
        vi%substeps = 20
        call vi%solve(model,[0.0d0,0.01d0,0.02d0],[initial,speed],status)
        if (status /= VI_SUCCESS) error stop "slider-crank banded variational"
        call vi_history%initialize(model,vi%get_ode_results())
        pv = vi_history%body_position(3)
        call check_close("slider-crank banded integrator",p(:,1),pv(:,1),1.0d-5)
    end subroutine

    subroutine moving_guide()
        use diffeq, only : bdf, ggl_container, ode_callback_error
        use linalg, only : csr_matrix, csr_to_dense
        type(rigid_body) :: bodies(2)
        type(joint) :: edges(1)
        type(force_element) :: elements(4)
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(planar_revolute_joint) :: direct(1)
        type(joint_reaction) :: a, b, local
        type(sparse_linkage_dae) :: sparse
        type(ggl_container) :: dense
        type(bdf) :: integrator
        type(csr_matrix) :: sparse_jac
        type(ode_callback_error) :: err
        type(quaternion) :: axis, axis_b
        real(real64) :: q(6), v(6), d(6), e(6), g(2), gp(2), gm(2)
        real(real64) :: jac(2,6), jp(2,6), jm(2,6), curve(2)
        real(real64) :: value, grad(6), gradp(6), gradm(6), vp, vm, mixed
        real(real64) :: force(6), expected(6), lambda(2), axis_world(2), delta(2)
        real(real64) :: tangent(6,6), fp(6), fm(6), rotation(3,3)
        real(real64) :: state(16), rhs_p(16), rhs_m(16)
        real(real64), allocatable :: matrix(:,:)
        real(real64), parameter :: h = 1.0d-5
        integer :: i

        axis = quaternion(pi/2,y)
        axis_b = quaternion(-0.3d0,z)*axis
        bodies(1)%center_of_mass = [0.2d0,-0.1d0,0.0d0]
        bodies(1)%frames = [rigid_pose([0.3d0,0.4d0,0.0d0],axis)]
        bodies(2)%frames = [rigid_pose([-0.2d0,0.1d0,0.0d0],axis_b)]
        edges(1) = joint(prismatic_joint,1,2)
        elements(1) = force_element(joint_id=1, &
            law=linear_spring(stiffness=3.0d0,rest=-0.2d0))
        elements(2) = force_element(joint_id=1,law=viscous_damper(damping=1.4d0))
        elements(3) = force_element(joint_id=1,law=effort_motor(motor=0.4d0))
        elements(4) = force_element(joint_id=1, &
            law=compliant_stop(limit=0.0d0,stiffness=2.0d0,upper=.false.))
        call assembly%initialize(bodies,edges,[rigid_pose ::],zero,elements)
        call model%initialize(assembly)
        q = [0.7d0,-0.2d0,0.4d0,-0.6d0,0.8d0,-0.3d0]
        v = [0.2d0,-0.4d0,0.7d0,-0.1d0,0.5d0,-0.6d0]
        d = [-0.3d0,0.8d0,-0.5d0,0.4d0,-0.2d0,0.9d0]
        call model%constraints(q,g)
        direct(1) = planar_prismatic_joint(1,2,bodies(1)%frames(1)%position, &
            bodies(2)%frames(1)%position,axis,axis_b)
        call model%initialize(bodies,direct,[0.0d0,0.0d0])
        call model%constraints(q,gp)
        call check_close("direct slider construction",gp,g)
        call model%initialize(assembly)
        e = q
        e(6) = e(3)+0.3d0+2*pi
        call model%constraints(e,gp)
        call check_close("slider angle full turn",gp(2:2),[0.0d0],1.0d-12)
        call model%jacobian(q,jac)
        call model%curvature(q,d,v,curve)
        do i = 1, 6
            e = 0.0d0
            e(i) = 1.0d0
            call model%constraints(q+h*e,gp)
            call model%constraints(q-h*e,gm)
            call check_close("slider Jacobian",jac(:,i),(gp-gm)/(2*h),1.0d-9)
        end do
        call model%jacobian(q+h*d,jp)
        call model%jacobian(q-h*d,jm)
        call check_close("slider curvature",curve,matmul((jp-jm)/(2*h),v),1.0d-9)
        call model%joint_coordinate(1,q,value,grad,d,v,mixed)
        call model%joint_coordinate(1,q+h*d,vp,gradp)
        call model%joint_coordinate(1,q-h*d,vm,gradm)
        call check_close("slide coordinate gradient", [dot_product(grad,d)], &
            [(vp-vm)/(2*h)], 1.0d-9)
        call check_close("slide coordinate curvature", [mixed], &
            [dot_product((gradp-gradm)/(2*h),v)],1.0d-9)
        if (value >= 0.0d0) error stop "expected negative slide"
        call model%applied_force(force,q,v)
        call check_close("signed slider elements",force, &
            (-3*(value+0.2d0)-1.4d0*dot_product(grad,v)+0.4d0-2*value)*grad,1.0d-10)
        call model%velocity_jacobian(q,v,0.0d0,tangent)
        do i = 1, 6
            e = 0.0d0
            e(i) = 1.0d0
            call model%applied_force(fp,q,v+h*e)
            call model%applied_force(fm,q,v-h*e)
            call check_close("slider load velocity Jacobian",tangent(:,i), &
                (fp-fm)/(2*h),1.0d-9)
        end do
        lambda = [2.0d0,-0.7d0]
        expected = -matmul(transpose(jac),lambda)
        a = recover_joint_reaction(model,1,q,lambda,on_a=.true.,about_com=.true.)
        b = recover_joint_reaction(model,1,q,lambda,about_com=.true.)
        call check_close("guide reaction virtual work", &
            [a%force(1:2),a%moment(3),b%force(1:2),b%moment(3)],expected,1.0d-10)
        a = recover_joint_reaction(model,1,q,lambda,on_a=.true.)
        b = recover_joint_reaction(model,1,q,lambda)
        local = recover_joint_reaction(model,1,q,lambda,on_a=.true.,local=.true.)
        rotation = matmul(rotate_z(q(3)),axis%to_matrix())
        call check_close("slider local reaction",local%force, &
            matmul(transpose(rotation),a%force),1.0d-10)
        call model%slide_geometry(1,q,axis_world,delta)
        call check_close("slider action reaction",a%force+b%force,zero)
        call check_close("slider wrench balance", &
            [a%moment(3)+b%moment(3)+delta(1)*b%force(2)-delta(2)*b%force(1)], &
            [0.0d0],1.0d-10)
        call configure_planar_dae(model,dense)
        call configure_sparse_bdf(model,sparse,integrator)
        state = [q,v,lambda,0.3d0,-0.1d0]
        call sparse%compute_sparse_jacobian(0.0d0,state,sparse_jac,args=model,err=err)
        if (err%error_flag /= 0) error stop "slider sparse Jacobian"
        matrix = csr_to_dense(sparse_jac)
        do i = 1, 16
            state(i) = state(i)+h
            call dense%compute_rhs(0.0d0,state,rhs_p,args=model,err=err)
            if (err%error_flag /= 0) error stop "slider positive RHS"
            state(i) = state(i)-2*h
            call dense%compute_rhs(0.0d0,state,rhs_m,args=model,err=err)
            if (err%error_flag /= 0) error stop "slider negative RHS"
            state(i) = state(i)+h
            call check_close("slider sparse Jacobian",matrix(:,i), &
                (rhs_p-rhs_m)/(2*h),1.0d-6)
        end do
    end subroutine

    subroutine assembly_coordinates()
        type(rigid_body) :: body(1)
        type(rigid_pose) :: ground(1)
        type(joint) :: edge(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(linkage_newton_solver) :: solver
        type(quaternion) :: axis
        real(real64), allocatable :: q(:), v(:)
        integer :: reverse, status

        axis = quaternion(pi/2,y)
        ground(1) = rigid_pose(zero,axis)
        body(1)%frames = [rigid_pose(zero,axis)]
        do reverse = 0, 1
            edge(1) = joint(prismatic_joint,reverse,1-reverse)
            call assembly%initialize(body,edge,ground,zero)
            call solver%assemble(assembly,model,[-0.7d0],[1],[-0.8d0], &
                [0.3d0],q,v,status)
            if (status /= SOLVE_SUCCESS) error stop "planar slider assembly"
            call check_close("assembled signed slide",q, &
                [merge(-0.8d0,0.8d0,reverse==0),0.0d0,0.0d0],1.0d-10)
            call check_close("assembled slide speed",v, &
                [merge(0.3d0,-0.3d0,reverse==0),0.0d0,0.0d0],1.0d-10)
        end do
    end subroutine

    subroutine driven_slider()
        type(rigid_body) :: body(1)
        type(rigid_pose) :: ground(1)
        type(joint) :: edge(1)
        type(motion_constraint) :: drive(1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(spatial_mechanism) :: space
        type(linkage_results) :: history
        type(linkage_solve_status) :: status
        type(joint_reaction) :: reaction
        real(real64), parameter :: times(3) = [0.0d0,0.05d0,0.1d0]
        real(real64), allocatable :: positions(:,:), acc(:,:), drift(:,:)
        integer :: method

        ground(1) = rigid_pose(zero,quaternion(pi/2,y))
        body(1)%frames = ground
        body(1)%mass = 2.0d0
        edge(1) = joint(prismatic_joint,0,1)
        drive(1)%joint_id = 1
        drive(1)%profile => slide_profile
        call assembly%initialize(body,edge,ground,-9.81d0*y,motions=drive)
        call model%initialize(assembly)
        do method = 1, 2
            if (method == 1) then
                call solve_linkage(model,times,[-0.5d0,0.0d0,0.0d0], &
                    [1.0d0,0.0d0,0.0d0],history,status)
            else
                call solve_linkage(model,times,[-0.5d0,0.0d0,0.0d0], &
                    [1.0d0,0.0d0,0.0d0],history,status, &
                    method=LINKAGE_METHOD_VARIATIONAL,substeps=20)
            end if
            if (status%code /= SOLVE_SUCCESS) error stop "driven planar slider"
            positions = history%body_position(1)
            acc = history%body_acceleration(1)
            drift = history%constraint_error()
            call check_close("driven slider position",positions(:,1), &
                -0.5d0+times+times**2,1.0d-6)
            call check_close("planar slide history",history%joint_slide(1), &
                -0.5d0+times+times**2,1.0d-6)
            call check_close("driven slider acceleration",acc(:,1), &
                [2.0d0,2.0d0,2.0d0],1.0d-6)
            call check_close("driven slider effort",history%element_effort(1), &
                [4.0d0,4.0d0,4.0d0],1.0d-6)
            call check_close("driven slider drift",maxval(drift,dim=1), &
                [0.0d0,0.0d0],1.0d-6)
            reaction = history%joint_reaction(1,2)
            call check_close("driven slider reaction",reaction%force, &
                [0.0d0,19.62d0,0.0d0],1.0d-6)
        end do
        call space%initialize(assembly)
        call solve_linkage(space,times,[-0.5d0,0.0d0,0.0d0,1.0d0,zero], &
            [1.0d0,0.0d0,0.0d0,0.0d0,zero],history,status)
        if (status%code /= SOLVE_SUCCESS) error stop "driven spatial slider"
        call check_close("spatial slide history",history%joint_slide(1), &
            -0.5d0+times+times**2,1.0d-6)
        call check_close("spatial slider effort",history%element_effort(1), &
            [4.0d0,4.0d0,4.0d0],1.0d-6)
    end subroutine

    function slide_profile(t) result(target)
        real(real64), intent(in) :: t
        real(real64) :: target(3)
        target = [-0.5d0+t+t*t,1.0d0+2*t,2.0d0]
    end function

    subroutine invalid_axes()
        type(rigid_body) :: body(1)
        type(planar_revolute_joint) :: edge(1)
        type(planar_mechanism) :: model
        edge(1) = planar_prismatic_joint(0,1,zero,zero, &
            quaternion(pi/2,y),quaternion(-pi/2,y))
        call model%initialize(body,edge,[0.0d0,0.0d0])
        error stop "invalid slider axes accepted"
    end subroutine
end program
