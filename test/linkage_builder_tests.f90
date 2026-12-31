! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program linkage_builder_tests
    use iso_fortran_env, only : real64
    use linkage
    use test_support, only : check_close, finish_tests
    implicit none
    real(real64), parameter :: pi = acos(-1.0d0)
    character(16) :: scenario

    call get_command_argument(1,scenario)
    if (scenario == "inertia") call missing_inertia()
    call parallelogram()
    call slider_crank()
    call offset_guide()
    call loads_and_drivers()
    call dimensioned_four_bar()
    call dimensioned_guide()
    call fixed_point_positions()
    call partial_and_conflicting()
    call finish_tests()
contains
    subroutine parallelogram()
        type(planar_drawn_builder) :: builder
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        real(real64), allocatable :: q(:), v(:), g(:)
        real(real64) :: value, gradient(9)
        integer :: o, a, b, c, crank, coupler, rocker, joints(4), i, status

        o = builder%add_point([0.0d0,0.0d0])
        a = builder%add_point([0.6d0,0.8d0])
        b = builder%add_point([2.6d0,0.8d0])
        c = builder%add_point([2.0d0,0.0d0])
        crank = builder%add_link([o,a],1.0d0)
        coupler = builder%add_link([a,b],2.0d0)
        rocker = builder%add_link([c,b],1.0d0)
        joints(1) = builder%add_revolute(PLANAR_GROUND,crank,o)
        joints(2) = builder%add_revolute(crank,coupler,a)
        joints(3) = builder%add_revolute(coupler,rocker,b)
        joints(4) = builder%add_revolute(rocker,PLANAR_GROUND,c)

        call builder%build(assembly,model,q,v,status)
        if (status /= SOLVE_SUCCESS) error stop "parallelogram build"
        allocate(g(model%constraint_count()))
        call model%constraints(q,g)
        call check_close("drawn closure",g,0*g,1.0d-12)
        call check_close("drawn crank pose",q(1:3), &
            [0.3d0,0.4d0,atan2(0.8d0,0.6d0)],1.0d-12)
        call check_close("drawn rest",v,0*v)
        do i = 1, 4
            call model%joint_coordinate(joints(i),q,value,gradient)
            call check_close("drawn joint angle",[value],[0.0d0],1.0d-12)
        end do
        associate (body => assembly%get_body(coupler))
            call check_close("bar inertia",[body%inertia(3,3)], &
                [2.0d0*4.0d0/12.0d0],1.0d-12)
        end associate

        ! A parallelogram keeps the coupler level and matches the crank rate.
        call builder%build(assembly,model,q,v,status,[joints(1)],[2.0d0])
        if (status /= SOLVE_SUCCESS) error stop "parallelogram rates"
        call check_close("parallelogram rates",v, &
            [-0.8d0,0.6d0,2.0d0,-1.6d0,1.2d0,0.0d0,-0.8d0,0.6d0,2.0d0], &
            1.0d-10)

        ! Moving points changes the next build.
        call builder%set_point(a,[0.0d0,1.0d0])
        call builder%set_point(b,[2.0d0,1.0d0])
        call builder%build(assembly,model,q,v,status)
        call check_close("moved point",q(1:3),[0.0d0,0.5d0,pi/2],1.0d-12)
    end subroutine

    subroutine slider_crank()
        type(planar_drawn_builder) :: builder
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        real(real64), allocatable :: q(:), v(:), g(:)
        integer :: o, a, b, crank, rod, block, pin, slide, status

        o = builder%add_point([0.0d0,0.0d0])
        a = builder%add_point([0.0d0,1.0d0])
        b = builder%add_point([sqrt(3.0d0),0.0d0])
        crank = builder%add_link([o,a],1.0d0)
        rod = builder%add_link([a,b],1.0d0)
        block = builder%add_link([b],1.0d0,inertia=0.1d0)
        pin = builder%add_revolute(PLANAR_GROUND,crank,o)
        pin = builder%add_revolute(crank,rod,a)
        pin = builder%add_revolute(rod,block,b)
        slide = builder%add_slider(PLANAR_GROUND,block,b,0.0d0)
        call builder%build(assembly,model,q,v,status,[1],[1.0d0])
        if (status /= SOLVE_SUCCESS) error stop "slider-crank build"
        allocate(g(model%constraint_count()))
        call model%constraints(q,g)
        call check_close("slider-crank closure",g,0*g,1.0d-10)
        call check_close("slider-crank speed",v(7:9), &
            [-1.0d0,0.0d0,0.0d0],1.0d-10)
    end subroutine

    subroutine offset_guide()
        !! A tilted guide carried by a rotating link, with an offset mass.
        type(planar_drawn_builder) :: builder
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        real(real64), allocatable :: q(:), v(:), g(:)
        real(real64) :: value, gradient(6)
        integer :: o, p, s, arm, block, pin, slide, status

        o = builder%add_point([1.0d0,1.0d0])
        p = builder%add_point([1.0d0,3.0d0])
        s = builder%add_point([1.5d0,2.0d0])
        arm = builder%add_link([o,p],1.0d0,center_of_mass=[1.2d0,1.5d0])
        block = builder%add_link([s],1.0d0,inertia=0.1d0)
        pin = builder%add_revolute(PLANAR_GROUND,arm,o)
        slide = builder%add_slider(arm,block,s,pi/4)
        call builder%build(assembly,model,q,v,status,[slide,pin], &
            [1.0d0,0.0d0])
        if (status /= SOLVE_SUCCESS) error stop "offset guide build"
        allocate(g(model%constraint_count()))
        call model%constraints(q,g)
        call check_close("offset guide closure",g,0*g,1.0d-10)
        call check_close("offset mass center",q(1:2),[1.2d0,1.5d0],1.0d-12)
        call model%joint_coordinate(slide,q,value,gradient)
        call check_close("drawn slide",[value],[0.0d0],1.0d-12)
        call check_close("tilted slide velocity",v(4:6), &
            [cos(pi/4),sin(pi/4),0.0d0],1.0d-10)
    end subroutine

    subroutine loads_and_drivers()
        type(planar_drawn_builder) :: builder
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(linkage_results) :: history
        type(linkage_solve_status) :: code
        real(real64), allocatable :: q(:), v(:), force(:), effort(:)
        integer :: o, a, top, link, pin, spring, hinge, drive, status

        o = builder%add_point([0.0d0,0.0d0])
        a = builder%add_point([1.0d0,0.0d0])
        top = builder%add_point([0.0d0,1.0d0])
        link = builder%add_link([o,a],1.0d0)
        pin = builder%add_revolute(PLANAR_GROUND,link,o)
        spring = builder%add_spring(PLANAR_GROUND,top,link,a,10.0d0)
        hinge = builder%add_joint_force(pin,linear_spring(stiffness=5.0d0))
        call builder%build(assembly,model,q,v,status)
        allocate(force(size(q)))
        call model%applied_force(force,q,v)
        call check_close("no drawn preload",force,0*force,1.0d-12)

        drive = builder%add_driver(pin,quarter_turn)
        call builder%build(assembly,model,q,v,status)
        if (status /= SOLVE_SUCCESS) error stop "driven build"
        call check_close("driven rate",v,[0.0d0,0.5d0,1.0d0],1.0d-10)
        call solve_linkage(model,[0.0d0,0.1d0],q,v,history,code)
        if (code%code /= SOLVE_SUCCESS) error stop "driven solve"
        effort = history%element_effort(builder%driver_element(drive))
        ! The spring lengthens and both springs resist the driven rotation.
        if (effort(2) <= effort(1)) error stop "driver effort"
    end subroutine

    subroutine dimensioned_four_bar()
        type(planar_dimension_builder) :: builder
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        real(real64), allocatable :: q(:), v(:), g(:), points(:,:)
        integer :: o, a, b, c, crank, coupler, rocker, joint, length, status

        o = builder%add_point([0.1d0,-0.1d0])
        a = builder%add_point([0.5d0,0.9d0])
        b = builder%add_point([2.4d0,1.1d0])
        c = builder%add_point([1.8d0,0.2d0])
        call builder%fix_point(o,[0.0d0,0.0d0])
        call builder%fix_point(c,[2.0d0,0.0d0])
        length = builder%add_distance(o,a,1.0d0)
        length = builder%add_distance(a,b,2.0d0)
        length = builder%add_distance(c,b,1.0d0)
        if (builder%remaining_freedom() /= 1) error stop "crank freedom"
        joint = builder%add_angle(o,a,atan2(0.8d0,0.6d0))
        if (builder%remaining_freedom() /= 0) error stop "full dimensions"

        crank = builder%add_link([o,a],1.0d0)
        coupler = builder%add_link([a,b],2.0d0)
        rocker = builder%add_link([c,b],1.0d0)
        joint = builder%add_revolute(PLANAR_GROUND,crank,o)
        joint = builder%add_revolute(crank,coupler,a)
        joint = builder%add_revolute(coupler,rocker,b)
        joint = builder%add_revolute(rocker,PLANAR_GROUND,c)
        call builder%resolve_points(points,status)
        if (status /= SOLVE_SUCCESS) error stop "four-bar dimensions"
        call check_close("dimensioned points",[points], &
            [0.0d0,0.0d0,0.6d0,0.8d0,2.6d0,0.8d0,2.0d0,0.0d0],1.0d-10)
        call builder%build(assembly,model,q,v,status,[1],[2.0d0])
        if (status /= SOLVE_SUCCESS) error stop "four-bar build"
        allocate(g(model%constraint_count()))
        call model%constraints(q,g)
        call check_close("dimensioned closure",g,0*g,1.0d-10)

        ! Sketching the last joint low selects the crossed branch.
        call builder%set_point(b,[1.0d0,-0.8d0])
        call builder%resolve_points(points,status)
        if (status /= SOLVE_SUCCESS) error stop "crossed branch"
        if (points(2,b) >= 0.0d0) error stop "branch not followed"
        call check_close("crossed lengths", &
            [norm2(points(:,b) - points(:,a)), &
            norm2(points(:,b) - points(:,c))],[2.0d0,1.0d0],1.0d-10)
    end subroutine

    subroutine dimensioned_guide()
        !! A guide and mass center that follow a link sketched off its angle.
        type(planar_dimension_builder) :: builder
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        real(real64), allocatable :: q(:), v(:), points(:,:)
        integer :: o, p, s, arm, block, pin, slide, id, status

        o = builder%add_point([0.0d0,0.0d0])
        p = builder%add_point([1.5d0,1.5d0])
        s = builder%add_point([0.5d0,1.0d0])
        call builder%fix_point(o)
        id = builder%add_distance(o,p,2.0d0)
        id = builder%add_included_angle(s,o,p,-pi/12)
        id = builder%add_offset(s,o,p,0.5d0)
        id = builder%add_y_distance(o,p,sqrt(3.0d0))
        id = builder%add_x_distance(o,p,1.0d0)
        arm = builder%add_link([o,p],1.0d0,local_center=[1.0d0,0.25d0])
        block = builder%add_link([s],1.0d0,inertia=0.1d0)
        pin = builder%add_revolute(PLANAR_GROUND,arm,o)
        slide = builder%add_slider(arm,block,s,pi/2,from_link=.true.)
        call builder%resolve_points(points,status)
        if (status /= SOLVE_SUCCESS) error stop "guide dimensions"
        call check_close("arm end",points(:,p),[1.0d0,sqrt(3.0d0)],1.0d-10)
        call check_close("slider offset",[norm2(points(:,s))], &
            [0.5d0/sin(pi/12)],1.0d-10)
        call check_close("slider direction", &
            [atan2(points(2,s),points(1,s))],[5*pi/12],1.0d-10)
        call builder%build(assembly,model,q,v,status,[slide,pin], &
            [1.0d0,0.0d0])
        if (status /= SOLVE_SUCCESS) error stop "guide build"
        call check_close("local mass center",q(1:2), &
            [0.5d0 - 0.25d0*sqrt(3.0d0)/2, &
            sqrt(3.0d0)/2 + 0.125d0],1.0d-10)
        call check_close("link-relative slide",v(4:5), &
            [cos(5*pi/6),sin(5*pi/6)],1.0d-10)
    end subroutine

    subroutine fixed_point_positions()
        type(planar_dimension_builder) :: builder
        real(real64), allocatable :: points(:,:)
        integer :: a, b, status

        a = builder%add_point([0.0d0,0.0d0])
        b = builder%add_point([1.0d0,0.0d0])
        call builder%fix_point(a)
        call builder%fix_point(b,[3.0d0,0.0d0])
        call builder%resolve_points(points,status)
        if (status /= SOLVE_SUCCESS) error stop "fixed points"
        call check_close("fixed point positions",[points], &
            [0.0d0,0.0d0,3.0d0,0.0d0],1.0d-10)

        call builder%set_point(a,[2.0d0,3.0d0])
        call builder%set_point(b,[4.0d0,0.0d0])
        call builder%resolve_points(points,status)
        if (status /= SOLVE_SUCCESS) error stop "moved fixed points"
        call check_close("moved fixed point positions",[points], &
            [2.0d0,3.0d0,3.0d0,0.0d0],1.0d-10)
    end subroutine

    subroutine partial_and_conflicting()
        type(planar_dimension_builder) :: builder
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        real(real64), allocatable :: q(:), v(:), points(:,:)
        integer :: a, b, c, ab, bc, id, status

        a = builder%add_point([0.0d0,0.0d0])
        b = builder%add_point([1.0d0,0.0d0])
        ab = builder%add_distance(a,b,2.0d0)
        call builder%resolve_points(points,status)
        call check_close("least movement",[points], &
            [-0.5d0,0.0d0,1.5d0,0.0d0],1.0d-10)
        if (builder%remaining_freedom() /= 3) error stop "free motions"

        c = builder%add_point([0.5d0,1.0d0])
        bc = builder%add_distance(b,c,2.0d0)
        id = builder%add_distance(c,a,2.0d0)
        id = builder%add_distance(a,b,2.0d0)
        call builder%resolve_points(points,status)
        if (status /= SOLVE_SUCCESS) error stop "agreeing redundancy"

        call builder%set_dimension(bc,5.0d0)
        call builder%build(assembly,model,q,v,status)
        if (status /= SOLVE_INCONSISTENT) error stop "conflict not reported"
        if (allocated(q)) error stop "conflict produced a state"
        if (builder%remaining_freedom() /= -1) error stop "unsolved freedom"
    end subroutine

    function quarter_turn(t) result(value)
        real(real64), intent(in) :: t
        real(real64) :: value(3)
        value = [t,1.0d0,0.0d0]
    end function

    subroutine missing_inertia()
        type(planar_drawn_builder) :: builder
        integer :: p, link

        p = builder%add_point([0.0d0,0.0d0])
        link = builder%add_link([p],1.0d0)
        error stop "link without inertia accepted"
    end subroutine
end program
