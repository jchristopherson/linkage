! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program planar_slider_crank
    !! Follow one branch of an inline slider-crank through one revolution.
    use iso_fortran_env, only : real64
    use linkage
    use fplot_core, only : plot_2d, GNUPLOT_TERMINAL_PNG, CLR_TEAL
    implicit none
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
    real(real64), parameter :: y(3) = [0.0d0,1.0d0,0.0d0]
    real(real64), parameter :: zero(3) = 0.0d0
    type(rigid_body) :: bodies(3)
    type(rigid_pose) :: ground(2)
    type(joint) :: joints(4)
    type(quaternion) :: slide_axis
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(linkage_newton_solver) :: solver
    type(plot_2d) :: plot
    real(real64) :: q(9), theta, expected
    real(real64) :: angles(73), positions(73)
    integer :: i, status

    ! Crank length 1, connecting rod length 2, slider pin at its center.
    ! Rotate the prismatic attachment's local z onto the world x axis.
    slide_axis = quaternion(pi/2,y)
    ground(2) = rigid_pose(zero,slide_axis)
    bodies(1)%frames = [rigid_pose(-0.5d0*x),rigid_pose(0.5d0*x)]
    bodies(2)%frames = [rigid_pose(-x),rigid_pose(x)]
    bodies(3)%frames = [rigid_pose(),rigid_pose(zero,slide_axis)]
    joints = [joint(revolute_joint,0,1,1,1), &
        joint(revolute_joint,1,2,2,1), joint(revolute_joint,2,3,2,1), &
        joint(prismatic_joint,0,3,2,2)]
    call assembly%initialize(bodies,joints,ground,zero)
    call model%initialize(assembly)

    q = [0.5d0,0.0d0,0.0d0,2.0d0,0.0d0,0.0d0,3.0d0,0.0d0,0.0d0]
    print '(a)', " crank angle (rad)    slider position"
    do i = 0, 72
        theta = 2*pi*i/72
        q(3) = theta
        call solver%solve(model,q,[1,2,4,5,6,7,8,9],status)
        if (status /= SOLVE_SUCCESS) error stop "slider-crank closure failed"
        expected = cos(theta) + sqrt(4.0d0-sin(theta)**2)
        if (abs(q(7)-expected) > 1.0d-9) error stop "unexpected slider position"
        angles(i+1) = theta
        positions(i+1) = q(7)
        print '(2f19.9)', theta, q(7)
    end do
    call plot%initialize(GNUPLOT_TERMINAL_PNG,"slider_crank.png")
    call plot%set_window_size(900,600)
    call plot%set_title("Slider-crank displacement")
    call plot%set_x_axis_title("Crank angle (radians)")
    call plot%set_y_axis_title("Slider position (m)")
    call plot%push(angles,positions,lw=3.0,lc=CLR_TEAL)
    call plot%draw()
end program
