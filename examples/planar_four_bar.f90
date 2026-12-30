! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program planar_four_bar
    !! Follow the upper assembly of a crank-rocker through one revolution.
    use iso_fortran_env, only : real64
    use linkage, only : rigid_body, rigid_pose, mechanism, joint, &
        revolute_joint, planar_mechanism, linkage_newton_solver, SOLVE_SUCCESS
    use fplot_core, only : plot_2d, multiplot, color, GNUPLOT_TERMINAL_PNG, &
        CLR_TEAL, CLR_NAVY, CLR_ORANGE, CLR_PURPLE
    implicit none
    integer, parameter :: n = 361
    integer, parameter :: free(8) = [1, 2, 4, 5, 6, 7, 8, 9]
    real(real64), parameter :: pi = acos(-1.0d0), period = 2.0d0
    real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]
    type(rigid_body) :: bodies(3)
    type(rigid_pose) :: ground(2)
    type(joint) :: joints(4)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(linkage_newton_solver) :: solver
    character(17), parameter :: titles(4) = [character(17) :: &
        "Ground to crank", "Crank to coupler", &
        "Coupler to rocker", "Rocker to ground"]
    type(color), parameter :: colors(4) = [CLR_NAVY, CLR_ORANGE, &
        CLR_TEAL, CLR_PURPLE]
    type(plot_2d) :: path, panels(4)
    type(multiplot) :: angles
    real(real64) :: q(9), time(n), point(n,2), angle(n,4)
    integer :: i, status

    ! Body origins are the midpoints. Lengths in metres: crank 1, coupler
    ! and rocker 3 each, fixed pivots 4 apart. No loads enter this sweep.
    ground(2)%position = 4.0d0*x
    bodies(1)%frames = [rigid_pose(-0.5d0*x), rigid_pose(0.5d0*x)]
    bodies(2)%frames = [rigid_pose(-1.5d0*x), rigid_pose(1.5d0*x)]
    bodies(3)%frames = bodies(2)%frames
    joints(1) = joint(revolute_joint, 0, 1, 1, 1)
    joints(2) = joint(revolute_joint, 1, 2, 2, 1)
    joints(3) = joint(revolute_joint, 2, 3, 2, 2)
    joints(4) = joint(revolute_joint, 3, 0, 1, 2)
    call assembly%initialize(bodies, joints, ground, 0.0d0*x)
    call model%initialize(assembly)

    ! At zero crank angle the two long links form an equilateral triangle
    ! with the remaining span. Reuse each solution to stay on this branch.
    q = [0.5d0, 0.0d0, 0.0d0, &
        1.75d0, 0.75d0*sqrt(3.0d0), pi/3.0d0, &
        3.25d0, 0.75d0*sqrt(3.0d0), 2.0d0*pi/3.0d0]
    do i = 1, n
        time(i) = period * (i - 1) / (n - 1)
        q(3) = 2.0d0 * pi * time(i) / period
        call solver%solve(model, q, free, status)
        if (status /= SOLVE_SUCCESS) error stop "Four-bar closure failed"
        point(i,:) = q(4:5)
        ! Signed relative rotations from body A to B, without wrapping.
        angle(i,:) = [q(3), q(6)-q(3), q(9)-q(6), -q(9)] * (180.0d0/pi)
    end do
    if (norm2(point(n,:) - point(1,:)) > 1.0d-10) &
        error stop "Coupler did not return to its starting point"

    call path%initialize(GNUPLOT_TERMINAL_PNG, "coupler_curve.png")
    call path%set_window_size(900, 760)
    call path%set_font_size(14)
    call path%set_title("Coupler midpoint")
    call path%set_x_axis_title("x (m)")
    call path%set_y_axis_title("y (m)")
    call path%set_square_axes(.true.)
    call path%push(point(:,1), point(:,2), lw=3.0, lc=CLR_TEAL)
    call path%draw()

    call angles%initialize( &
        4, &
        1, &
        GNUPLOT_TERMINAL_PNG, &
        width=1100, &
        height=1400, &
        fname="joint_angles.png" &
    )
    call angles%set_font_size(14)
    do i = 1, size(panels)
        call panels(i)%initialize()
        call panels(i)%set_title(trim(titles(i)))
        call panels(i)%set_x_axis_title("Time (s)")
        call panels(i)%set_y_axis_title("Angle (degrees)")
        call panels(i)%push(time, angle(:,i), lw=3.0, lc=colors(i))
        call angles%set(i, 1, panels(i))
    end do
    call angles%draw()
end program
