! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program watt_linkage
    !! A two-loop Watt six-bar with five moving links and seven pins.
    use iso_fortran_env, only : real64
    use linkage
    use fplot_core, only : plot_2d, legend, GNUPLOT_TERMINAL_PNG, CLR_NAVY, &
        CLR_TEAL, LEGEND_CENTER, LEGEND_LEFT
    implicit none
    integer, parameter :: n = 201
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: x(3) = [1.0d0,0.0d0,0.0d0]
    real(real64) :: lengths(5), guess(7), phi, f(2), g(2)
    real(real64) :: time(n), coupler(n,3), drift(n,2), force(n,3)
    real(real64), allocatable :: q(:), v(:)
    type(rigid_body) :: bodies(5)
    type(joint) :: pins(7)
    type(rigid_pose) :: ground(2)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(linkage_results) :: history
    type(linkage_solve_status) :: result
    type(linkage_newton_solver) :: solver
    type(plot_2d) :: angles, path
    class(legend), pointer :: key
    integer :: i, status

    ! Initial geometry: A=(0,0), B=(1,0), C=(2.5,3*sqrt(3)/2),
    ! D=(4,0), E=(0.5,0), F=(1.75,3*sqrt(3)/4), G=(0.5,1.5).
    ! Links AB, BC, DC form one loop; E-G-F closes the second.
    f = [1.75d0, 0.75d0*sqrt(3.0d0)]
    g = [0.5d0, 1.5d0]
    phi = atan2(f(2)-g(2), f(1)-g(1))
    lengths = [1.0d0,3.0d0,3.0d0,1.5d0,norm2(f-g)]
    do i = 1, 5
        bodies(i)%mass = 1.0d0
        bodies(i)%inertia(3,3) = lengths(i)**2/12.0d0
        bodies(i)%frames = [rigid_pose(-lengths(i)*x/2), &
            rigid_pose(lengths(i)*x/2)]
    end do
    ! E and F are the midpoints of links 1 and 2.
    bodies(1)%frames = [bodies(1)%frames, rigid_pose()]
    bodies(2)%frames = [bodies(2)%frames, rigid_pose()]
    ground(2)%position = 4.0d0*x
    pins(1) = joint(revolute_joint,0,1,1,1)
    pins(2) = joint(revolute_joint,1,2,2,1)
    pins(3) = joint(revolute_joint,2,3,2,2)
    pins(4) = joint(revolute_joint,3,0,1,2)
    pins(5) = joint(revolute_joint,1,4,3,1)
    pins(6) = joint(revolute_joint,4,5,2,1)
    pins(7) = joint(revolute_joint,5,2,2,3)
    call assembly%initialize(bodies, pins, ground, 0.0d0*x)

    ! Joint-angle guesses select the pictured branch. Only joint 1's
    ! angle and speed are independent; closure determines all others.
    guess = [0.0d0, pi/3, pi/3, -2*pi/3, pi/2, phi-pi/2, pi/3-phi]
    call solver%assemble(assembly, model, guess, [1], [0.0d0], &
        [0.4d0], q, v, status)
    if (status /= SOLVE_SUCCESS) error stop "Watt initialization failed"
    time = [(1.0d0*(i-1)/(n-1), i=1,n)]
    call solve_linkage(model, time, q, v, history, result)
    if (result%code /= SOLVE_SUCCESS) then
        print *, "Solve status and backend code:", result%code, result%backend_code
        error stop "Watt integration failed"
    end if
    drift = history%constraint_error()
    if (maxval(drift) > 1.0d-6) error stop "Watt constraint drift"
    coupler = history%body_position(2)
    force = history%joint_force_history(1)
    print *, "Peak constraint residual:", maxval(drift)
    print *, "Peak pivot force (N):", maxval(norm2(force,dim=2))

    call angles%initialize(GNUPLOT_TERMINAL_PNG, "watt_angles.png")
    call angles%set_title("Watt linkage: input and coupler angles")
    call angles%set_x_axis_title("Time (s)")
    call angles%set_y_axis_title("Angle (degrees)")
    call angles%push(time, history%joint_angle(1)*180/pi, &
        lw=3.0, name="Input joint", lc=CLR_NAVY)
    call angles%push(time, coupler(:,3)*180/pi, &
        lw=3.0, name="Coupler absolute", lc=CLR_TEAL)
    key => angles%get_legend()
    call key%set_is_visible(.true.)
    call key%set_horizontal_position(LEGEND_LEFT)
    call key%set_vertical_position(LEGEND_CENTER)
    call key%set_draw_border(.false.)
    call angles%draw()

    call path%initialize(GNUPLOT_TERMINAL_PNG, "watt_path.png")
    call path%set_title("Watt linkage: coupler midpoint F")
    call path%set_x_axis_title("x (m)")
    call path%set_y_axis_title("y (m)")
    call path%set_square_axes(.true.)
    call path%push(coupler(:,1), coupler(:,2), lw=3.0, lc=CLR_TEAL)
    call path%draw()
end program
