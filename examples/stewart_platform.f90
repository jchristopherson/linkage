! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program stewart_platform
    !! A rigid platform supported by six ideal, massless linear actuators.
    use iso_fortran_env, only : real64
    use linkage
    use lapack, only : dgesvd
    use fplot_core, only : plot_2d, multiplot, color, GNUPLOT_TERMINAL_PNG, &
        CLR_NAVY, CLR_TEAL, CLR_ORANGE, CLR_PURPLE
    implicit none
    integer, parameter :: n = 401
    real(real64), parameter :: pi = acos(-1.0d0), radius = 1.0d0, height = 0.8d0
    real(real64), parameter :: amplitude = 0.01d0
    real(real64), parameter :: frequency(6) = [0.11d0,0.14d0,0.18d0, &
        0.22d0,0.26d0,0.30d0]
    real(real64), parameter :: base_angle(6) = [-10.0d0,250.0d0,110.0d0, &
        10.0d0,230.0d0,130.0d0]*pi/180.0d0
    real(real64), parameter :: top_angle(6) = [-50.0d0,290.0d0,70.0d0, &
        50.0d0,190.0d0,170.0d0]*pi/180.0d0
    real(real64), parameter :: nominal = sqrt(height**2 + &
        2*radius**2*(1-cos(40*pi/180)))
    character(20), parameter :: names(6) = [character(20) :: &
        "Center x", "Center y", "Center z", "Roll", "Pitch", "Yaw"]
    type(color), parameter :: colors(6) = [CLR_NAVY, CLR_TEAL, CLR_ORANGE, &
        CLR_PURPLE, CLR_TEAL, CLR_NAVY]
    type(rigid_body) :: platform(1)
    type(rigid_pose) :: ground(6)
    type(motion_constraint) :: legs(6)
    type(floating_base_state) :: base(1)
    type(mechanism) :: assembly
    type(spatial_mechanism) :: model
    type(linkage_results) :: history
    type(linkage_solve_status) :: result
    type(linkage_newton_solver) :: solver
    type(quaternion) :: orientation
    type(multiplot) :: motion_plot, leg_plot
    type(plot_2d), target :: motion_panel(6), leg_panel(6)
    real(real64), allocatable :: q(:), v(:)
    real(real64) :: time(n), pose(n,7), motion(n,6), length(n,6), drift(n,2)
    real(real64) :: rotation(3,3), arm(3), direction(3), target(3), error
    real(real64) :: jacobian(6,6), singular(6), work(128)
    real(real64) :: unused_u(1,1), unused_v(1,1), min_singular
    character(40) :: title
    integer :: i, j, status, info

    ! A 2 m diameter platform and base; each initial strut is about 1.05 m.
    ! Base pairs (1,4), (3,6), (2,5) connect to platform pairs
    ! (1,2), (3,4), (5,6), without crossing in the initial top view.
    platform(1)%mass = 100.0d0
    platform(1)%inertia = 0.0d0
    platform(1)%inertia(1,1) = 25.0d0
    platform(1)%inertia(2,2) = 25.0d0
    platform(1)%inertia(3,3) = 50.0d0
    allocate(platform(1)%frames(6))
    do i = 1, 6
        ground(i)%position = radius*[cos(base_angle(i)),sin(base_angle(i)),0.0d0]
        platform(1)%frames(i)%position = &
            radius*[cos(top_angle(i)),sin(top_angle(i)),0.0d0]
        legs(i)%body_b = 1
        legs(i)%frame_a = i
        legs(i)%frame_b = i
    end do
    legs(1)%profile => drive1
    legs(2)%profile => drive2
    legs(3)%profile => drive3
    legs(4)%profile => drive4
    legs(5)%profile => drive5
    legs(6)%profile => drive6
    call assembly%initialize(platform, [joint ::], ground, &
        [0.0d0,0.0d0,-9.81d0], motions=legs)

    ! All profiles start at their nominal lengths with zero velocity.
    base(1)%body = 1
    base(1)%pose = rigid_pose([0.0d0,0.0d0,height])
    call solver%assemble(assembly, model, [real(real64) ::], &
        [integer ::], [real(real64) ::], [real(real64) ::], &
        q, v, status, bases=base)
    if (status /= SOLVE_SUCCESS) error stop "Stewart initialization failed"
    time = [(20.0d0*(i-1)/(n-1), i=1,n)]
    call solve_linkage(model, time, q, v, history, result)
    if (result%code /= SOLVE_SUCCESS) then
        print *, "Solve status and backend code:", result%code, result%backend_code
        error stop "Stewart integration failed"
    end if
    pose = history%body_position(1)
    drift = history%constraint_error()
    if (maxval(drift) > 1.0d-6) error stop "Stewart constraint drift"

    ! The three orientations are intrinsic z-y-x (yaw, pitch, roll), not
    ! quaternion components. Positions are world coordinates of the COM.
    motion(:,1:3) = pose(:,1:3)
    error = 0.0d0
    min_singular = huge(1.0d0)
    do i = 1, n
        orientation = quaternion(pose(i,4:7))
        call orientation%normalize()
        rotation = orientation%to_matrix()
        motion(i,4) = atan2(rotation(3,2),rotation(3,3))*180/pi
        motion(i,5) = asin(max(-1.0d0,min(1.0d0,-rotation(3,1))))*180/pi
        motion(i,6) = atan2(rotation(2,1),rotation(1,1))*180/pi
        do j = 1, 6
            arm = matmul(rotation,platform(1)%frames(j)%position)
            direction = pose(i,1:3) + arm - ground(j)%position
            length(i,j) = norm2(direction)
            direction = direction/length(i,j)
            jacobian(j,1:3) = direction
            jacobian(j,4:6) = [arm(2)*direction(3)-arm(3)*direction(2), &
                arm(3)*direction(1)-arm(1)*direction(3), &
                arm(1)*direction(2)-arm(2)*direction(1)]
            target = profile(time(i),j)
            error = max(error,abs(length(i,j)-target(1)))
        end do
        call dgesvd('N', 'N', 6, 6, jacobian, 6, singular, unused_u, 1, &
            unused_v, 1, work, size(work), info)
        if (info /= 0) error stop "Stewart Jacobian SVD failed"
        min_singular = min(min_singular,singular(6))
    end do
    if (error > 1.0d-6) error stop "Stewart actuator tracking failed"
    if (min_singular < 1.0d-4) error stop "Stewart platform near singularity"
    do i = 1, 6
        if (maxval(motion(:,i))-minval(motion(:,i)) < 1.0d-3) &
            error stop "Stewart motion did not excite all six coordinates"
    end do
    print *, "Initial leg length (m):", nominal
    print *, "Peak constraint residual:", maxval(drift)
    print *, "Peak actuator length error (m):", error
    print *, "Minimum actuator Jacobian singular value:", min_singular

    call motion_plot%initialize(3, 2, GNUPLOT_TERMINAL_PNG, &
        width=1200, height=1000, fname="stewart_motion.png")
    call leg_plot%initialize(3, 2, GNUPLOT_TERMINAL_PNG, &
        width=1200, height=1000, fname="stewart_actuators.png")
    call motion_plot%set_font_size(13)
    call leg_plot%set_font_size(13)
    do i = 1, 6
        call motion_panel(i)%initialize()
        call motion_panel(i)%set_title(trim(names(i)))
        call motion_panel(i)%set_x_axis_title("Time (s)")
        if (i <= 3) then
            call motion_panel(i)%set_y_axis_title("Position (m)")
        else
            call motion_panel(i)%set_y_axis_title("Angle (degrees)")
        end if
        call motion_panel(i)%push(time, motion(:,i), lw=2.5, lc=colors(i))
        call motion_plot%set((i-1)/2+1,mod(i-1,2)+1,motion_panel(i))

        call leg_panel(i)%initialize()
        write(title,'("Actuator ",i0," (",f4.2," Hz)")') i, frequency(i)
        call leg_panel(i)%set_title(trim(title))
        call leg_panel(i)%set_x_axis_title("Time (s)")
        call leg_panel(i)%set_y_axis_title("Length (m)")
        call leg_panel(i)%push(time, length(:,i), lw=2.5, lc=colors(i))
        call leg_plot%set((i-1)/2+1,mod(i-1,2)+1,leg_panel(i))
    end do
    call motion_plot%draw()
    call leg_plot%draw()

contains
    function profile(t, leg) result(value)
        real(real64), intent(in) :: t
        integer, intent(in) :: leg
        real(real64) :: value(3), omega
        omega = 2*pi*frequency(leg)
        value = [nominal + amplitude*(1-cos(omega*t)), &
            amplitude*omega*sin(omega*t), amplitude*omega**2*cos(omega*t)]
    end function

    function drive1(t) result(value)
        real(real64), intent(in) :: t
        real(real64) :: value(3)
        value = profile(t,1)
    end function
    function drive2(t) result(value)
        real(real64), intent(in) :: t
        real(real64) :: value(3)
        value = profile(t,2)
    end function
    function drive3(t) result(value)
        real(real64), intent(in) :: t
        real(real64) :: value(3)
        value = profile(t,3)
    end function
    function drive4(t) result(value)
        real(real64), intent(in) :: t
        real(real64) :: value(3)
        value = profile(t,4)
    end function
    function drive5(t) result(value)
        real(real64), intent(in) :: t
        real(real64) :: value(3)
        value = profile(t,5)
    end function
    function drive6(t) result(value)
        real(real64), intent(in) :: t
        real(real64) :: value(3)
        value = profile(t,6)
    end function
end program
