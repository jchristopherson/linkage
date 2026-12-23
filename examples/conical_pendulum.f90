! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program conical_pendulum
    !! Integrate a freely precessing rigid pendulum for two revolutions.
    use iso_fortran_env, only : real64
    use linkage, only : rigid_body, rigid_pose, mechanism, joint, &
        spherical_joint, spatial_mechanism, quaternion, quaternion_rate, &
        configure_spatial_dae, linkage_results
    use diffeq, only : ggl_container, bdf, ode_callback_error
    use fplot_core, only : plot_2d, plot_axis, multiplot, color, &
        GNUPLOT_TERMINAL_PNG, CLR_NAVY, CLR_TEAL, CLR_ORANGE, CLR_PURPLE
    implicit none
    integer, parameter :: n = 721
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]
    real(real64), parameter :: center(3) = [0.6d0, 0.0d0, -0.8d0]
    type(rigid_body) :: body(1)
    type(mechanism) :: assembly
    type(spatial_mechanism) :: model
    type(ggl_container) :: dae
    type(bdf) :: solver
    type(ode_callback_error) :: err
    type(linkage_results) :: history
    type(quaternion) :: p
    real(real64), allocatable, dimension(:) :: state
    real(real64) :: time(n), omega(3), pose(n,7), angle(n,2), force(n,3)
    type(multiplot) :: angles, reactions
    type(plot_2d), target :: panel(5)
    class(plot_axis), pointer :: axis
    character(28), parameter :: titles(5) = [character(28) :: &
        "Inclination from downward", "Azimuth from +x", &
        "Support load: x", "Support load: y", "Support load: z"]
    type(color), parameter :: colors(5) = [CLR_TEAL, CLR_NAVY, &
        CLR_NAVY, CLR_ORANGE, CLR_PURPLE]
    integer :: i

    ! With the initial body axes aligned to the world, the body attachment
    ! at -center coincides with the ground pivot at the origin.
    body(1)%frames = [rigid_pose(-center)]
    call assembly%initialize( &
        body, &
        [joint(spherical_joint, 0, 1)], &
        [rigid_pose()], &
        -6.4d0*z &
    )
    call model%initialize(assembly)
    call configure_spatial_dae(model, dae)
    allocate(state(dae%get_state_count()))
    state = 0.0d0
    p = quaternion([1.0d0, 0.0d0, 0.0d0, 0.0d0])
    state(1:7) = [center, p%to_array()]

    ! Remove the spin along the pivot-to-center line from a 2 rad/s
    ! rotation about world z. This preserves the tangential velocity.
    omega = 2.0d0*z + 1.6d0*center
    state(8:10) = [0.0d0, 1.2d0, 0.0d0]
    state(11:14) = quaternion_rate(p, omega)
    call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
    if (err%error_flag /= 0) error stop "Multiplier initialization failed"
    if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-10, &
        args=model)) error stop "Inconsistent pendulum state"

    time = [(2.0d0*pi*(i-1)/(n-1), i=1,n)]
    call solver%set_absolute_tolerance(1.0d-9)
    call solver%set_relative_tolerance(1.0d-9)
    call solver%solve(dae, time, state, args=model, err=err)
    if (err%error_flag /= 0) error stop "Pendulum integration failed"
    call history%initialize(model, solver%get_ode_results())
    if (history%count() /= n) error stop "Incomplete pendulum history"
    time = history%time()
    pose = history%body_position(1)
    force = history%joint_force_history(1, on_a=.true.)

    ! A spherical joint has no unique hinge angle. Measure the direction
    ! of the pendulum, not the spin of the body about that direction.
    angle(:,1) = atan2(hypot(pose(:,1), pose(:,2)), -pose(:,3))
    angle(:,2) = atan2(pose(:,2), pose(:,1))
    do i = 2, n
        angle(i,2) = angle(i,2) - 2.0d0*pi * &
            nint((angle(i,2) - angle(i-1,2))/(2.0d0*pi))
    end do
    angle = angle * (180.0d0/pi)

    call angles%initialize( &
        2, 1, GNUPLOT_TERMINAL_PNG, width=1100, height=720, &
        fname="pendulum_angles.png" &
    )
    call reactions%initialize( &
        3, 1, GNUPLOT_TERMINAL_PNG, width=1100, height=1000, &
        fname="pendulum_reactions.png" &
    )
    call angles%set_font_size(14)
    call reactions%set_font_size(14)
    do i = 1, size(panel)
        call panel(i)%initialize()
        call panel(i)%set_title(trim(titles(i)))
        call panel(i)%set_x_axis_title("Time (s)")
        axis => panel(i)%get_x_axis()
        call axis%set_autoscale(.false.)
        call axis%set_limits(time(1), time(n))
        ! Avoid magnifying solver noise in the two constant signals.
        axis => panel(i)%get_y_axis()
        call axis%set_autoscale(.false.)
        select case (i)
        case (1)
            call axis%set_limits(30.0d0, 45.0d0)
        case (2)
            call axis%set_limits(0.0d0, 750.0d0)
        case (3,4)
            call axis%set_limits(-3.0d0, 3.0d0)
        case (5)
            call axis%set_limits(-8.0d0, 0.0d0)
        end select
    end do
    do i = 1, 2
        call panel(i)%set_y_axis_title("Angle (degrees)")
        call panel(i)%push(time, angle(:,i), lw=3.0, lc=colors(i))
        call angles%set(i, 1, panel(i))
    end do
    do i = 1, 3
        call panel(i+2)%set_y_axis_title("Force (N)")
        call panel(i+2)%push(time, force(:,i), lw=3.0, lc=colors(i+2))
        call reactions%set(i, 1, panel(i+2))
    end do
    call angles%draw()
    call reactions%draw()
end program
