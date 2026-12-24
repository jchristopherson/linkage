! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program compliant_arm
    !! Prescribe the shoulder of a horizontal arm and let a torsional
    !! spring and damper govern the elbow. All quantities use SI units.
    use iso_fortran_env, only : real64
    use linkage, only : rigid_body, rigid_pose, mechanism, joint, &
        revolute_joint, force_element, planar_mechanism, &
        configure_planar_dae, linkage_results
    use diffeq, only : ggl_container, kennedy_carpenter_4, ode_callback_error
    use fplot_core, only : plot_2d, multiplot, color, GNUPLOT_TERMINAL_PNG, &
        CLR_NAVY, CLR_TEAL, CLR_ORANGE, CLR_PURPLE
    implicit none
    integer, parameter :: n = 801
    real(real64), parameter :: pi = acos(-1.0d0), duration = 1.0d0
    real(real64), parameter :: length(2) = [1.0d0, 0.8d0]
    real(real64), parameter :: mass(2) = [2.0d0, 1.0d0]
    real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]
    type(rigid_body) :: bodies(2)
    type(joint) :: pins(2)
    type(force_element) :: elements(3)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(ggl_container) :: dae
    type(kennedy_carpenter_4) :: solver
    type(ode_callback_error) :: err
    type(linkage_results) :: history
    type(multiplot) :: motion, torques, forces
    type(plot_2d) :: panels(11)
    real(real64), allocatable, dimension(:) :: state
    real(real64) :: time(n), shoulder(n), elbow(n), pose(n,3), tip(n,2)
    real(real64) :: drive(n), spring(n), damper(n), base(n,3), pin(n,3)
    real(real64) :: drift(n,2), target(3), acc(n,3)
    integer :: i, next_panel

    ! Origins are mass centers. Only the central z inertia enters the
    ! planar equations. The second frame on link 2 is the tool point.
    do i = 1, 2
        bodies(i)%mass = mass(i)
        bodies(i)%inertia(3,3) = mass(i)*length(i)**2/12.0d0
        bodies(i)%frames = [rigid_pose(-0.5d0*length(i)*x), &
            rigid_pose(0.5d0*length(i)*x)]
    end do
    pins(1) = joint(revolute_joint, 0, 1, 1, 1)
    pins(2) = joint(revolute_joint, 1, 2, 2, 1)
    elements(1)%hinge = 1
    elements(1)%motion => sweep
    ! Separate elements expose the two contributions to elbow torque.
    elements(2) = force_element(hinge=2, stiffness=10.0d0)
    elements(3) = force_element(hinge=2, damping=0.9d0)
    call assembly%initialize(bodies, pins, [rigid_pose()], 0.0d0*x, elements)
    call model%initialize(assembly)
    call configure_planar_dae(model, dae)

    ! Start fully extended along +x, with zero speed and spring preload.
    allocate(state(dae%get_state_count()))
    state = 0.0d0
    state(1) = length(1)/2
    state(4) = length(1) + length(2)/2
    call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
    if (err%error_flag /= 0) error stop "Arm multiplier initialization failed"
    if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-9, &
        args=model)) error stop "Inconsistent initial arm configuration"
    time = [(4.0d0*(i-1)/(n-1), i=1,n)]
    call solver%set_absolute_tolerance(1.0d-9)
    call solver%set_relative_tolerance(1.0d-9)
    call solver%set_maximum_step_size(0.005d0)
    call solver%solve(dae, time, state, args=model, err=err)
    if (err%error_flag /= 0) error stop "Arm integration failed"
    call history%initialize(model, solver%get_ode_results())
    if (history%count() /= n) error stop "Incomplete arm history"
    time = history%time()
    drift = history%constraint_error()
    if (maxval(drift) > 1.0d-6) error stop "Excessive arm constraint drift"

    shoulder = history%joint_angle(1)
    elbow = history%joint_angle(2)
    pose = history%body_position(2)
    tip(:,1) = pose(:,1) + 0.5d0*length(2)*cos(pose(:,3))
    tip(:,2) = pose(:,2) + 0.5d0*length(2)*sin(pose(:,3))
    drive = history%element_effort(1)
    spring = history%element_effort(2)
    damper = history%element_effort(3)
    base = history%joint_force_history(1)
    pin = history%joint_force_history(2)

    ! With no in-plane gravity, the pin is the only force on link 2.
    ! Its moment and the two element torques must balance angular inertia.
    acc = history%body_acceleration(2)
    do i = 1, n
        target = sweep(time(i))
        if (abs(shoulder(i)-target(1)) > 1.0d-6) &
            error stop "Shoulder missed its target"
        if (abs(spring(i) + damper(i) + 0.5d0*length(2)* &
            (sin(pose(i,3))*pin(i,1) - cos(pose(i,3))*pin(i,2)) - &
            bodies(2)%inertia(3,3)*acc(i,3)) > 1.0d-6) &
            error stop "Elbow moment balance failed"
    end do
    print *, "Peak absolute drive torque (N m):", maxval(abs(drive))
    print *, "Elbow range (deg):", minval(elbow)*180/pi, maxval(elbow)*180/pi
    print *, "Tip at shoulder stop (m):", tip(minloc(abs(time-duration),1),:)
    print *, "Final tip (m):", tip(n,:)
    print *, "Peak shoulder and elbow loads (N):", &
        maxval(hypot(base(:,1),base(:,2))), maxval(hypot(pin(:,1),pin(:,2)))

    next_panel = 1
    call motion%initialize(2, 2, GNUPLOT_TERMINAL_PNG, width=1300, &
        height=820, fname="arm_motion.png")
    call motion%set_font_size(13)
    call panel(motion, 1, 1, "Shoulder", "Angle (deg)", shoulder*180/pi, &
        CLR_NAVY)
    call panel(motion, 1, 2, "Relative elbow", "Angle (deg)", elbow*180/pi, &
        CLR_ORANGE)
    call panel(motion, 2, 1, "Tool position: x", "x (m)", tip(:,1), CLR_TEAL)
    call panel(motion, 2, 2, "Tool position: y", "y (m)", tip(:,2), CLR_PURPLE)
    call motion%draw()

    call torques%initialize(3, 1, GNUPLOT_TERMINAL_PNG, width=1100, &
        height=1000, fname="arm_torques.png")
    call torques%set_font_size(13)
    call panel(torques, 1, 1, "Shoulder drive", "Torque (N m)", drive, CLR_NAVY)
    call panel(torques, 2, 1, "Elbow spring", "Torque (N m)", spring, CLR_TEAL)
    call panel(torques, 3, 1, "Elbow damper", "Torque (N m)", damper, &
        CLR_ORANGE)
    call torques%draw()

    call forces%initialize(2, 2, GNUPLOT_TERMINAL_PNG, width=1300, &
        height=820, fname="arm_reactions.png")
    call forces%set_font_size(13)
    call panel(forces, 1, 1, "Shoulder: x", "Force (N)", base(:,1), CLR_NAVY)
    call panel(forces, 1, 2, "Shoulder: y", "Force (N)", base(:,2), CLR_TEAL)
    call panel(forces, 2, 1, "Elbow: x", "Force (N)", pin(:,1), CLR_ORANGE)
    call panel(forces, 2, 2, "Elbow: y", "Force (N)", pin(:,2), CLR_PURPLE)
    call forces%draw()
contains
! ------------------------------------------------------------------------------
    function sweep(t) result(target)
        !! Quintic rise with zero speed and acceleration at both ends.
        real(real64), intent(in) :: t
            !! Time in seconds.
        real(real64) :: target(3), u
            !! Angle, angular velocity and angular acceleration; scaled time.

        u = min(1.0d0, max(0.0d0, t/duration))
        target(1) = u**3*(10 - 15*u + 6*u**2)
        target(2) = 30*u**2*(1-u)**2/duration
        target(3) = 60*u*(1-u)*(1-2*u)/duration**2
        target = (pi/3)*target
    end function

! ------------------------------------------------------------------------------
    subroutine panel(figure, row, col, title, units, values, line)
        !! Give each signal its own vertical scale over the same time span.
        type(multiplot), intent(inout) :: figure
        integer, intent(in) :: row, col
        character(*), intent(in) :: title, units
        real(real64), intent(in) :: values(:)
        type(color), intent(in) :: line

        ! Keep the panel data alive until FPLOT draws the complete figure.
        associate (plot => panels(next_panel))
            call plot%initialize()
            call plot%set_title(title)
            call plot%set_x_axis_title("Time (s)")
            call plot%set_y_axis_title(units)
            call plot%push(time, values, lw=3.0, lc=line)
            call figure%set(row, col, plot)
        end associate
        next_panel = next_panel + 1
    end subroutine
end program
