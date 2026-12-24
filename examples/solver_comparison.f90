! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program solver_comparison
    !! Compare adaptive BDF with fixed-step variational integration of the
    !! same undamped physical pendulum. Neither solver prescribes the angle.
    use iso_fortran_env, only : real64
    use linkage, only : rigid_body, rigid_pose, joint, revolute_joint, &
        mechanism, planar_mechanism, configure_planar_dae, linkage_results, &
        variational_integrator, VI_SUCCESS
    use diffeq, only : bdf, ggl_container, ode_callback_error, &
        ode_results_statistics
    use fplot_core, only : multiplot, plot_2d, legend, GNUPLOT_TERMINAL_PNG, &
        LINE_DASHED, CLR_NAVY, CLR_ORANGE, CLR_TEAL
    implicit none
    integer, parameter :: n = 301
    real(real64), parameter :: pi = acos(-1.0d0), angle = pi/3
    real(real64), parameter :: length = 1.0d0, mass = 2.0d0, gravity = 9.81d0
    character(28), parameter :: titles(3) = [character(28) :: &
        "Pendulum angle", "Angular velocity", "Vertical pivot force on rod"]
    character(10), parameter :: units(3) = [character(10) :: &
        "deg", "rad/s", "N"]
    type(rigid_body) :: rod(1)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(ggl_container) :: dae
    type(bdf) :: adaptive
    type(variational_integrator) :: fixed
    type(ode_callback_error) :: err
    type(linkage_results) :: bdf_history, vi_history
    type(multiplot) :: solutions, differences
    type(plot_2d), target :: overlay(3), delta(3)
    class(legend), pointer :: key
    real(real64), allocatable :: state(:)
    real(real64) :: time(n), q(3), v(3), a(n,3), b(n,3), diff(n,3)
    integer :: i, status

    ! 1. Build the physical model once. At zero rotation the rod hangs
    ! along -y, so the pin is half a length above its mass center. The
    ! inertia is about the center, not the pivot; the pin supplies the
    ! constraint that keeps the top of the rod at the world origin.
    rod(1)%mass = mass
    rod(1)%inertia(3,3) = mass*length**2/12
    rod(1)%frames = [rigid_pose([0.0d0,length/2,0.0d0])]
    call assembly%initialize( &
        rod, &
        [joint(revolute_joint, 0, 1)], &
        [rigid_pose()], &
        [0.0d0,-gravity,0.0d0] &
    )
    call model%initialize(assembly)

    ! Release from rest 60 degrees to the right of vertical. Both methods
    ! start from these same [x_center,y_center,angle] and velocity vectors.
    ! Retain them separately from the BDF solver's working state.
    q = [length*sin(angle)/2, -length*cos(angle)/2, angle]
    v = 0.0d0
    time = [(6.0d0*(i-1)/(n-1), i=1,n)]

    ! 2. BDF integrates the stabilized differential-algebraic equations.
    ! Its state also contains force and kinematic multipliers. Initialize
    ! them from the model rather than assuming that zero speed means zero
    ! load. BDF chooses its own internal steps between requested samples.
    call configure_planar_dae(model, dae)
    allocate(state(dae%get_state_count()))
    state = 0.0d0
    state(1:6) = [q,v]
    call dae%initialize_multipliers(time(1), state, args=model, err=err)
    if (err%error_flag /= 0) error stop "BDF multiplier initialization failed"
    if (.not.dae%validate_initial_conditions(time(1), state, 1.0d-10, &
        args=model)) error stop "Inconsistent pendulum release"
    call adaptive%set_absolute_tolerance(1.0d-9)
    call adaptive%set_relative_tolerance(1.0d-9)
    call adaptive%solve(dae, time, state, args=model, err=err)
    if (err%error_flag /= 0) error stop "BDF solve failed"
    call bdf_history%initialize(model, adaptive%get_ode_results())

    ! 3. Reuse the model without rebuilding it. The variational solver
    ! needs only the physical state. It recovers instantaneous reactions
    ! at output times. Try substeps = 2 to halve its 0.02 s step without
    ! changing the plot samples or the BDF calculation.
    fixed%substeps = 1
    call fixed%solve(model, time, [q,v], status)
    if (status /= VI_SUCCESS) error stop "Variational solve failed"
    call vi_history%initialize(model, fixed%get_ode_results())

    ! 4. Extract the same observables from each history. Subtract only
    ! matching samples; neither solution is treated as the exact answer.
    call sample(bdf_history, "BDF", a)
    call sample(vi_history, "Variational", b)
    diff = b - a
    do i = 1, 3
        print *, trim(titles(i)), ": peak absolute difference =", &
            maxval(abs(diff(:,i))), trim(units(i))
    end do

    ! Compare the same event on successive swings. A negative time gap
    ! means the variational solution reached the bottom first. This tests
    ! timing along the allowed path, not how well the pivot stays fixed.
    do i = 2, n
        if (a(i-1,1) > 0 .and. a(i,1) <= 0) then
            print *, "BDF descending crossing (s):", crossing(a(:,1), i)
        end if
        if (b(i-1,1) > 0 .and. b(i,1) <= 0) then
            print *, "Variational descending crossing (s):", crossing(b(:,1), i)
        end if
    end do

    ! 5. Draw the solutions on common axes, then give their much smaller
    ! signed differences independent scales. Dashes let the solid BDF line
    ! remain visible even where the traces coincide.
    call solutions%initialize(3, 1, GNUPLOT_TERMINAL_PNG, width=1200, &
        height=1050, fname="solver_comparison.png")
    call differences%initialize(3, 1, GNUPLOT_TERMINAL_PNG, width=1200, &
        height=1050, fname="solver_differences.png")
    call solutions%set_font_size(13)
    call differences%set_font_size(13)
    do i = 1, 3
        call overlay(i)%initialize()
        call overlay(i)%set_title(trim(titles(i)))
        call overlay(i)%set_x_axis_title("Time (s)")
        call overlay(i)%set_y_axis_title(trim(units(i)))
        call overlay(i)%push(time, a(:,i), lw=3.0, name="BDF", lc=CLR_NAVY)
        call overlay(i)%push(time, b(:,i), lw=2.5, name="Variational", &
            ls=LINE_DASHED, lc=CLR_ORANGE)
        key => overlay(i)%get_legend()
        call key%set_is_visible(.true.)
        call key%set_draw_inside_axes(.false.)
        call key%set_draw_border(.false.)
        call solutions%set(i, 1, overlay(i))

        call delta(i)%initialize()
        call delta(i)%set_title(trim(titles(i))//": variational minus BDF")
        call delta(i)%set_x_axis_title("Time (s)")
        call delta(i)%set_y_axis_title(trim(units(i)))
        call delta(i)%push(time, diff(:,i), lw=2.5, lc=CLR_TEAL)
        call differences%set(i, 1, delta(i))
    end do
    call solutions%draw()
    call differences%draw()
contains
! ------------------------------------------------------------------------------
    function crossing(theta, j) result(t)
        !! Estimate a zero crossing by linear interpolation between samples.
        real(real64), intent(in) :: theta(:)
            !! Pendulum angle history.
        integer, intent(in) :: j
            !! Second index of the pair bracketing zero.
        real(real64) :: t
            !! Estimated crossing time, not a solver event.
        t = time(j-1) + (time(j)-time(j-1))*theta(j-1)/(theta(j-1)-theta(j))
    end function

! ------------------------------------------------------------------------------
    subroutine sample(history, label, signals)
        !! Convert a solver-independent history to the three plotted columns.
        type(linkage_results), intent(in) :: history
            !! One completed solve.
        character(*), intent(in) :: label
            !! Solver name for the numerical summary.
        real(real64), intent(out) :: signals(n,3)
            !! Angle in degrees, angular velocity in rad/s and force in N.
        type(ode_results_statistics) :: stats
        real(real64) :: speed(n,3), force(n,3), energy(n), drift(n,2)

        if (history%count() /= n) error stop "Incomplete solver history"
        if (maxval(abs(history%time()-time)) > 1.0d-12) &
            error stop "Output times do not match"
        speed = history%body_velocity(1)
        ! The default reaction acts on side B (the rod), in world axes.
        ! The opposite force acts on the fixed support.
        force = history%joint_force_history(1)
        signals(:,1) = history%joint_angle(1)*180/pi
        signals(:,2) = speed(:,3)
        signals(:,3) = force(:,2)

        ! Total mechanical energy is constant in the continuous problem.
        ! This provides a check independent of the solver-to-solver gap.
        stats = history%statistics()
        energy = history%kinetic_energy() + history%potential_energy()
        print *, label, ": successful steps =", stats%successful_steps
        print *, label, ": peak energy change (J) =", &
            maxval(abs(energy-energy(1)))

        ! For this stationary pin, the two columns report the largest
        ! absolute x or y component of attachment separation and relative
        ! velocity at each output time. Neither measures angular phase.
        drift = history%constraint_error()
        print *, label, ": peak pin position residual (m) =", maxval(drift(:,1))
        print *, label, ": peak pin velocity residual (m/s) =", &
            maxval(drift(:,2))
    end subroutine
end program
