! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The Software is provided "as is", without warranty of any kind, express or
! implied, including but not limited to the warranties of merchantability,
! fitness for a particular purpose and noninfringement.
module linkage_planar_dae
    !! Planar and spatial adapters to diffeq's stabilized GGL equations.
    use iso_fortran_env, only : real64
    use diffeq_index_reduction, only : ggl_container
    use linkage_planar, only : planar_mechanism
    use linkage_spatial, only : spatial_mechanism
    use linkage_elements, only : element_set
    implicit none
    private
    public :: configure_planar_dae
    public :: configure_spatial_dae

contains
! ------------------------------------------------------------------------------
    subroutine configure_planar_dae(model, dae)
        !! Replace the container's settings with a fresh GGL model. Pass the
        !! same unchanged mechanism as `args` to all initialization and solver
        !! calls. An uninitialized or overconstrained model causes error stop.
        !! The caller must ensure independent constraints and consistent initial
        !! position and velocity, then initialize the algebraic multipliers.
        type(planar_mechanism), intent(in) :: model
            !! Initialized mechanism.
        type(ggl_container), intent(inout) :: dae
            !! Container configured with the planar callbacks.

        call configure(dae, model%coordinate_count(), model%constraint_count())
        call dae%set_is_mass_matrix_dependent(.false.)
        if (model%motion_count() > 0) &
            dae%constraint_time_derivatives => dae_time
    end subroutine

! ------------------------------------------------------------------------------
    subroutine configure_spatial_dae(model, dae)
        !! Configure state-dependent quaternion inertia and GGL constraints.
        !! Invalid counts cause error stop. The caller must provide consistent
        !! poses and tangent rates and initialize multipliers before solving.
        type(spatial_mechanism), intent(in) :: model
            !! Initialized spatial equations; pass unchanged as solver args.
        type(ggl_container), intent(inout) :: dae
            !! Replaces existing settings with the spatial adapter.

        call configure(dae, model%coordinate_count(), model%constraint_count())
        call dae%set_is_mass_matrix_dependent(.true.)
        if (model%motion_count() > 0) &
            dae%constraint_time_derivatives => dae_time
    end subroutine

! ------------------------------------------------------------------------------
    subroutine configure(dae, n, m)
        !! Set the common GGL callbacks. Reject impossible dimensions.
        type(ggl_container), intent(out) :: dae
            !! Fresh GGL container.
        integer, intent(in) :: n
            !! Coordinate count.
        integer, intent(in) :: m
            !! Independent constraint count including any norm equations.

        if (m < 1 .or. m > n) error stop "DAE: invalid mechanism dimensions"
        call dae%initialize(n, m)
        dae%fcn => dae_force
        dae%mass_matrix => dae_mass
        dae%constraints => dae_constraints
        dae%constraint_jacobian => dae_jacobian
        dae%constraint_curvature => dae_curvature
    end subroutine

! ------------------------------------------------------------------------------
    subroutine dae_time(t, q, gt, gtt, args)
        !! Partial derivatives at fixed q for additive motion targets.
        real(real64), intent(in) :: t
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: gt(:), gtt(:)
        class(*), intent(in), optional :: args

        if (.not.present(args)) error stop "DAE: missing mechanism"
        select type (args)
        class is (element_set)
            call args%time_derivatives(t, gt, gtt)
        class default
            error stop "DAE: invalid mechanism"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine dae_force(t, y, force, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: y(:)
        real(real64), intent(out) :: force(:)
        class(*), intent(in), optional :: args

        integer :: n

        n = size(force)
        if (.not.present(args)) error stop "DAE: missing mechanism"
        select type (args)
        type is (planar_mechanism)
            if (size(y) /= 2 * args%coordinate_count()) &
                error stop "planar DAE: incorrect state shape"
            call args%applied_force(force, y(:n), y(n+1:), t)
        type is (spatial_mechanism)
            if (size(y) /= 2*size(force)) error stop "spatial DAE: state size"
            call args%applied_force(y(:n), y(n+1:), force, t)
        class default
            error stop "DAE: invalid mechanism"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine dae_mass(t, q, mass, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: mass(:,:)
        class(*), intent(in), optional :: args

        if (.not.present(args)) error stop "DAE: missing mechanism"
        select type (args)
        type is (planar_mechanism)
            if (size(q) /= args%coordinate_count()) &
                error stop "planar DAE: incorrect coordinate shape"
            call args%mass_matrix(mass)
        type is (spatial_mechanism)
            call args%mass_matrix(q, mass)
        class default
            error stop "DAE: invalid mechanism"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine dae_constraints(t, q, g, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: g(:)
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "DAE: missing mechanism"
        select type (args)
        type is (planar_mechanism)
            call args%constraints(q, g, t)
        type is (spatial_mechanism)
            call args%constraints(q, g, t)
        class default
            error stop "DAE: invalid mechanism"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine dae_jacobian(t, q, jac, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: q(:)
        real(real64), intent(out) :: jac(:,:)
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "DAE: missing mechanism"
        select type (args)
        type is (planar_mechanism)
            call args%jacobian(q, jac)
        type is (spatial_mechanism)
            call args%jacobian(q, jac)
        class default
            error stop "DAE: invalid mechanism"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine dae_curvature(t, q, direction, velocity, result, args)
        real(real64), intent(in) :: t
        real(real64), intent(in) :: q(:)
        real(real64), intent(in) :: direction(:)
        real(real64), intent(in) :: velocity(:)
        real(real64), intent(out) :: result(:)
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "DAE: missing mechanism"
        select type (args)
        type is (planar_mechanism)
            call args%curvature(q, direction, velocity, result)
        type is (spatial_mechanism)
            call args%curvature(q, direction, velocity, result)
        class default
            error stop "DAE: invalid mechanism"
        end select
    end subroutine
! ------------------------------------------------------------------------------
end module
