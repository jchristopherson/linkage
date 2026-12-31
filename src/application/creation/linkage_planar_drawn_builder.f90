! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_planar_drawn_builder
    !! Build a planar linkage from joint locations in an assembled pose.
    use iso_fortran_env, only : real64
    use linkage_planar_builder, only : planar_builder
    use linkage_equations, only : SOLVE_SUCCESS
    implicit none
    private
    public :: planar_drawn_builder

    type, extends(planar_builder) :: planar_drawn_builder
        !! Points are taken exactly as specified, so no position solve is
        !! needed and every joint coordinate starts at zero.
    contains
        procedure :: resolve_points => drawn_points
    end type

contains
! ------------------------------------------------------------------------------
    subroutine drawn_points(this, points, status)
        !! Return the specified points unchanged.
        class(planar_drawn_builder), intent(in) :: this
            !! Source builder.
        real(real64), allocatable, intent(out), dimension(:,:) :: points
            !! World xy positions, 2 by point count.
        integer, intent(out) :: status
            !! Always SOLVE_SUCCESS.

        points = this%get_points()
        status = SOLVE_SUCCESS
    end subroutine
! ------------------------------------------------------------------------------
end module
