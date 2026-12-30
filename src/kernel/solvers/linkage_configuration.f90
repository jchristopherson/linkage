! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_configuration
    !! Closure equations for selected coordinates of an analysis model. The
    !! unknowns are the freed entries of the coordinate vector; all other
    !! entries are held at their initial values.
    use iso_fortran_env, only : real64
    use linkage_equations, only : nonlinear_equations
    use linkage_planar, only : planar_mechanism
    use linkage_spatial, only : spatial_mechanism
    implicit none
    private
    public :: planar_configuration
    public :: spatial_configuration

    type, extends(nonlinear_equations) :: planar_configuration
        !! Planar closure in the unknowns q(free).
        class(planar_mechanism), pointer :: model => null()
            !! Initialized model owned by the caller.
        integer, allocatable, dimension(:) :: free
            !! Distinct indices of the unknown coordinates.
        real(real64), allocatable, dimension(:) :: q
            !! Full coordinate vector, updated at each evaluation.
        real(real64) :: time = 0.0d0
            !! Time at which prescribed motions are evaluated.
    contains
        procedure :: evaluate => planar_evaluate
        procedure :: differentiate => planar_differentiate
    end type

    type, extends(nonlinear_equations) :: spatial_configuration
        !! Spatial closure and quaternion norms in the unknowns q(free).
        class(spatial_mechanism), pointer :: model => null()
            !! Initialized model owned by the caller.
        integer, allocatable, dimension(:) :: free
            !! Distinct indices of the unknown coordinates.
        real(real64), allocatable, dimension(:) :: q
            !! Full coordinate vector, updated at each evaluation.
        real(real64) :: time = 0.0d0
            !! Time at which prescribed motions are evaluated.
    contains
        procedure :: evaluate => spatial_evaluate
        procedure :: differentiate => spatial_differentiate
    end type

contains
! ------------------------------------------------------------------------------
    subroutine planar_evaluate(this, x, f, valid)
        !! Planar constraint errors with x placed in the freed coordinates.
        class(planar_configuration), intent(inout) :: this
            !! Closure equations.
        real(real64), intent(in), dimension(:) :: x
            !! Freed coordinates.
        real(real64), intent(out), dimension(:) :: f
            !! One error per constraint.
        logical, intent(out) :: valid
            !! Always true; planar constraints are defined everywhere.

        this%q(this%free) = x
        call this%model%constraints(this%q, f, this%time)
        valid = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_differentiate(this, x, jac)
        !! Freed columns of the analytic constraint Jacobian.
        class(planar_configuration), intent(inout) :: this
            !! Closure equations.
        real(real64), intent(in), dimension(:) :: x
            !! Freed coordinates.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Constraint count by freed coordinate count.
        real(real64) :: full(this%equation_count,size(this%q))

        this%q(this%free) = x
        call this%model%jacobian(this%q, full)
        jac = full(:,this%free)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine spatial_evaluate(this, x, f, valid)
        !! Spatial constraint errors with x placed in the freed coordinates.
        class(spatial_configuration), intent(inout) :: this
            !! Closure equations.
        real(real64), intent(in), dimension(:) :: x
            !! Freed coordinates.
        real(real64), intent(out), dimension(:) :: f
            !! One error per constraint, undefined when valid is false.
        logical, intent(out) :: valid
            !! False if any quaternion is degenerate.
        integer :: i

        this%q(this%free) = x
        valid = .false.
        ! The model error stops on a degenerate quaternion, so check first.
        do i = 7, size(this%q), 7
            if (norm2(this%q(i-3:i)) < sqrt(epsilon(1.0d0))) return
        end do
        call this%model%constraints(this%q, f, this%time)
        valid = .true.
    end subroutine

! ------------------------------------------------------------------------------
    subroutine spatial_differentiate(this, x, jac)
        !! Freed columns of the analytic constraint Jacobian.
        class(spatial_configuration), intent(inout) :: this
            !! Closure equations.
        real(real64), intent(in), dimension(:) :: x
            !! Freed coordinates.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Constraint count by freed coordinate count.
        real(real64) :: full(this%equation_count,size(this%q))

        this%q(this%free) = x
        call this%model%jacobian(this%q, full)
        jac = full(:,this%free)
    end subroutine
! ------------------------------------------------------------------------------
end module
