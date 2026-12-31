! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_equations
    !! The nonlinear systems built privately from mechanisms, and the solve
    !! status codes. Library consumers see the status codes; the systems are
    !! only reached through [[nonlinear_solver]].
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dgetrf, dgetrs, dgesvd
    implicit none
    private
    public :: nonlinear_equations
    public :: solve_dense
    public :: SOLVE_SUCCESS
    public :: SOLVE_INVALID_INPUT
    public :: SOLVE_DISCONNECTED
    public :: SOLVE_SINGULAR
    public :: SOLVE_NO_CONVERGENCE
    public :: SOLVE_INCONSISTENT
    public :: SOLVE_STOPPED

    integer, parameter :: SOLVE_SUCCESS = 0
        !! The equations are satisfied within tolerance.
    integer, parameter :: SOLVE_INVALID_INPUT = 1
        !! The model, unknowns or settings are unusable.
    integer, parameter :: SOLVE_INCONSISTENT = 2
        !! The prescribed rates contradict the constraints, or a builder's
        !! dimensions contradict each other.
    integer, parameter :: SOLVE_SINGULAR = 3
        !! The equations yielded a singular or rank-deficient system, or are
        !! undefined at the initial estimate.
    integer, parameter :: SOLVE_NO_CONVERGENCE = 4
        !! The iteration could not reach the tolerance.
    integer, parameter :: SOLVE_DISCONNECTED = 5
        !! A component lacks a ground or floating base attachment.
    integer, parameter :: SOLVE_STOPPED = 6
        !! The progress monitor requested a stop.

    real(real64), parameter :: invalid_residual = 1.0d100
        !! Large but safely squared, so line searches back away from points
        !! where the equations are undefined.

    type, abstract :: nonlinear_equations
        !! A system F(x) = 0 with at least as many rows as unknowns.
        integer :: equation_count = 0
            !! Number of rows of F.
        integer :: unknown_count = 0
            !! Number of entries of x.
    contains
        procedure(equations_residual), deferred :: evaluate
        procedure(equations_jacobian), deferred :: differentiate
        procedure :: residual
        procedure :: linear_step
    end type

    abstract interface
        subroutine equations_residual(this, x, f, valid)
            !! Evaluate F at x.
            import nonlinear_equations
            import real64
            class(nonlinear_equations), intent(inout) :: this
                !! The system; may cache intermediate results.
            real(real64), intent(in), dimension(:) :: x
                !! Finite unknowns, unknown_count of them.
            real(real64), intent(out), dimension(:) :: f
                !! equation_count residuals.
            logical, intent(out) :: valid
                !! False where the equations are undefined.
        end subroutine

        subroutine equations_jacobian(this, x, jac)
            !! Analytic derivatives of F at a point where evaluate is valid.
            import nonlinear_equations
            import real64
            class(nonlinear_equations), intent(inout) :: this
                !! The system; may cache intermediate results.
            real(real64), intent(in), dimension(:) :: x
                !! Unknowns, unknown_count of them.
            real(real64), intent(out), dimension(:,:) :: jac
                !! equation_count by unknown_count matrix dF/dx.
        end subroutine
    end interface

contains
! ------------------------------------------------------------------------------
    subroutine residual(this, x, f, valid)
        !! Evaluate F, substituting a large residual for nonfinite input or
        !! output and at points where the equations are undefined.
        class(nonlinear_equations), intent(inout) :: this
            !! The system to evaluate.
        real(real64), intent(in), dimension(:) :: x
            !! Unknowns, unknown_count of them.
        real(real64), intent(out), dimension(:) :: f
            !! equation_count finite residuals.
        logical, intent(out), optional :: valid
            !! False if the large substitute residual was returned.
        logical :: ok

        ok = all(ieee_is_finite(x))
        if (ok) call this%evaluate(x, f, ok)
        if (ok) ok = all(ieee_is_finite(f))
        if (.not.ok) f = invalid_residual
        if (present(valid)) valid = ok
    end subroutine

! ------------------------------------------------------------------------------
    subroutine linear_step(this, x, f, step, info)
        !! Solve J(x) step = -f, in the least-squares sense if J is
        !! rectangular. Systems with exploitable structure override this.
        class(nonlinear_equations), intent(inout) :: this
            !! The system supplying J.
        real(real64), intent(in), dimension(:) :: x
            !! Point at which J is formed.
        real(real64), intent(in), dimension(:) :: f
            !! Residual at x.
        real(real64), intent(out), dimension(:) :: step
            !! Correction to add to x, undefined if info is nonzero.
        integer, intent(out) :: info
            !! Zero on success, positive if J is singular.
        real(real64), allocatable, dimension(:,:) :: jac

        allocate(jac(this%equation_count,this%unknown_count))
        call this%differentiate(x, jac)
        call solve_dense(jac, -f, step, info)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve_dense(matrix, rhs, solution, info)
        !! Solve by LU if square, otherwise by SVD least squares.
        real(real64), intent(inout), dimension(:,:) :: matrix
            !! At least as many rows as columns; overwritten.
        real(real64), intent(in), dimension(:) :: rhs
            !! One value per row.
        real(real64), intent(out), dimension(:) :: solution
            !! One value per column.
        integer, intent(out) :: info
            !! Zero on success. Nonzero for nonfinite, singular or
            !! rank-deficient systems.
        real(real64), allocatable, dimension(:,:) :: left, right
        real(real64), allocatable, dimension(:) :: singular, work
        real(real64) :: query(1), column(size(solution),1)
        integer :: rows, n, pivots(size(solution)), lwork

        rows = size(matrix,1)
        n = size(matrix,2)
        info = 1
        solution = 0.0d0
        if (.not.all(ieee_is_finite(matrix)) .or. &
            .not.all(ieee_is_finite(rhs))) return
        if (rows == n) then
            column(:,1) = rhs
            call dgetrf(n, n, matrix, n, pivots, info)
            if (info /= 0) return
            call dgetrs('N', n, 1, matrix, n, pivots, column, n, info)
            if (info /= 0) return
            solution = column(:,1)
        else
            allocate(left(rows,n), right(n,n), singular(n))
            ! Workspace size query.
            call dgesvd( &
                'S', &
                'S', &
                rows, &
                n, &
                matrix, &
                rows, &
                singular, &
                left, &
                rows, &
                right, &
                n, &
                query, &
                -1, &
                info &
            )
            if (info /= 0) return
            if (.not.ieee_is_finite(query(1)) .or. query(1) < 1.0d0 .or. &
                query(1) >= real(huge(lwork),real64)) then
                info = 1
                return
            end if
            lwork = max(1,ceiling(query(1)))
            allocate(work(lwork))
            call dgesvd( &
                'S', &
                'S', &
                rows, &
                n, &
                matrix, &
                rows, &
                singular, &
                left, &
                rows, &
                right, &
                n, &
                work, &
                lwork, &
                info &
            )
            if (info /= 0) return
            if (.not.all(ieee_is_finite(singular))) then
                info = 1
                return
            end if
            if (singular(n) <= epsilon(1.0d0)*max(rows,n)*singular(1)) then
                info = 1
                return
            end if
            solution = matmul( &
                transpose(right), &
                matmul(transpose(left), rhs)/singular &
            )
        end if
        if (.not.all(ieee_is_finite(solution))) info = 1
    end subroutine
! ------------------------------------------------------------------------------
end module
