! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_constraint_analysis
    !! Rank and singularity diagnostics of the constraint Jacobian of a
    !! mechanism at one configuration. Intended for checking designs and model
    !! construction; no solver performs these checks on its own.
    !!
    !! The Jacobian mixes lengths, angles and quaternion components, so it is
    !! nondimensionalized before the singular value decomposition: lengths are
    !! divided by a characteristic length and rotations are measured in radians.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dgesvd
    use linkage_equations, only : SOLVE_SUCCESS, SOLVE_INVALID_INPUT, &
        SOLVE_NO_CONVERGENCE
    use linkage_constraint_rows, only : constraint_row, CONSTRAINT_JOINT, &
        CONSTRAINT_QUATERNION
    use linkage_joints, only : universal_joint
    use linkage_planar, only : planar_mechanism
    use linkage_spatial, only : spatial_mechanism
    implicit none
    private
    public :: constraint_analysis

    real(real64), parameter :: participation_tolerance = 1.0d-6
        !! A row takes part in a dependency if its share exceeds this.

    type :: constraint_analysis
        !! Settings and results of one analysis. Call evaluate, then query. The
        !! queries return zero or empty results until evaluate succeeds.
        real(real64) :: tolerance = 1.0d-8
            !! Singular values at or below this fraction of the largest are
            !! treated as zero.
        real(real64) :: length_scale = 0.0d0
            !! Characteristic length; zero selects one from the model.
        logical, private :: ready = .false.
            !! True once results are available.
        integer, private :: independent = 0
            !! Numerical rank.
        integer, private :: coordinates = 0
            !! Number of coordinates of the model.
        integer, allocatable, private, dimension(:) :: columns
            !! Analyzed coordinate indices.
        type(constraint_row), allocatable, private, dimension(:) :: map
            !! Source of each row.
        real(real64), private :: used_length = 0.0d0
            !! Characteristic length applied.
        real(real64), allocatable, private, dimension(:) :: error
            !! Constraint values.
        real(real64), allocatable, private, dimension(:,:) :: matrix
            !! Unscaled analyzed Jacobian.
        real(real64), allocatable, private, dimension(:) :: values
            !! Scaled singular values, descending.
        real(real64), allocatable, private, dimension(:,:) :: left
            !! Left singular vectors of the scaled matrix.
        real(real64), allocatable, private, dimension(:,:) :: right
            !! Transposed right singular vectors of the scaled matrix.
        real(real64), allocatable, private, dimension(:) :: row_scale
            !! Factor applied to each row.
        real(real64), allocatable, private, dimension(:) :: column_scale
            !! Factor applied to each analyzed column.
    contains
        procedure, private :: evaluate_planar
        procedure, private :: evaluate_spatial
        generic :: evaluate => evaluate_planar, evaluate_spatial
        procedure, private :: decompose
        procedure :: row_count
        procedure :: column_count
        procedure :: rank => matrix_rank
        procedure :: mobility
        procedure :: redundancy
        procedure :: condition_ratio
        procedure :: used_length_scale
        procedure :: singular_values
        procedure :: jacobian
        procedure :: residuals
        procedure :: rows
        procedure :: dependent_rows
        procedure :: motion_modes
        procedure :: dependency_modes
    end type

contains
! ------------------------------------------------------------------------------
    subroutine evaluate_planar(this, model, q, status, t, free)
        !! Analyze a planar mechanism at q. The configuration need not satisfy
        !! the constraints; check residuals to see whether it does.
        class(constraint_analysis), intent(inout) :: this
            !! Receives the results.
        class(planar_mechanism), intent(in) :: model
            !! Initialized mechanism.
        real(real64), intent(in), dimension(:) :: q
            !! Three coordinates per body.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS, SOLVE_INVALID_INPUT or SOLVE_NO_CONVERGENCE if
            !! the decomposition fails.
        real(real64), intent(in), optional :: t
            !! Prescribed motion time, default zero.
        integer, intent(in), optional, dimension(:) :: free
            !! Analyze only these coordinate columns, as for a closure solve.
            !! All columns by default.
        real(real64), allocatable, dimension(:,:) :: full
        integer :: m, n

        status = SOLVE_INVALID_INPUT
        this%ready = .false.
        n = model%coordinate_count()
        m = model%constraint_count()
        if (.not.valid_request(this, n, m, q, t, free)) return
        allocate(full(m,n))
        if (allocated(this%error)) deallocate(this%error)
        allocate(this%error(m))
        call model%constraints(q, this%error, t)
        call model%jacobian(q, full)
        this%map = model%constraint_map()
        this%used_length = this%length_scale
        if (this%used_length == 0.0d0) &
            this%used_length = model%characteristic_length()
        call this%decompose(full, 3, status, free)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine evaluate_spatial(this, model, q, status, t, free)
        !! Analyze a spatial mechanism at q. The configuration need not satisfy
        !! the constraints; check residuals to see whether it does.
        class(constraint_analysis), intent(inout) :: this
            !! Receives the results.
        class(spatial_mechanism), intent(in) :: model
            !! Initialized mechanism.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per body with nonzero quaternions.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS, SOLVE_INVALID_INPUT or SOLVE_NO_CONVERGENCE if
            !! the decomposition fails.
        real(real64), intent(in), optional :: t
            !! Prescribed motion time, default zero.
        integer, intent(in), optional, dimension(:) :: free
            !! Analyze only these coordinate columns, as for a closure solve.
            !! All columns by default.
        real(real64), allocatable, dimension(:,:) :: full
        integer :: i, m, n

        status = SOLVE_INVALID_INPUT
        this%ready = .false.
        n = model%coordinate_count()
        m = model%constraint_count()
        if (.not.valid_request(this, n, m, q, t, free)) return
        do i = 7, n, 7
            if (norm2(q(i-3:i)) < sqrt(epsilon(1.0d0))) return
        end do
        allocate(full(m,n))
        if (allocated(this%error)) deallocate(this%error)
        allocate(this%error(m))
        call model%constraints(q, this%error, t)
        call model%jacobian(q, full)
        this%map = model%constraint_map()
        this%used_length = this%length_scale
        if (this%used_length == 0.0d0) &
            this%used_length = model%characteristic_length()
        call this%decompose(full, 7, status, free)
    end subroutine

! ------------------------------------------------------------------------------
    logical function valid_request(this, n, m, q, t, free) result(valid)
        !! Check the settings and arguments of an analysis.
        class(constraint_analysis), intent(in) :: this
            !! Settings.
        integer, intent(in) :: n
            !! Coordinate count, zero for an uninitialized model.
        integer, intent(in) :: m
            !! Constraint count.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates, which must be finite.
        real(real64), intent(in), optional :: t
            !! Time, which must be finite.
        integer, intent(in), optional, dimension(:) :: free
            !! Column indices, which must be distinct and in range.
        integer :: i

        valid = .false.
        if (.not.ieee_is_finite(this%tolerance) .or. &
            this%tolerance < 0.0d0 .or. this%tolerance >= 1.0d0) return
        if (.not.ieee_is_finite(this%length_scale) .or. &
            this%length_scale < 0.0d0) return
        if (n == 0 .or. m == 0 .or. size(q) /= n) return
        if (.not.all(ieee_is_finite(q))) return
        if (present(t)) then
            if (.not.ieee_is_finite(t)) return
        end if
        if (present(free)) then
            if (size(free) < 1) return
            do i = 1, size(free)
                if (free(i) < 1 .or. free(i) > n) return
                if (any(free(:i-1) == free(i))) return
            end do
        end if
        valid = .true.
    end function

! ------------------------------------------------------------------------------
    subroutine decompose(this, full, stride, status, free)
        !! Scale the selected columns and compute their singular values.
        class(constraint_analysis), intent(inout) :: this
            !! Holds the row map and length scale.
        real(real64), intent(in), dimension(:,:) :: full
            !! Jacobian with respect to every coordinate.
        integer, intent(in) :: stride
            !! Coordinates per body: three planar, seven spatial.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS or a SOLVE_* failure.
        integer, intent(in), optional, dimension(:) :: free
            !! Selected columns.
        real(real64), allocatable, dimension(:,:) :: scaled
        real(real64), allocatable, dimension(:) :: work
        real(real64) :: query(1)
        integer :: i, m, n, k, local, info

        status = SOLVE_INVALID_INPUT
        if (.not.all(ieee_is_finite(full)) .or. &
            .not.all(ieee_is_finite(this%error))) return
        this%coordinates = size(full,2)
        if (present(free)) then
            this%columns = free
        else
            this%columns = [(i, i = 1, this%coordinates)]
        end if
        m = size(full,1)
        n = size(this%columns)
        k = min(m,n)
        this%matrix = full(:,this%columns)

        if (allocated(this%column_scale)) deallocate(this%column_scale)
        allocate(this%column_scale(n))
        do i = 1, n
            local = modulo(this%columns(i) - 1, stride) + 1
            if (local < stride .and. (stride == 3 .or. local <= 3)) then
                this%column_scale(i) = this%used_length
            else if (stride == 3) then
                this%column_scale(i) = 1.0d0
            else
                ! A quaternion rate is half the angular velocity.
                this%column_scale(i) = 0.5d0
            end if
        end do
        if (allocated(this%row_scale)) deallocate(this%row_scale)
        allocate(this%row_scale(m))
        do i = 1, m
            this%row_scale(i) = &
                row_factor(this%map(i), stride, this%used_length)
        end do

        allocate(scaled(m,n))
        do i = 1, n
            scaled(:,i) = this%row_scale*this%matrix(:,i)*this%column_scale(i)
        end do
        if (allocated(this%values)) &
            deallocate(this%values, this%left, this%right)
        allocate(this%values(k), this%left(m,m), this%right(n,n))
        status = SOLVE_NO_CONVERGENCE
        ! Workspace size query.
        call dgesvd( &
            'A', &
            'A', &
            m, &
            n, &
            scaled, &
            m, &
            this%values, &
            this%left, &
            m, &
            this%right, &
            n, &
            query, &
            -1, &
            info &
        )
        if (info /= 0) return
        allocate(work(max(1,ceiling(query(1)))))
        call dgesvd( &
            'A', &
            'A', &
            m, &
            n, &
            scaled, &
            m, &
            this%values, &
            this%left, &
            m, &
            this%right, &
            n, &
            work, &
            size(work), &
            info &
        )
        if (info /= 0) return
        this%independent = 0
        if (this%values(1) > 0.0d0) this%independent = &
            count(this%values > this%tolerance*this%values(1))
        this%ready = .true.
        status = SOLVE_SUCCESS
    end subroutine

! ------------------------------------------------------------------------------
    pure function row_factor(source, stride, length) result(factor)
        !! Scale which makes a constraint row dimensionless and, for rotation
        !! equations, measured in radians.
        type(constraint_row), intent(in) :: source
            !! Row description.
        integer, intent(in) :: stride
            !! Coordinates per body.
        real(real64), intent(in) :: length
            !! Characteristic length.
        real(real64) :: factor
            !! Row multiplier.

        factor = 1.0d0
        if (source%is_length) then
            factor = 1.0d0/length
        else if (stride == 7) then
            ! Norm rows and most rotation equations use half angles.
            if (source%kind == CONSTRAINT_QUATERNION .or. &
                (source%kind == CONSTRAINT_JOINT .and. &
                source%joint_kind /= universal_joint)) factor = 2.0d0
        end if
    end function

! ------------------------------------------------------------------------------
    integer function row_count(this) result(n)
        !! Number of constraint equations.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.

        n = 0
        if (this%ready) n = size(this%matrix,1)
    end function

! ------------------------------------------------------------------------------
    integer function column_count(this) result(n)
        !! Number of analyzed coordinates.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.

        n = 0
        if (this%ready) n = size(this%matrix,2)
    end function

! ------------------------------------------------------------------------------
    integer function matrix_rank(this) result(n)
        !! Number of independent constraints, the numerical rank.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.

        n = 0
        if (this%ready) n = this%independent
    end function

! ------------------------------------------------------------------------------
    integer function mobility(this) result(n)
        !! Analyzed coordinates left undetermined by the constraints. With all
        !! columns this is the instantaneous (first order) degrees of freedom,
        !! which can exceed the finite degrees of freedom at a singular pose.
        !! Prescribed motions count as constraints. With selected columns, zero
        !! means that the other coordinates determine the selected ones.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.

        n = this%column_count() - this%rank()
    end function

! ------------------------------------------------------------------------------
    integer function redundancy(this) result(n)
        !! Constraint equations in excess of the rank. With all columns, a
        !! positive value means some constraints, and hence some joint
        !! reactions, are not independent. With selected columns, surplus
        !! equations are normal.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.

        n = this%row_count() - this%rank()
    end function

! ------------------------------------------------------------------------------
    real(real64) function condition_ratio(this) result(ratio)
        !! Smallest divided by largest scaled singular value. One is ideal and
        !! values near zero indicate a singular or nearly singular matrix.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.

        ratio = 0.0d0
        if (.not.this%ready) return
        if (this%values(1) > 0.0d0) &
            ratio = this%values(size(this%values))/this%values(1)
    end function

! ------------------------------------------------------------------------------
    real(real64) function used_length_scale(this) result(length)
        !! Characteristic length applied by the last evaluation.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.

        length = 0.0d0
        if (this%ready) length = this%used_length
    end function

! ------------------------------------------------------------------------------
    function singular_values(this) result(values)
        !! Singular values of the nondimensional Jacobian, largest first.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.
        real(real64), allocatable, dimension(:) :: values
            !! The smaller of row_count and column_count entries.

        if (this%ready) then
            values = this%values
        else
            allocate(values(0))
        end if
    end function

! ------------------------------------------------------------------------------
    function jacobian(this) result(matrix)
        !! The analyzed Jacobian in model units, without scaling.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.
        real(real64), allocatable, dimension(:,:) :: matrix
            !! row_count by column_count. Column j belongs to coordinate
            !! free(j) if free was supplied, otherwise to coordinate j.

        if (this%ready) then
            matrix = this%matrix
        else
            allocate(matrix(0,0))
        end if
    end function

! ------------------------------------------------------------------------------
    function residuals(this) result(error)
        !! Constraint values at the analyzed configuration. Large entries show
        !! which joints are not assembled.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.
        real(real64), allocatable, dimension(:) :: error
            !! One value per row.

        if (this%ready) then
            error = this%error
        else
            allocate(error(0))
        end if
    end function

! ------------------------------------------------------------------------------
    function rows(this) result(map)
        !! The source of each Jacobian row.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.
        type(constraint_row), allocatable, dimension(:) :: map
            !! One entry per row.

        if (this%ready) then
            map = this%map
        else
            allocate(map(0))
        end if
    end function

! ------------------------------------------------------------------------------
    function dependent_rows(this) result(map)
        !! Rows which take part in at least one linear dependency. Empty when
        !! the constraints are independent.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.
        type(constraint_row), allocatable, dimension(:) :: map
            !! Sources of the dependent rows, in row order.
        integer :: i
        logical, allocatable, dimension(:) :: involved

        if (.not.this%ready) then
            allocate(map(0))
            return
        end if
        involved = [(norm2(this%left(i,this%independent+1:)) > &
            participation_tolerance, i = 1, size(this%map))]
        map = pack(this%map, involved)
    end function

! ------------------------------------------------------------------------------
    function motion_modes(this) result(modes)
        !! A basis of the coordinate rates permitted by the constraints: the
        !! instantaneous motions. Any combination of columns is also permitted,
        !! so individual columns need not be physically distinct motions.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.
        real(real64), allocatable, dimension(:,:) :: modes
            !! Coordinate count by mobility. Rows are coordinate rates in model
            !! units, zero for coordinates not analyzed.
        integer :: j

        if (.not.this%ready) then
            allocate(modes(0,0))
            return
        end if
        allocate(modes(this%coordinates,this%mobility()), source=0.0d0)
        do j = 1, size(modes,2)
            modes(this%columns,j) = &
                this%column_scale*this%right(this%independent+j,:)
        end do
    end function

! ------------------------------------------------------------------------------
    function dependency_modes(this) result(modes)
        !! A basis of the row combinations which vanish: matmul(transpose(
        !! jacobian), modes) is zero. Each is a set of constraint forces which
        !! produces no net load, so joint reactions can't be recovered uniquely.
        class(constraint_analysis), intent(in) :: this
            !! Evaluated analysis.
        real(real64), allocatable, dimension(:,:) :: modes
            !! Row count by redundancy, each column of unit length.
        integer :: j

        if (.not.this%ready) then
            allocate(modes(0,0))
            return
        end if
        allocate(modes(size(this%map),this%redundancy()))
        do j = 1, size(modes,2)
            modes(:,j) = this%row_scale*this%left(:,this%independent+j)
            modes(:,j) = modes(:,j)/norm2(modes(:,j))
        end do
    end function
! ------------------------------------------------------------------------------
end module
