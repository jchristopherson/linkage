! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_planar_dimension_builder
    !! Build a planar linkage from dimensions. The specified points are only a
    !! rough sketch: they are moved until the dimensions are satisfied, which
    !! also selects the assembly branch.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dgesvd
    use linkage_planar_builder, only : planar_builder
    use linkage_equations, only : SOLVE_SUCCESS, SOLVE_INVALID_INPUT, &
        SOLVE_INCONSISTENT, SOLVE_NO_CONVERGENCE
    implicit none
    private
    public :: planar_dimension_builder

    integer, parameter :: DISTANCE = 1
    integer, parameter :: X_DISTANCE = 2
    integer, parameter :: Y_DISTANCE = 3
    integer, parameter :: DIRECTION = 4
    integer, parameter :: INCLUDED_ANGLE = 5
    integer, parameter :: LINE_OFFSET = 6

    type :: dimension_record
        integer :: kind = 0
        integer :: points(3) = 0
        real(real64) :: value = 0.0d0
    end type

    type :: fix_record
        integer :: point = 0
        real(real64), allocatable, dimension(:) :: position
    end type

    type, extends(planar_builder) :: planar_dimension_builder
        !! Points move as little as is practical from the sketch, so anything
        !! the dimensions leave undetermined stays near where it was drawn.
        !! Redundant dimensions are accepted if they agree.
        private
        type(dimension_record), allocatable, dimension(:) :: dimensions
        type(fix_record), allocatable, dimension(:) :: fixes
    contains
        procedure :: fix_point
        procedure :: add_distance
        procedure :: add_x_distance
        procedure :: add_y_distance
        procedure :: add_angle
        procedure :: add_included_angle
        procedure :: add_offset
        procedure :: set_dimension
        procedure :: remaining_freedom
        procedure :: resolve_points => solve_dimensions
    end type

contains
! ------------------------------------------------------------------------------
    subroutine fix_point(this, point, position)
        !! Locate a point in the world, such as a ground pivot. Fixing a point
        !! again replaces its earlier location.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: point
            !! Point identifier.
        real(real64), intent(in), optional :: position(2)
            !! World xy location; defaults to the sketched position.
        type(fix_record) :: record
        integer :: i

        call check_points(this, [point])
        record%point = point
        if (present(position)) record%position = position
        if (.not.allocated(this%fixes)) allocate(this%fixes(0))
        do i = 1, size(this%fixes)
            if (this%fixes(i)%point == point) then
                this%fixes(i) = record
                return
            end if
        end do
        this%fixes = [this%fixes, record]
    end subroutine

! ------------------------------------------------------------------------------
    integer function add_distance(this, point_a, point_b, length) result(id)
        !! Dimension the distance between two points.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: point_a
            !! First point.
        integer, intent(in) :: point_b
            !! Second point.
        real(real64), intent(in) :: length
            !! Positive distance.

        call check_points(this, [point_a, point_b])
        id = append(this, &
            dimension_record(DISTANCE, [point_a, point_b, 0], length))
    end function

! ------------------------------------------------------------------------------
    integer function add_x_distance(this, point_a, point_b, offset) result(id)
        !! Dimension x of point B minus x of point A.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: point_a
            !! Reference point.
        integer, intent(in) :: point_b
            !! Measured point.
        real(real64), intent(in) :: offset
            !! Signed distance; zero aligns the points vertically.

        call check_points(this, [point_a, point_b])
        id = append(this, &
            dimension_record(X_DISTANCE, [point_a, point_b, 0], offset))
    end function

! ------------------------------------------------------------------------------
    integer function add_y_distance(this, point_a, point_b, offset) result(id)
        !! Dimension y of point B minus y of point A.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: point_a
            !! Reference point.
        integer, intent(in) :: point_b
            !! Measured point.
        real(real64), intent(in) :: offset
            !! Signed distance; zero aligns the points horizontally.

        call check_points(this, [point_a, point_b])
        id = append(this, &
            dimension_record(Y_DISTANCE, [point_a, point_b, 0], offset))
    end function

! ------------------------------------------------------------------------------
    integer function add_angle(this, point_a, point_b, angle) result(id)
        !! Dimension the direction from point A to point B.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: point_a
            !! Start point.
        integer, intent(in) :: point_b
            !! End point.
        real(real64), intent(in) :: angle
            !! Radians counterclockwise from world x.

        call check_points(this, [point_a, point_b])
        id = append(this, &
            dimension_record(DIRECTION, [point_a, point_b, 0], angle))
    end function

! ------------------------------------------------------------------------------
    integer function add_included_angle(this, point_a, vertex, point_b, angle) &
        result(id)
        !! Dimension the angle at a vertex between the rays to two points.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: point_a
            !! Point on the first ray.
        integer, intent(in) :: vertex
            !! Corner of the angle.
        integer, intent(in) :: point_b
            !! Point on the second ray.
        real(real64), intent(in) :: angle
            !! Radians counterclockwise from the first ray to the second.

        call check_points(this, [point_a, vertex, point_b])
        id = append(this, dimension_record( &
            INCLUDED_ANGLE, [point_a, vertex, point_b], angle))
    end function

! ------------------------------------------------------------------------------
    integer function add_offset(this, point, line_a, line_b, offset) result(id)
        !! Dimension the distance of a point from the line through two others.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to extend.
        integer, intent(in) :: point
            !! Measured point.
        integer, intent(in) :: line_a
            !! First point on the line.
        integer, intent(in) :: line_b
            !! Second point on the line.
        real(real64), intent(in) :: offset
            !! Positive to the left looking from A to B; zero is collinear.

        call check_points(this, [point, line_a, line_b])
        id = append(this, &
            dimension_record(LINE_OFFSET, [line_a, line_b, point], offset))
    end function

! ------------------------------------------------------------------------------
    subroutine set_dimension(this, id, value)
        !! Change a dimension's value; the next build uses it.
        class(planar_dimension_builder), intent(inout) :: this
            !! Builder to change.
        integer, intent(in) :: id
            !! Identifier from an add function.
        real(real64), intent(in) :: value
            !! New length or angle.
        integer :: n

        n = 0
        if (allocated(this%dimensions)) n = size(this%dimensions)
        if (id < 1 .or. id > n) &
            error stop "planar builder: invalid dimension"
        call check_value(this%dimensions(id)%kind, value)
        this%dimensions(id)%value = value
    end subroutine

! ------------------------------------------------------------------------------
    integer function remaining_freedom(this) result(n)
        !! Count the independent ways the points can still move at the solved
        !! positions. Zero means fully dimensioned, and -1 that they could not
        !! be solved.
        class(planar_dimension_builder), intent(in) :: this
            !! Builder to inspect.
        real(real64), allocatable, dimension(:,:) :: points, jac, left, right
        real(real64), allocatable, dimension(:) :: residual, singular
        integer :: status, info

        n = -1
        call this%resolve_points(points, status)
        if (status /= SOLVE_SUCCESS) return
        n = size(points)
        call evaluate(this, points, length_scale(this), residual, jac)
        if (size(residual) == 0 .or. n == 0) return
        call decompose(jac, left, singular, right, info)
        if (info /= 0) then
            n = -1
            return
        end if
        n = n - count(singular > 1.0d-8*singular(1))
    end function

! ------------------------------------------------------------------------------
    subroutine solve_dimensions(this, points, status)
        !! Move the sketched points to satisfy the dimensions by damped
        !! least squares (Levenberg-Marquardt).
        class(planar_dimension_builder), intent(in) :: this
            !! Source builder.
        real(real64), allocatable, intent(out), dimension(:,:) :: points
            !! Solved world xy positions, 2 by point count.
        integer, intent(out) :: status
            !! SOLVE_SUCCESS, SOLVE_INCONSISTENT if the dimensions conflict or
            !! the sketch is degenerate, or another SOLVE_* failure.
        integer, parameter :: max_iterations = 200
        real(real64), allocatable, dimension(:,:) :: trial, jac, trial_jac, &
            left, right
        real(real64), allocatable, dimension(:) :: residual, trial_residual, &
            singular, step
        real(real64) :: scale, tolerance, damping
        integer :: i, info

        points = this%get_points()
        status = SOLVE_SUCCESS
        scale = length_scale(this)
        call evaluate(this, points, scale, residual, jac)
        if (size(residual) == 0) return
        status = SOLVE_INVALID_INPUT
        if (.not.all(ieee_is_finite(residual))) return

        tolerance = max(1.0d-12, &
            100.0d0*epsilon(1.0d0)*maxval(abs(points))/scale)
        damping = 1.0d-3
        call decompose(jac, left, singular, right, info)
        do i = 1, max_iterations
            if (maxval(abs(residual)) <= tolerance) then
                status = SOLVE_SUCCESS
                return
            end if
            if (info /= 0 .or. damping > 1.0d12) exit
            step = -matmul(transpose(right), &
                matmul(transpose(left), residual)* &
                singular/(singular**2 + damping))
            trial = points + scale*reshape(step, shape(points))
            call evaluate(this, trial, scale, trial_residual, trial_jac)
            if (norm2(trial_residual) < norm2(residual)) then
                points = trial
                residual = trial_residual
                jac = trial_jac
                call decompose(jac, left, singular, right, info)
                damping = max(0.1d0*damping, 1.0d-12)
            else
                damping = 10.0d0*damping
            end if
        end do

        ! A stationary point with a residual means no nearby solution exists.
        status = SOLVE_NO_CONVERGENCE
        if (norm2(matmul(residual, jac)) <= &
            1.0d-6*norm2(residual)*norm2(jac)) status = SOLVE_INCONSISTENT
    end subroutine

! ------------------------------------------------------------------------------
    real(real64) function length_scale(this) result(scale)
        !! A representative length used to nondimensionalize the equations.
        class(planar_dimension_builder), intent(in) :: this
        real(real64), allocatable, dimension(:,:) :: points
        integer :: i

        points = this%get_points()
        scale = 0.0d0
        if (size(points) > 0) &
            scale = maxval(maxval(points, dim=2) - minval(points, dim=2))
        if (allocated(this%dimensions)) then
            do i = 1, size(this%dimensions)
                if (this%dimensions(i)%kind == DISTANCE) &
                    scale = max(scale, this%dimensions(i)%value)
            end do
        end if
        if (scale <= 0.0d0) scale = 1.0d0
    end function

! ------------------------------------------------------------------------------
    subroutine evaluate(this, points, scale, residual, jac)
        !! Dimensionless errors and their derivatives with respect to the
        !! point positions divided by scale.
        class(planar_dimension_builder), intent(in) :: this
        real(real64), intent(in), dimension(:,:) :: points
        real(real64), intent(in) :: scale
        real(real64), allocatable, intent(out), dimension(:) :: residual
        real(real64), allocatable, intent(out), dimension(:,:) :: jac
        real(real64), allocatable, dimension(:,:) :: sketch
        real(real64) :: d(2), e(2), w(2), normal(2), gradient(2), r, offset
        integer :: i, row, a, b, c, nd, nf

        nd = 0
        nf = 0
        if (allocated(this%dimensions)) nd = size(this%dimensions)
        if (allocated(this%fixes)) nf = size(this%fixes)
        allocate(residual(nd + 2*nf), source=0.0d0)
        allocate(jac(nd + 2*nf, size(points)), source=0.0d0)

        do i = 1, nd
            associate (item => this%dimensions(i))
                a = item%points(1)
                b = item%points(2)
                c = item%points(3)
                d = points(:,b) - points(:,a)
                select case (item%kind)
                case (DISTANCE)
                    r = norm2(d)
                    ! Coincident points are separated along x.
                    gradient = [1.0d0, 0.0d0]
                    if (r > 0.0d0) gradient = d/r
                    residual(i) = (r - item%value)/scale
                    call add_gradient(i, b, gradient)
                    call add_gradient(i, a, -gradient)
                case (X_DISTANCE, Y_DISTANCE)
                    gradient = 0.0d0
                    gradient(item%kind - X_DISTANCE + 1) = 1.0d0
                    residual(i) = &
                        (dot_product(gradient, d) - item%value)/scale
                    call add_gradient(i, b, gradient)
                    call add_gradient(i, a, -gradient)
                case (DIRECTION)
                    residual(i) = wrap(atan2(d(2), d(1)) - item%value)
                    gradient = scale*turn_gradient(d)
                    call add_gradient(i, b, gradient)
                    call add_gradient(i, a, -gradient)
                case (INCLUDED_ANGLE)
                    ! B is the vertex, and d runs from A to it.
                    e = points(:,c) - points(:,b)
                    residual(i) = wrap(atan2(e(2), e(1)) - &
                        atan2(-d(2), -d(1)) - item%value)
                    gradient = scale*turn_gradient(e)
                    call add_gradient(i, c, gradient)
                    call add_gradient(i, b, -gradient)
                    gradient = scale*turn_gradient(-d)
                    call add_gradient(i, a, -gradient)
                    call add_gradient(i, b, gradient)
                case (LINE_OFFSET)
                    w = points(:,c) - points(:,a)
                    r = norm2(d)
                    if (r > 0.0d0) then
                        normal = [-d(2), d(1)]/r
                        offset = dot_product(normal, w)
                        gradient = [w(2), -w(1)]/r - offset*d/r**2
                    else
                        normal = [0.0d0, 1.0d0]
                        offset = w(2)
                        gradient = 0.0d0
                    end if
                    residual(i) = (offset - item%value)/scale
                    call add_gradient(i, c, normal)
                    call add_gradient(i, b, gradient)
                    call add_gradient(i, a, -normal - gradient)
                end select
            end associate
        end do

        row = nd
        do i = 1, nf
            a = this%fixes(i)%point
            d = 0.0d0
            if (allocated(this%fixes(i)%position)) then
                d = this%fixes(i)%position
            else
                if (.not.allocated(sketch)) sketch = this%get_points()
                d = sketch(:,a)
            end if
            residual(row+1:row+2) = (points(:,a) - d)/scale
            call add_gradient(row+1, a, [1.0d0, 0.0d0])
            call add_gradient(row+2, a, [0.0d0, 1.0d0])
            row = row + 2
        end do
    contains
        subroutine add_gradient(equation, point, values)
            !! Accumulate one point's derivatives into a row.
            integer, intent(in) :: equation
            integer, intent(in) :: point
            real(real64), intent(in) :: values(2)

            jac(equation,2*point-1:2*point) = &
                jac(equation,2*point-1:2*point) + values
        end subroutine
    end subroutine

! ------------------------------------------------------------------------------
    pure function turn_gradient(d) result(gradient)
        !! Derivative of atan2(d(2), d(1)) with respect to d.
        real(real64), intent(in) :: d(2)
        real(real64) :: gradient(2)

        gradient = 0.0d0
        if (any(d /= 0.0d0)) gradient = [-d(2), d(1)]/dot_product(d, d)
    end function

! ------------------------------------------------------------------------------
    pure real(real64) function wrap(angle)
        !! Map an angle difference into [-pi, pi].
        real(real64), intent(in) :: angle

        wrap = atan2(sin(angle), cos(angle))
    end function

! ------------------------------------------------------------------------------
    subroutine decompose(matrix, left, singular, right, info)
        !! Economy singular value decomposition of a nonempty matrix.
        real(real64), intent(in), dimension(:,:) :: matrix
        real(real64), allocatable, intent(out), dimension(:,:) :: left
        real(real64), allocatable, intent(out), dimension(:) :: singular
        real(real64), allocatable, intent(out), dimension(:,:) :: right
        integer, intent(out) :: info
        real(real64), allocatable, dimension(:,:) :: copy
        real(real64), allocatable, dimension(:) :: work
        integer :: m, n, k

        m = size(matrix, 1)
        n = size(matrix, 2)
        k = min(m, n)
        copy = matrix
        allocate(left(m,k), singular(k), right(k,n))
        allocate(work(max(1, 3*k + max(m, n), 5*k)))
        call dgesvd('S', 'S', m, n, copy, m, singular, left, m, right, k, &
            work, size(work), info)
    end subroutine

! ------------------------------------------------------------------------------
    integer function append(this, record) result(id)
        !! Validate the value and store a dimension.
        class(planar_dimension_builder), intent(inout) :: this
        type(dimension_record), intent(in) :: record

        call check_value(record%kind, record%value)
        if (.not.allocated(this%dimensions)) allocate(this%dimensions(0))
        this%dimensions = [this%dimensions, record]
        id = size(this%dimensions)
    end function

! ------------------------------------------------------------------------------
    subroutine check_value(kind, value)
        !! Reject unusable dimension values.
        integer, intent(in) :: kind
        real(real64), intent(in) :: value

        if (.not.ieee_is_finite(value) .or. &
            (kind == DISTANCE .and. value <= 0.0d0)) &
            error stop "planar builder: invalid dimension value"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_points(this, ids)
        !! Reject unknown or repeated points.
        class(planar_dimension_builder), intent(in) :: this
        integer, intent(in), dimension(:) :: ids
        integer :: i, n

        associate (points => this%get_points())
            n = size(points, 2)
        end associate
        do i = 1, size(ids)
            if (ids(i) < 1 .or. ids(i) > n) &
                error stop "planar builder: invalid point"
            if (any(ids(:i-1) == ids(i))) &
                error stop "planar builder: repeated dimension point"
        end do
    end subroutine
! ------------------------------------------------------------------------------
end module
