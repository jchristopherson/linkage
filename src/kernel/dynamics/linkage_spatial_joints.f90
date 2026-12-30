! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_spatial_joints
    !! Local spatial constraints and their derivatives. Each edge touches at
    !! most fourteen coordinates, regardless of the size of the mechanism.
    use iso_fortran_env, only : real64
    use autodiff, only : hyperdual, assignment(=), operator(+), operator(-), &
        operator(*), operator(/), sqrt, atan2
    use linkage_joints, only : joint, fixed_joint, revolute_joint, &
        prismatic_joint, cylindrical_joint, universal_joint, spherical_joint, &
        planar_joint
    use linkage_rigid_body, only : rigid_pose
    implicit none
    private
    public :: spatial_connection
    public :: frame_distance
    public :: hinge_twist

    integer, parameter :: frame_distance = 1, hinge_twist = 2

    type :: spatial_connection
        !! Compiled joint with attachment offsets relative to mass centers.
        type(joint) :: edge
        type(rigid_pose) :: frame(2)
        integer :: first, last
            !! Inclusive joint row range in the global constraint vector.
        integer :: measure = 0
            !! Nonzero for a scalar element coordinate instead of joint rows.
    contains
        procedure :: evaluate
        procedure :: gradient
    end type

contains
! ------------------------------------------------------------------------------
    pure function product(a, b) result(c)
        !! Hamilton product retaining both derivative seeds.
        type(hyperdual), intent(in) :: a(4)
            !! Scalar-first left operand.
        type(hyperdual), intent(in) :: b(4)
            !! Scalar-first right operand.
        type(hyperdual) :: c(4)

        c(1) = a(1)*b(1) - a(2)*b(2) - a(3)*b(3) - a(4)*b(4)
        c(2) = a(1)*b(2) + a(2)*b(1) + a(3)*b(4) - a(4)*b(3)
        c(3) = a(1)*b(3) - a(2)*b(4) + a(3)*b(1) + a(4)*b(2)
        c(4) = a(1)*b(4) + a(2)*b(3) - a(3)*b(2) + a(4)*b(1)
    end function

! ------------------------------------------------------------------------------
    pure function conjugate(p) result(c)
        !! Quaternion conjugate, including derivatives.
        type(hyperdual), intent(in) :: p(4)
            !! Scalar-first operand.
        type(hyperdual) :: c(4)

        c = [p(1), -p(2), -p(3), -p(4)]
    end function

! ------------------------------------------------------------------------------
    pure function rotate_vector(p, v) result(r)
        !! Rotate a vector using a unit quaternion.
        type(hyperdual), intent(in) :: p(4)
            !! Local-to-parent unit quaternion.
        type(hyperdual), intent(in) :: v(3)
            !! Local components.
        type(hyperdual) :: r(3), t(4)

        t(1) = 0.0d0
        t(2:4) = v
        t = product(product(p, t), conjugate(p))
        r = t(2:4)
    end function

! ------------------------------------------------------------------------------
    subroutine residual(this, state, g)
        !! Evaluate the permitted-motion complement in attachment A's axes.
        !! Normalize only the geometric map: independent norm rows constrain
        !! the original coordinates even during off-manifold Newton trials.
        class(spatial_connection), intent(in) :: this
            !! Joint with normalized local orientations.
        type(hyperdual), intent(in) :: state(7,2)
            !! Seeded mass-center pose of each side; ground is identity.
        type(hyperdual), intent(out), dimension(:) :: g
            !! Local residuals, translations first then orientation.
        type(hyperdual) :: p(4), f(4), orientation(4,2), offset(3)
        type(hyperdual) :: r(3,2), delta(3), relative(4), length
        integer :: i, j

        f = hyperdual(0.0d0, 0.0d0, 0.0d0, 0.0d0)
        offset = hyperdual(0.0d0, 0.0d0, 0.0d0, 0.0d0)
        do i = 1, 2
            p = state(4:7,i)
            length = sqrt(p(1)*p(1) + p(2)*p(2) + p(3)*p(3) + p(4)*p(4))
            do j = 1, 4
                p(j) = p(j) / length
            end do
            f%x = this%frame(i)%orientation%to_array()
            orientation(:,i) = product(p, f)
            offset%x = this%frame(i)%position
            r(:,i) = rotate_vector(p, offset)
        end do
        p = conjugate(orientation(:,1))
        do i = 1, 3
            delta(i) = (state(i,1) - state(i,2)) + (r(i,1) - r(i,2))
        end do
        if (this%measure == frame_distance) then
            length = delta(1)*delta(1) + delta(2)*delta(2) + delta(3)*delta(3)
            if (length%x <= 0.0d0) error stop "element: coincident frames"
            g(1) = sqrt(length)
            return
        end if
        relative = product(p, orientation(:,2))
        if (this%measure == hinge_twist) then
            ! Double the relative half-angle without choosing a quaternion
            ! sign. The derivative is the free-axis virtual rotation.
            associate (w => relative(1), z => relative(4))
                if (w%x*w%x + z%x*z%x <= epsilon(1.0d0)) &
                    error stop "element: undefined hinge twist"
                g(1) = atan2(2.0d0*w*z, w*w-z*z)
            end associate
            return
        end if
        delta = rotate_vector(p, delta)
        select case (this%edge%kind)
        case (fixed_joint)
            g = [delta, relative(2:4)]
        case (revolute_joint)
            g = [delta, relative(2:3)]
        case (prismatic_joint)
            g = [delta(1:2), relative(2:4)]
        case (cylindrical_joint)
            g = [delta(1:2), relative(2:3)]
        case (universal_joint)
            ! Intrinsic Rx Ry requires A's x axis perpendicular to B's y.
            g(1:3) = delta
            g(4) = 2.0d0*(relative(2)*relative(3) - relative(1)*relative(4))
        case (spherical_joint)
            g = delta
        case (planar_joint)
            g = [delta(3), relative(2:3)]
        case default
            error stop "spatial constraint: unknown joint"
        end select
    end subroutine

! ------------------------------------------------------------------------------
    subroutine gather(this, q, state, direction, velocity)
        !! Gather the two endpoint poses and optional derivative seeds.
        class(spatial_connection), intent(in) :: this
            !! Compiled connection.
        real(real64), intent(in), dimension(:) :: q
            !! Validated global coordinates.
        type(hyperdual), intent(out) :: state(7,2)
            !! Ground contributes the identity pose with zero rates.
        real(real64), intent(in), optional, dimension(:) :: direction
            !! Global GGL coordinate rates; provide both seeds or neither.
        real(real64), intent(in), optional, dimension(:) :: velocity
            !! Global physical velocity seed.
        integer :: i, k, ids(2)

        ids = [this%edge%body_a, this%edge%body_b]
        state = hyperdual(0.0d0, 0.0d0, 0.0d0, 0.0d0)
        state(4,:)%x = 1.0d0
        do i = 1, 2
            if (ids(i) == 0) cycle
            k = 7*ids(i)
            state(:,i)%x = q(k-6:k)
            if (present(direction)) state(:,i)%dx = direction(k-6:k)
            if (present(velocity)) state(:,i)%dy = velocity(k-6:k)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine evaluate(this, q, values, direction, velocity)
        !! Evaluate residuals or their mixed derivative for GGL.
        class(spatial_connection), intent(in) :: this
            !! Compiled connection.
        real(real64), intent(in), dimension(:) :: q
            !! Validated global coordinates.
        real(real64), intent(out), dimension(:) :: values
            !! This joint's rows only.
        real(real64), intent(in), optional, dimension(:) :: direction
            !! Global GGL coordinate rates; provide both seeds or neither.
        real(real64), intent(in), optional, dimension(:) :: velocity
            !! Global physical velocity seed.
        type(hyperdual) :: state(7,2), g(size(values))

        call gather(this, q, state, direction, velocity)
        call residual(this, state, g)
        if (present(direction)) then
            values = g%dxy
        else
            values = g%x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine gradient(this, q, side, jac)
        !! Differentiate one endpoint. A virtual ground displacement allows
        !! recovery of support reactions without adding ground to the DAE.
        class(spatial_connection), intent(in) :: this
            !! Compiled connection.
        real(real64), intent(in), dimension(:) :: q
            !! Validated global coordinates.
        integer, intent(in) :: side
            !! One for A or two for B.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Local row count by seven derivative block.
        type(hyperdual) :: state(7,2), g(size(jac,1))
        integer :: i

        call gather(this, q, state)
        ! Two independent first derivatives per hyper-dual evaluation.
        do i = 1, 7, 2
            state(i,side)%dx = 1.0d0
            if (i < 7) state(i+1,side)%dy = 1.0d0
            call residual(this, state, g)
            jac(:,i) = g%dx
            if (i < 7) jac(:,i+1) = g%dy
            state(:,side)%dx = 0.0d0
            state(:,side)%dy = 0.0d0
        end do
    end subroutine
! ------------------------------------------------------------------------------
end module
