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
module linkage_rigid_body
    !! Spatial rigid-body mass properties and body-fixed point kinematics.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_quaternions, only : quaternion, operator(*), conjg
    use lapack, only : dpotrf
    implicit none
    private
    public :: rigid_body
    public :: rigid_pose

    type :: rigid_pose
        !! Transform from a local frame into its parent frame.
        real(real64) :: position(3) = 0.0d0
            !! Local origin in parent coordinates, in length units.
        type(quaternion) :: orientation = quaternion(1.0d0, 0.0d0, &
            0.0d0, 0.0d0)
            !! Nonzero quaternion rotating local vectors into the parent.
    contains
        procedure :: point_position => pose_point_position
        procedure :: validate => pose_validate
        procedure :: compose => pose_compose
        procedure :: inverse => pose_inverse
    end type

    type :: rigid_body
        !! Mass properties in a body-fixed frame. Inertia is about the center
        !! of mass and expressed in the body frame.
        real(real64) :: mass = 1.0d0
            !! Mass, in the chosen consistent unit system.
        real(real64) :: center_of_mass(3) = 0.0d0
            !! Body-frame position of the center of mass.
        real(real64) :: inertia(3,3) = reshape([ &
            1.0d0, 0.0d0, 0.0d0, &
            0.0d0, 1.0d0, 0.0d0, &
            0.0d0, 0.0d0, 1.0d0], [3,3])
            !! Symmetric inertia tensor about the center of mass.
        type(rigid_pose), allocatable, dimension(:) :: frames
            !! Attachment poses relative to the body origin, not the mass
            !! center. Array order defines the one-based frame identifiers.
    contains
        procedure :: validate => body_validate
    end type

contains
! ------------------------------------------------------------------------------
    subroutine body_validate(this)
        !! Reject invalid spatial mass properties or frames with error stop.
        !! Positive definiteness is required, not just a positive z inertia.
        class(rigid_body), intent(in) :: this
            !! Moving body in a consistent unit system.
        real(real64) :: tensor(3,3)
        integer :: i, info

        if (.not.ieee_is_finite(this%mass) .or. &
            .not.all(ieee_is_finite(this%center_of_mass)) .or. &
            .not.all(ieee_is_finite(this%inertia))) &
            error stop "rigid body: nonfinite mass properties"
        if (this%mass <= 0.0d0) error stop "rigid body: nonpositive mass"
        tensor = this%inertia
        if (maxval(abs(tensor - transpose(tensor))) > &
            64.0d0 * epsilon(1.0d0) * maxval(abs(tensor))) &
            error stop "rigid body: asymmetric inertia"
        call dpotrf('L', 3, tensor, 3, info)
        if (info /= 0) error stop "rigid body: inertia not positive definite"
        if (allocated(this%frames)) then
            if (lbound(this%frames, 1) /= 1) &
                error stop "rigid body: attachment indices must start at one"
            do i = 1, size(this%frames)
                call this%frames(i)%validate()
            end do
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine pose_validate(this)
        !! Nonfinite poses and invalid quaternion norms cause error stop.
        class(rigid_pose), intent(in) :: this
            !! Pose to check without changing its orientation.
        real(real64) :: components(4), magnitude

        components = this%orientation%to_array()
        if (.not.all(ieee_is_finite(components)) .or. &
            .not.all(ieee_is_finite(this%position))) &
            error stop "rigid pose: nonfinite input"
        magnitude = norm2(components)
        if (.not.ieee_is_finite(magnitude) .or. magnitude <= tiny(1.0d0)) &
            error stop "rigid pose: invalid orientation"
    end subroutine

! ------------------------------------------------------------------------------
    function pose_compose(this, local) result(combined)
        !! Apply local first, then this pose. Invalid poses cause error stop.
        class(rigid_pose), intent(in) :: this
            !! Parent pose in the destination frame.
        type(rigid_pose), intent(in) :: local
            !! Child pose relative to the parent.
        type(rigid_pose) :: combined
            !! Child pose in the destination frame.
        type(quaternion) :: a, b

        call local%validate()
        combined%position = this%point_position(local%position)
        a = this%orientation
        b = local%orientation
        call a%normalize()
        call b%normalize()
        combined%orientation = a * b
    end function

! ------------------------------------------------------------------------------
    function pose_inverse(this) result(reversed)
        !! Reverse a frame transform. Invalid poses cause error stop.
        class(rigid_pose), intent(in) :: this
            !! Local-to-parent pose.
        type(rigid_pose) :: reversed
            !! Parent-to-local pose.

        call this%validate()
        reversed%orientation = conjg(this%orientation)
        call reversed%orientation%normalize()
        reversed%position = matmul(reversed%orientation%to_matrix(), &
            -this%position)
    end function

! ------------------------------------------------------------------------------
    function pose_point_position(this, point) result(world)
        !! Transform a local point to parent coordinates. Nonfinite inputs
        !! and zero, too-small, or unrepresentably large quaternion norms cause
        !! error stop.
        class(rigid_pose), intent(in) :: this
            !! Local-to-parent pose.
        real(real64), intent(in) :: point(3)
            !! Position of the point in local coordinates.
        real(real64) :: world(3)
            !! Position of the point in parent coordinates.

        call this%validate()
        if (.not.all(ieee_is_finite(point))) &
            error stop "rigid pose: nonfinite point"
        world = this%position + matmul(this%orientation%to_matrix(), point)
    end function

! ------------------------------------------------------------------------------
end module
