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
    use linkage_quaternions, only : quaternion
    implicit none
    private
    public :: rigid_body
    public :: rigid_pose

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
    end type

    type :: rigid_pose
        !! Position and orientation of a body frame relative to the world.
        real(real64) :: position(3) = 0.0d0
            !! World position of the body-frame origin.
        type(quaternion) :: orientation = quaternion(1.0d0, 0.0d0, &
            0.0d0, 0.0d0)
            !! Nonzero quaternion rotating body-frame vectors into the world.
    contains
        procedure :: point_position => pose_point_position
    end type

contains
! ------------------------------------------------------------------------------
    function pose_point_position(this, point) result(world)
        !! Transform a body-fixed point to world coordinates. Nonfinite inputs
        !! and zero, too-small, or unrepresentably large quaternion norms cause
        !! error stop.
        class(rigid_pose), intent(in) :: this
            !! Body-to-world pose.
        real(real64), intent(in) :: point(3)
            !! Position of the point in body coordinates.
        real(real64) :: world(3)
            !! Position of the point in world coordinates.

        real(real64) :: components(4), magnitude

        components = this%orientation%to_array()
        if (.not.all(ieee_is_finite(components)) .or. &
            .not.all(ieee_is_finite(this%position)) .or. &
            .not.all(ieee_is_finite(point))) then
            error stop "rigid pose: nonfinite input"
        end if
        magnitude = norm2(components)
        if (.not.ieee_is_finite(magnitude) .or. magnitude <= tiny(1.0d0)) &
            error stop "rigid pose: invalid orientation"
        world = this%position + matmul(this%orientation%to_matrix(), point)
    end function

! ------------------------------------------------------------------------------
end module
