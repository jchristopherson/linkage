! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_joints
    !! Relative motion between two indexed attachment frames. The direction
    !! A to B fixes the sign convention independently of graph traversal.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_rigid_body, only : rigid_pose
    use linkage_quaternions, only : quaternion, operator(*)
    implicit none
    private
    public :: joint
    public :: fixed_joint
    public :: revolute_joint
    public :: prismatic_joint
    public :: cylindrical_joint
    public :: universal_joint
    public :: spherical_joint
    public :: planar_joint

    integer, parameter :: fixed_joint = 1
    integer, parameter :: revolute_joint = 2
    integer, parameter :: prismatic_joint = 3
    integer, parameter :: cylindrical_joint = 4
    integer, parameter :: universal_joint = 5
    integer, parameter :: spherical_joint = 6
    integer, parameter :: planar_joint = 7

    type :: joint
        !! At zero displacement the two attachment frames coincide.
        integer :: kind = revolute_joint
            !! One of the seven joint constants in this module.
        integer :: body_a = 0
            !! Reference body, or zero for ground.
        integer :: body_b = 0
            !! Other body, or zero for ground.
        integer :: frame_a = 1
            !! One-based attachment index on body A.
        integer :: frame_b = 1
            !! One-based attachment index on body B.
    contains
        procedure :: degrees_of_freedom
        procedure :: constraint_count
        procedure :: motion
    end type

contains
! ------------------------------------------------------------------------------
    integer function degrees_of_freedom(this) result(n)
        !! Relative spatial mobility. Unknown kinds cause error stop.
        class(joint), intent(in) :: this
            !! Joint whose local coordinates are counted.

        select case (this%kind)
        case (fixed_joint)
            n = 0
        case (revolute_joint, prismatic_joint)
            n = 1
        case (cylindrical_joint, universal_joint)
            n = 2
        case (spherical_joint, planar_joint)
            n = 3
        case default
            error stop "joint: unknown kind"
        end select
    end function

! ------------------------------------------------------------------------------
    integer function constraint_count(this) result(n)
        !! Nominal spatial constraints, before considering loop redundancy.
        !! Unknown kinds cause error stop.
        class(joint), intent(in) :: this
            !! Joint whose constraints are counted.

        n = 6 - this%degrees_of_freedom()
    end function

! ------------------------------------------------------------------------------
    function motion(this, q) result(pose)
        !! Pose of attachment B in attachment A. Rotations are intrinsic,
        !! translations use A's axes. Unknown kinds, incorrect coordinate
        !! counts and nonfinite values cause error stop.
        class(joint), intent(in) :: this
            !! Joint defining the permitted motion.
        real(real64), intent(in), dimension(:) :: q
            !! Fixed: empty. Revolute: rz. Prismatic: z. Cylindrical: rz,z.
            !! Universal: rx,ry. Spherical: rz,ry,rx. Planar: x,y,rz.
            !! Rotations are radians; displacements use model length units.
        type(rigid_pose) :: pose
            !! Relative transform, excluding both body attachment offsets.
        real(real64), parameter :: x(3) = [1.0d0, 0.0d0, 0.0d0]
        real(real64), parameter :: y(3) = [0.0d0, 1.0d0, 0.0d0]
        real(real64), parameter :: z(3) = [0.0d0, 0.0d0, 1.0d0]

        if (size(q) /= this%degrees_of_freedom()) &
            error stop "joint: incorrect coordinate count"
        if (.not.all(ieee_is_finite(q))) &
            error stop "joint: nonfinite coordinates"
        select case (this%kind)
        case (fixed_joint)
            pose = rigid_pose()
        case (revolute_joint)
            pose%orientation = quaternion(q(1), z)
        case (prismatic_joint)
            pose%position(3) = q(1)
        case (cylindrical_joint)
            pose%orientation = quaternion(q(1), z)
            pose%position(3) = q(2)
        case (universal_joint)
            pose%orientation = quaternion(q(1), x) * quaternion(q(2), y)
        case (spherical_joint)
            pose%orientation = quaternion(q(1), z) * quaternion(q(2), y) * &
                quaternion(q(3), x)
        case (planar_joint)
            pose%position(1:2) = q(1:2)
            pose%orientation = quaternion(q(3), z)
        end select
    end function
! ------------------------------------------------------------------------------
end module
