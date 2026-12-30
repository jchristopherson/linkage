! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_constraint_rows
    !! Descriptions of where each row of a constraint Jacobian comes from.
    use linkage_joints, only : fixed_joint, revolute_joint, prismatic_joint, &
        cylindrical_joint, universal_joint, spherical_joint, planar_joint
    implicit none
    private
    public :: constraint_row
    public :: CONSTRAINT_JOINT
    public :: CONSTRAINT_MOTION
    public :: CONSTRAINT_QUATERNION

    integer, parameter :: CONSTRAINT_JOINT = 1
        !! An equation holding two attachment frames together.
    integer, parameter :: CONSTRAINT_MOTION = 2
        !! A prescribed motion of a force element.
    integer, parameter :: CONSTRAINT_QUATERNION = 3
        !! The unit length of a spatial body's orientation quaternion.

    type :: constraint_row
        !! The source of one constraint equation.
        integer :: row = 0
            !! One-based row of the constraint vector and Jacobian.
        integer :: kind = 0
            !! CONSTRAINT_JOINT, CONSTRAINT_MOTION or CONSTRAINT_QUATERNION.
        integer :: index = 0
            !! Joint, force element or body number, according to kind.
        integer :: component = 1
            !! One-based equation number within that source.
        integer :: body_a = 0
            !! First body involved, or zero for ground.
        integer :: body_b = 0
            !! Second body involved, or zero for ground or unused.
        integer :: joint_kind = 0
            !! Joint constant for joint rows, otherwise zero.
        logical :: is_length = .false.
            !! True if the equation value is a length, false if it is an angle
            !! or dimensionless.
    contains
        procedure :: describe
    end type

contains
! ------------------------------------------------------------------------------
    function describe(this) result(text)
        !! A readable name such as "joint 2 (revolute, bodies 1-2), equation 3".
        !! Body zero is ground.
        class(constraint_row), intent(in) :: this
            !! Row to name.
        character(len=:), allocatable :: text
            !! The description.
        character(len=128) :: buffer

        select case (this%kind)
        case (CONSTRAINT_JOINT)
            write(buffer, "(a,i0,3a,i0,a,i0,a,i0)") &
                "joint ", this%index, " (", trim(joint_name(this%joint_kind)), &
                ", bodies ", this%body_a, "-", this%body_b, &
                "), equation ", this%component
        case (CONSTRAINT_MOTION)
            write(buffer, "(a,i0,a,i0,a,i0,a)") &
                "prescribed motion of element ", this%index, " (bodies ", &
                this%body_a, "-", this%body_b, ")"
        case (CONSTRAINT_QUATERNION)
            write(buffer, "(a,i0)") "quaternion length of body ", this%index
        case default
            buffer = "unknown constraint"
        end select
        text = trim(buffer)
    end function

! ------------------------------------------------------------------------------
    pure function joint_name(kind) result(name)
        !! The word for a joint constant.
        integer, intent(in) :: kind
            !! One of the joint constants.
        character(len=11) :: name
            !! Blank padded name.

        select case (kind)
        case (fixed_joint)
            name = "fixed"
        case (revolute_joint)
            name = "revolute"
        case (prismatic_joint)
            name = "prismatic"
        case (cylindrical_joint)
            name = "cylindrical"
        case (universal_joint)
            name = "universal"
        case (spherical_joint)
            name = "spherical"
        case (planar_joint)
            name = "planar"
        case default
            name = "unknown"
        end select
    end function
! ------------------------------------------------------------------------------
end module
