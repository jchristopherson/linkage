! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_reactions
    !! Recover physical loads from constraint force multipliers.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_planar, only : planar_mechanism, planar_revolute_joint
    use linkage_joints, only : prismatic_joint
    use linkage_rotation, only : rotate_z
    use linkage_spatial, only : spatial_mechanism
    implicit none
    private
    public :: joint_reaction
    public :: recover_joint_reaction

    type :: joint_reaction
        !! Constraint load on one side of a joint, excluding applied loads.
        real(real64) :: force(3) = 0.0d0
            !! Cartesian force in the requested axes.
        real(real64) :: moment(3) = 0.0d0
            !! Moment about the requested point, in force times length.
    end type

    interface recover_joint_reaction
        module procedure planar_reaction, spatial_reaction
    end interface

contains
! ------------------------------------------------------------------------------
    function spatial_reaction(model, id, q, lambda, on_a, local, &
        about_com) result(load)
        !! Recover a spatial joint wrench. Invalid inputs or a ground
        !! mass-center request cause error stop.
        type(spatial_mechanism), intent(in) :: model
            !! Initialized spatial equations.
        integer, intent(in) :: id
            !! One-based joint index.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per body.
        real(real64), intent(in), dimension(:) :: lambda
            !! Force multipliers including norm rows, excluding GGL mu.
        logical, intent(in), optional :: on_a
            !! True for side A, default B.
        logical, intent(in), optional :: local
            !! Use selected attachment axes instead of world axes.
        logical, intent(in), optional :: about_com
            !! Use the mass center rather than the selected attachment.
        type(joint_reaction) :: load
            !! Constraint wrench on the chosen side.
        logical :: first, rotate, shift

        first = .false.
        rotate = .false.
        shift = .false.
        if (present(on_a)) first = on_a
        if (present(local)) rotate = local
        if (present(about_com)) shift = about_com
        call model%joint_load( &
            id, &
            q, &
            lambda, &
            merge(1, 2, first), &
            rotate, &
            shift, &
            load%force, &
            load%moment &
        )
    end function

! ------------------------------------------------------------------------------
    function planar_reaction(model, id, q, lambda, on_a, local, &
        about_com) result(load)
        !! Recover a planar joint load. Invalid indices, vector sizes, nonfinite data
        !! or a ground mass-center request cause error stop.
        type(planar_mechanism), intent(in) :: model
            !! Model that produced the multipliers.
        integer, intent(in) :: id
            !! One-based joint identifier in input order.
        real(real64), intent(in), dimension(:) :: q
            !! Planar positions and angles, three per moving body.
        real(real64), intent(in), dimension(:) :: lambda
            !! Force multipliers including motion rows, not GGL corrections.
        logical, intent(in), optional :: on_a
            !! Select the load on A instead of B (default).
        logical, intent(in), optional :: local
            !! Express components in the selected attachment's axes instead
            !! of world axes. This does not move the moment reference.
        logical, intent(in), optional :: about_com
            !! Shift the moment from the attachment to the mass center.
        type(joint_reaction) :: load
            !! Applied constraint wrench on the selected side.
        type(planar_revolute_joint) :: edge
        real(real64) :: rotation(3,3), r(2), axis(2), delta(2), normal(2)
        logical :: first
        integer :: body

        edge = model%get_joint(id)
        if (size(q) /= model%coordinate_count() .or. &
            size(lambda) /= model%constraint_count()) &
            error stop "joint reaction: incorrect input dimensions"
        if (.not.all(ieee_is_finite(q)) .or. &
            .not.all(ieee_is_finite(lambda))) &
            error stop "joint reaction: nonfinite state"
        first = .false.
        if (present(on_a)) first = on_a

        if (edge%kind == prismatic_joint) then
            call model%slide_geometry(id, q, axis, delta)
            normal = [-axis(2),axis(1)]
            load%force(1:2) = -lambda(2*id-1)*normal
            load%moment(3) = -lambda(2*id)
            if (first) then
                load%force = -load%force
                load%moment(3) = lambda(2*id) + &
                    lambda(2*id-1)*dot_product(axis,delta)
            end if
        else
            ! Pin constraints use g = p_A - p_B and Qc = -G^T lambda.
            load%force(1:2) = lambda(2*id-1:2*id)
            if (first) load%force = -load%force
        end if
        if (present(about_com)) then
            if (about_com) then
                r = model%moment_arm(id, q, first)
                load%moment(3) = load%moment(3) + &
                    r(1)*load%force(2) - r(2)*load%force(1)
            end if
        end if
        if (.not.present(local)) return
        if (.not.local) return
        if (first) then
            body = edge%body_a
            rotation = edge%orientation_a%to_matrix()
        else
            body = edge%body_b
            rotation = edge%orientation_b%to_matrix()
        end if
        if (body /= 0) rotation = matmul(rotate_z(q(3*body)), rotation)
        load%force = matmul(transpose(rotation), load%force)
        load%moment = matmul(transpose(rotation), load%moment)
    end function
! ------------------------------------------------------------------------------
end module
