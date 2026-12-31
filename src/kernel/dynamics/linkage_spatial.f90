! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_spatial
    !! Maximal-coordinate spatial equations for the diffeq GGL formulation.
    !! Coordinates are world mass center and scalar-first body quaternion.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linkage_mechanism, only : mechanism
    use linkage_elements, only : element_set
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_rotation, only : to_skew_symmetric
    use linkage_quaternions, only : quaternion, operator(*), conjg
    use linkage_joints, only : revolute_joint, prismatic_joint, &
        cylindrical_joint, planar_joint
    use linkage_constraint_rows, only : constraint_row, CONSTRAINT_JOINT, &
        CONSTRAINT_QUATERNION
    use lapack, only : dpotrf, dpotrs
    use linkage_spatial_joints, only : spatial_connection
    implicit none
    private
    public :: spatial_mechanism
    public :: quaternion_rate
    public :: angular_velocity

    type, extends(element_set) :: spatial_mechanism
        !! Independent snapshot. Joint rows precede one normalization row
        !! per body. Seven velocity entries include four quaternion rates.
        private
        type(rigid_body), allocatable, dimension(:) :: bodies
        type(spatial_connection), allocatable, dimension(:) :: joints
        real(real64) :: gravity(3)
        integer :: joint_rows = 0
    contains
        procedure :: initialize
        procedure :: coordinate_count
        procedure :: constraint_count
        procedure :: constraint_bodies
        procedure :: constraint_map
        procedure :: characteristic_length
        procedure :: constraints
        procedure :: jacobian
        procedure :: curvature
        procedure :: mass_matrix
        procedure :: discrete_momentum
        procedure :: external_force
        procedure :: applied_force
        procedure :: acceleration
        procedure :: joint_load
        procedure :: joint_angle
        procedure :: joint_slide
        procedure :: energy
    end type

contains
! ------------------------------------------------------------------------------
    subroutine initialize(this, model)
        !! Compile body-frame attachment points into mass-center offsets.
        !! An uninitialized mechanism causes error stop.
        class(spatial_mechanism), intent(inout) :: this
            !! Spatial equations to replace.
        type(mechanism), intent(in) :: model
            !! Physical mechanism; free bodies and floating loops are allowed.
        integer :: i, j, body, frame

        if (model%body_count() == 0) error stop "spatial: empty model"
        if (allocated(this%bodies)) deallocate(this%bodies, this%joints)
        allocate(this%bodies(model%body_count()))
        allocate(this%joints(model%joint_count()))
        this%gravity = model%get_gravity()
        this%element_set = model%get_elements()
        do i = 1, size(this%bodies)
            this%bodies(i) = model%get_body(i)
        end do
        this%joint_rows = 0
        do i = 1, size(this%joints)
            associate (c => this%joints(i))
                c%edge = model%get_joint(i)
                c%first = this%joint_rows + 1
                this%joint_rows = this%joint_rows + c%edge%constraint_count()
                c%last = this%joint_rows
                do j = 1, 2
                    body = merge(c%edge%body_a, c%edge%body_b, j == 1)
                    frame = merge(c%edge%frame_a, c%edge%frame_b, j == 1)
                    c%frame(j) = model%get_frame(body, frame)
                    call c%frame(j)%orientation%normalize()
                    if (body /= 0) c%frame(j)%position = &
                        c%frame(j)%position - this%bodies(body)%center_of_mass
                end do
            end associate
        end do
    end subroutine

! ------------------------------------------------------------------------------
    integer function coordinate_count(this) result(n)
        !! Seven coordinates per body; zero before initialization.
        class(spatial_mechanism), intent(in) :: this
            !! Model to inspect.
        n = 0
        if (allocated(this%bodies)) n = 7*size(this%bodies)
    end function

! ------------------------------------------------------------------------------
    integer function constraint_count(this) result(m)
        !! Joint, quaternion norm and motion rows; zero before initialization.
        class(spatial_mechanism), intent(in) :: this
            !! Model to inspect.
        m = this%joint_rows + this%coordinate_count()/7 + this%motion_count()
    end function

! ------------------------------------------------------------------------------
    subroutine constraint_bodies(this, endpoints)
        !! Report the two endpoint IDs of each joint or unit-norm row.
        !! Zero denotes ground or an unused endpoint. Motion rows are
        !! filled separately from the element definitions.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized spatial mechanism.
        integer, intent(out) :: endpoints(:,:)
            !! Two by constraint count, in the same order as the Jacobian.
        integer :: i

        if (any(shape(endpoints) /= [2,this%constraint_count()])) &
            error stop "spatial: constraint endpoint dimensions"
        endpoints = 0
        do i = 1, size(this%joints)
            associate (c => this%joints(i))
                endpoints(1,c%first:c%last) = c%edge%body_a
                endpoints(2,c%first:c%last) = c%edge%body_b
            end associate
        end do
        do i = 1, size(this%bodies)
            endpoints(1,this%joint_rows+i) = i
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function constraint_map(this) result(map)
        !! The source of every row of constraints and jacobian, in order. Empty
        !! before initialization.
        class(spatial_mechanism), intent(in) :: this
            !! Spatial mechanism.
        type(constraint_row), allocatable, dimension(:) :: map
            !! One entry per constraint.
        integer :: i, row, lengths

        allocate(map(this%constraint_count()))
        if (size(map) == 0) return
        do i = 1, size(this%joints)
            associate (c => this%joints(i))
                ! Translational equations precede the rotational ones.
                select case (c%edge%kind)
                case (prismatic_joint, cylindrical_joint)
                    lengths = 2
                case (planar_joint)
                    lengths = 1
                case default
                    lengths = 3
                end select
                do row = c%first, c%last
                    map(row) = constraint_row( &
                        row=row, &
                        kind=CONSTRAINT_JOINT, &
                        index=i, &
                        component=row - c%first + 1, &
                        body_a=c%edge%body_a, &
                        body_b=c%edge%body_b, &
                        joint_kind=c%edge%kind, &
                        is_length=row - c%first < lengths &
                    )
                end do
            end associate
        end do
        do i = 1, size(this%bodies)
            row = this%joint_rows + i
            map(row) = constraint_row( &
                row=row, &
                kind=CONSTRAINT_QUATERNION, &
                index=i, &
                body_a=i &
            )
        end do
        call this%map_motion_rows(map)
    end function

! ------------------------------------------------------------------------------
    real(real64) function characteristic_length(this) result(length)
        !! Mean nonzero distance from a mass center to a joint attachment, used
        !! to compare lengths with angles. One if there is no such distance.
        class(spatial_mechanism), intent(in) :: this
            !! Spatial mechanism.
        real(real64) :: distance, total
        integer :: i, j, body, count

        length = 1.0d0
        if (.not.allocated(this%joints)) return
        total = 0.0d0
        count = 0
        do i = 1, size(this%joints)
            do j = 1, 2
                associate (c => this%joints(i))
                    body = merge(c%edge%body_a, c%edge%body_b, j == 1)
                    distance = norm2(c%frame(j)%position)
                end associate
                if (body == 0 .or. distance <= 0.0d0) cycle
                total = total + distance
                count = count + 1
            end do
        end do
        if (count > 0) length = total/count
    end function

! ------------------------------------------------------------------------------
    subroutine check_state(this, q)
        !! Reject uninitialized models, invalid shapes, nonfinite coordinates
        !! and degenerate orientations. Do not require consistent trial poses.
        class(spatial_mechanism), intent(in) :: this
            !! Spatial model.
        real(real64), intent(in), dimension(:) :: q
            !! Mass-center coordinates and quaternion for each moving body.
        integer :: k

        if (.not.allocated(this%bodies)) error stop "spatial: not initialized"
        if (size(q) /= this%coordinate_count()) &
            error stop "spatial: invalid coordinate count"
        if (.not.all(ieee_is_finite(q))) error stop "spatial: nonfinite pose"
        do k = 7, size(q), 7
            if (norm2(q(k-3:k)) < sqrt(epsilon(1.0d0))) &
                error stop "spatial: degenerate quaternion"
        end do
    end subroutine

! ------------------------------------------------------------------------------
    pure function rate_map(p) result(e)
        !! E maps twice the quaternion rate to body angular velocity.
        real(real64), intent(in) :: p(4)
            !! Unit quaternion [w,x,y,z] from body to world.
        real(real64) :: e(3,4)
        integer :: i

        e(:,1) = -p(2:4)
        e(:,2:4) = -to_skew_symmetric(p(2:4))
        do i = 1, 3
            e(i,i+1) = p(1)
        end do
    end function

! ------------------------------------------------------------------------------
    function quaternion_rate(p, omega) result(rate)
        !! Convert world angular velocity to a tangent quaternion rate.
        !! Invalid orientations or velocities cause error stop.
        type(quaternion), intent(in) :: p
            !! Body-to-world orientation, normalized internally.
        real(real64), intent(in) :: omega(3)
            !! World angular velocity in radians per unit time.
        real(real64) :: rate(4)
            !! Rate for the normalized, scalar-first quaternion.
        type(rigid_pose) :: pose

        pose%orientation = p
        call pose%validate()
        if (.not.all(ieee_is_finite(omega))) error stop "invalid angular rate"
        call pose%orientation%normalize()
        rate = 0.5d0*matmul( &
            transpose(rate_map(pose%orientation%to_array())), &
            matmul(transpose(p%to_matrix()), omega) &
        )
    end function

! ------------------------------------------------------------------------------
    function angular_velocity(p, rate) result(omega)
        !! Convert quaternion rates to world angular velocity. Invalid
        !! orientations or rates cause error stop.
        type(quaternion), intent(in) :: p
            !! Scalar-first body-to-world orientation.
        real(real64), intent(in) :: rate(4)
            !! Derivative of the supplied quaternion.
        real(real64) :: omega(3)
            !! World angular velocity in radians per unit time.
        type(rigid_pose) :: pose
        real(real64) :: a(4)

        pose%orientation = p
        call pose%validate()
        if (.not.all(ieee_is_finite(rate))) error stop "invalid quaternion rate"
        call pose%orientation%normalize()
        a = pose%orientation%to_array()
        omega = matmul(p%to_matrix(), matmul(rate_map(a), rate)) * &
            (2.0d0/norm2(p%to_array()))
    end function

! ------------------------------------------------------------------------------
    subroutine constraints(this, q, g, t)
        !! Evaluate joint and norm residuals. Invalid poses or sizes stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per moving body.
        real(real64), intent(out), dimension(:) :: g
            !! Joint rows, then norm rows, then prescribed motion.
        real(real64), intent(in), optional :: t
            !! Motion profile time, default zero.
        integer :: i, k

        call check_state(this, q)
        if (size(g) /= this%constraint_count()) error stop "spatial: rows"
        do i = 1, size(this%joints)
            associate (c => this%joints(i))
                call c%evaluate(q, g(c%first:c%last))
            end associate
        end do
        do i = 1, size(this%bodies)
            k = 7*i
            g(this%joint_rows+i) = &
                0.5d0*(dot_product(q(k-3:k), q(k-3:k)) - 1.0d0)
        end do
        call this%motion_rows(q, g=g, t=t)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine jacobian(this, q, jac)
        !! Assemble G = dg/dq. Invalid poses or matrix dimensions stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per moving body.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Constraint-count by coordinate-count matrix.
        integer :: i, j, k

        call check_state(this, q)
        if (any(shape(jac) /= [this%constraint_count(),size(q)])) &
            error stop "spatial: incorrect Jacobian shape"
        jac = 0.0d0
        do i = 1, size(this%joints)
            associate (c => this%joints(i))
                do j = 1, 2
                    k = 7*merge(c%edge%body_a, c%edge%body_b, j == 1)
                    if (k == 0) cycle
                    call c%gradient(q, j, jac(c%first:c%last,k-6:k))
                end do
            end associate
        end do
        do i = 1, size(this%bodies)
            k = 7*i
            jac(this%joint_rows+i,k-3:k) = q(k-3:k)
        end do
        call this%motion_rows(q, jac=jac)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine curvature(this, q, direction, v, result)
        !! Assemble DG(q)[direction]v. Invalid sizes or states cause error stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per moving body.
        real(real64), intent(in), dimension(:) :: direction
            !! Coordinate derivative including the GGL correction.
        real(real64), intent(in), dimension(:) :: v
            !! Physical velocity and quaternion rate per body.
        real(real64), intent(out), dimension(:) :: result
            !! Mixed derivative for every constraint including norm rows.
        integer :: i, k

        call check_state(this, q)
        if (size(direction) /= size(q) .or. size(v) /= size(q) .or. &
            size(result) /= this%constraint_count()) &
            error stop "spatial: incorrect curvature shape"
        if (.not.all(ieee_is_finite(direction)) .or. &
            .not.all(ieee_is_finite(v))) error stop "spatial: nonfinite rates"
        do i = 1, size(this%joints)
            associate (c => this%joints(i))
                call c%evaluate(q, result(c%first:c%last), direction, v)
            end associate
        end do
        do i = 1, size(this%bodies)
            k = 7*i
            result(this%joint_rows+i) = dot_product(direction(k-3:k), v(k-3:k))
        end do
        call this%motion_rows(q, d=direction, v=v, curvature=result)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine mass_matrix(this, q, mass)
        !! Assemble the positive-definite physical mass block for GGL.
        !! Invalid poses or matrix dimensions cause error stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per moving body.
        real(real64), intent(out), dimension(:,:) :: mass
            !! Square matrix of order size(q), excluding multipliers.
        real(real64) :: e(3,4), p(4), inertia(3,3), radial
        integer :: i, j, k

        call check_state(this, q)
        if (any(shape(mass) /= size(q))) error stop "spatial: mass shape"
        mass = 0.0d0
        do i = 1, size(this%bodies)
            k = 7*i
            do j = k-6, k-4
                mass(j,j) = this%bodies(i)%mass
            end do
            p = q(k-3:k)
            e = rate_map(p)
            inertia = this%bodies(i)%inertia
            ! E p = 0. Fill only the missing radial direction; its generalized
            ! force is absorbed by the quaternion norm multiplier.
            radial = (inertia(1,1) + inertia(2,2) + inertia(3,3))/3.0d0
            mass(k-3:k,k-3:k) = 4.0d0*(matmul(transpose(e), &
                matmul(inertia, e)) + radial*spread(p,2,4)*spread(p,1,4))
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine discrete_momentum(this, q, w, h, momentum, tangent)
        !! Endpoint derivative of the discrete kinetic action. For a chord
        !! w = (q_new - q)/h, pass h for -D1 and zero for D2. In contrast
        !! to the GGL mass matrix, no artificial radial inertia is needed.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(in), dimension(:) :: q
            !! Starting pose.
        real(real64), intent(in), dimension(:) :: w
            !! Chord velocity, not the physical tangent velocity.
        real(real64), intent(in) :: h
            !! Step for the left momentum; zero for the right momentum.
        real(real64), intent(out), dimension(:) :: momentum
            !! Generalized momentum before constraint impulses.
        real(real64), intent(out), optional, dimension(:,:) :: tangent
            !! Derivative with respect to w at fixed starting pose.
        real(real64) :: e(3,4), b(3,4), je(3,4), spin(3), unit(4)
        integer :: i, j, k

        call check_state(this, q)
        if (size(w) /= size(q) .or. size(momentum) /= size(q)) &
            error stop "spatial: discrete momentum size"
        if (present(tangent)) then
            if (any(shape(tangent) /= size(q))) &
                error stop "spatial: momentum derivative size"
            tangent = 0.0d0
        end if
        do i = 1, size(this%bodies)
            k = 7*i
            momentum(k-6:k-4) = this%bodies(i)%mass*w(k-6:k-4)
            ! E(p)w = -E(w)p. Differentiating the squared relative
            ! quaternion vector therefore uses the opposite endpoint map.
            e = rate_map(q(k-3:k))
            b = e + h*rate_map(w(k-3:k))
            je = 4.0d0*matmul(this%bodies(i)%inertia, e)
            spin = matmul(je, w(k-3:k))
            momentum(k-3:k) = matmul(spin, b)
            if (.not.present(tangent)) cycle
            do j = k-6, k-4
                tangent(j,j) = this%bodies(i)%mass
            end do
            tangent(k-3:k,k-3:k) = matmul(transpose(b), je)
            do j = 1, 4
                unit = 0.0d0
                unit(j) = 1.0d0
                tangent(k-3:k,k-4+j) = tangent(k-3:k,k-4+j) + &
                    h*matmul(spin, rate_map(unit))
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine external_force(this, q, v, force, t)
        !! Gravity and applied elements only. The discrete rotational
        !! momentum already accounts for gyroscopic effects.
        !! Invalid poses, rates or sizes cause error stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per moving body.
        real(real64), intent(in), dimension(:) :: v
            !! World linear velocities and quaternion rates.
        real(real64), intent(out), dimension(:) :: force
            !! Generalized momentum right-hand side, size(q).
        real(real64), intent(in), optional :: t
            !! Motor command time, default zero.
        integer :: i, k

        call check_state(this, q)
        if (size(v) /= size(q) .or. size(force) /= size(q)) &
            error stop "spatial: force dimensions"
        if (.not.all(ieee_is_finite(v))) error stop "spatial: nonfinite rates"
        force = 0.0d0
        do i = 1, size(this%bodies)
            k = 7*i
            force(k-6:k-4) = this%bodies(i)%mass*this%gravity
        end do
        call this%add_loads(q, v, force, t)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine applied_force(this, q, v, force, t)
        !! GGL right-hand side including the Euler gyroscopic term.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized spatial model.
        real(real64), intent(in), dimension(:) :: q, v
            !! Poses and physical rates.
        real(real64), intent(out), dimension(:) :: force
            !! Generalized force excluding constraint reactions.
        real(real64), intent(in), optional :: t
            !! Motor command time, default zero.
        real(real64) :: e(3,4), omega(3), momentum(3)
        integer :: i, k

        call this%external_force(q, v, force, t)
        do i = 1, size(this%bodies)
            k = 7*i
            e = rate_map(q(k-3:k))
            omega = 2.0d0*matmul(e, v(k-3:k))
            momentum = matmul(this%bodies(i)%inertia, omega)
            force(k-3:k) = force(k-3:k) - 2.0d0*matmul(transpose(e), &
                matmul(to_skew_symmetric(omega), momentum))
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function acceleration(this, id, q, v, lambda, t) result(acc)
        !! Recover physical acceleration from forces and moments, without
        !! differencing output samples. Invalid inputs cause error stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        integer, intent(in) :: id
            !! Moving-body index, excluding ground.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per moving body.
        real(real64), intent(in), dimension(:) :: v
            !! World linear velocities and quaternion rates.
        real(real64), intent(in), dimension(:) :: lambda
            !! Full force multiplier block including norm rows.
        real(real64), intent(in), optional :: t
            !! Motor command time, default zero.
        real(real64) :: loads(size(q))
        real(real64) :: acc(6)
            !! World mass-center and angular accelerations.
        real(real64) :: force(3), moment(3), rotation(3,3), inertia(3,3)
        real(real64) :: omega(3), torque(3,1)
        type(quaternion) :: p
        integer :: i, k, side, info

        call check_state(this, q)
        if (id < 1 .or. id > size(this%bodies)) error stop "invalid body"
        if (size(v) /= size(q) .or. size(lambda) /= this%constraint_count() &
            .or. .not.all(ieee_is_finite(v)) .or. &
            .not.all(ieee_is_finite(lambda))) error stop "invalid load state"
        k = 7*id
        p = quaternion(q(k-3:k))
        rotation = p%to_matrix()
        inertia = this%bodies(id)%inertia
        omega = matmul(transpose(rotation), angular_velocity(p, v(k-3:k)))
        loads = 0.0d0
        call this%add_loads(q, v, loads, t, lambda)
        acc(:3) = this%gravity + loads(k-6:k-4)/this%bodies(id)%mass
        torque(:,1) = 0.5d0*matmul(rotation, &
            matmul(rate_map(q(k-3:k)), loads(k-3:k)))
        do i = 1, size(this%joints)
            associate (edge => this%joints(i)%edge)
                if (edge%body_a /= id .and. edge%body_b /= id) cycle
                side = merge(1, 2, edge%body_a == id)
            end associate
            call this%joint_load( &
                i, &
                q, &
                lambda, &
                side, &
                .false., &
                .true., &
                force, &
                moment &
            )
            acc(:3) = acc(:3) + force/this%bodies(id)%mass
            torque(:,1) = torque(:,1) + moment
        end do
        torque(:,1) = matmul(transpose(rotation), torque(:,1)) - &
            matmul(to_skew_symmetric(omega), matmul(inertia, omega))
        call dpotrf('L', 3, inertia, 3, info)
        if (info /= 0) error stop "spatial: inertia factorization failed"
        call dpotrs('L', 3, 1, inertia, 3, torque, 3, info)
        if (info /= 0) error stop "spatial: inertia solve failed"
        acc(4:6) = matmul(rotation, torque(:,1))
    end function

! ------------------------------------------------------------------------------
    subroutine energy(this, q, v, kinetic, potential, t, include_law_potential)
        !! Physical energies without auxiliary radial inertia. Invalid input
        !! causes error stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        real(real64), intent(in), dimension(:) :: q
            !! Mass centers and quaternions.
        real(real64), intent(in), dimension(:) :: v
            !! Linear velocities and quaternion rates.
        real(real64), intent(out) :: kinetic
            !! Total translational and rotational kinetic energy.
        real(real64), intent(out) :: potential
            !! Gravitational and elastic potential.
        real(real64), intent(in), optional :: t
            !! Evaluation time, default zero.
        logical, intent(in), optional :: include_law_potential
            !! Include law potentials when true; default true. When false,
            !! potential contains only gravitational energy.
        real(real64) :: omega(3), p(4)
        integer :: i, k

        call check_state(this, q)
        if (size(v) /= size(q) .or. .not.all(ieee_is_finite(v))) &
            error stop "spatial: invalid velocity"
        kinetic = 0.0d0
        potential = 0.0d0
        if (present(include_law_potential)) then
            if (include_law_potential) potential = this%spring_energy(q, t)
        else
            potential = this%spring_energy(q, t)
        end if
        do i = 1, size(this%bodies)
            k = 7*i
            p = q(k-3:k)
            omega = 2.0d0*matmul(rate_map(p), v(k-3:k))/dot_product(p,p)
            associate (b => this%bodies(i))
                kinetic = kinetic + 0.5d0*(b%mass*sum(v(k-6:k-4)**2) + &
                    dot_product(omega, matmul(b%inertia, omega)))
                potential = potential - b%mass*dot_product(this%gravity, &
                    q(k-6:k-4))
            end associate
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function joint_angle(this, id, q) result(angle)
        !! Principal revolute displacement, independent of quaternion sign.
        !! Invalid poses, indices and other joint kinds cause error stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        integer, intent(in) :: id
            !! One-based revolute joint index.
        real(real64), intent(in), dimension(:) :: q
            !! Seven coordinates per moving body.
        real(real64) :: angle
            !! Rotation of B in A about local z, in [-pi, pi] radians.
        type(quaternion) :: p(2), relative
        integer :: i, k

        call check_state(this, q)
        if (id < 1 .or. id > size(this%joints)) &
            error stop "spatial: invalid joint index"
        associate (c => this%joints(id))
            if (c%edge%kind /= revolute_joint) &
                error stop "spatial: expected revolute joint"
            do i = 1, 2
                k = 7*merge(c%edge%body_a, c%edge%body_b, i == 1)
                p(i) = c%frame(i)%orientation
                if (k /= 0) p(i) = quaternion(q(k-3:k))*p(i)
            end do
        end associate
        relative = conjg(p(1))*p(2)
        angle = atan2(2.0d0*relative%w*relative%z, &
            relative%w**2 - relative%z**2)
    end function

! ------------------------------------------------------------------------------
    function joint_slide(this, id, q) result(displacement)
        !! Signed prismatic translation of attachment B along A's local z.
        class(spatial_mechanism), intent(in) :: this
        integer, intent(in) :: id
        real(real64), intent(in) :: q(:)
        real(real64) :: displacement
        logical :: is_angle, valid

        call check_state(this, q)
        if (id < 1 .or. id > size(this%joints)) &
            error stop "spatial: invalid joint index"
        if (this%joints(id)%edge%kind /= prismatic_joint) &
            error stop "spatial: expected prismatic joint"
        call this%joints(id)%coordinate(q,1,.false.,displacement,is_angle,valid)
        if (.not.valid) error stop "spatial: invalid joint coordinate"
    end function

! ------------------------------------------------------------------------------
    subroutine joint_load(this, id, q, lambda, side, local, com, force, moment)
        !! Recover a wrench from one edge by virtual work. Invalid inputs and
        !! ground mass-center requests cause error stop.
        class(spatial_mechanism), intent(in) :: this
            !! Initialized model.
        integer, intent(in) :: id
            !! One-based joint index.
        real(real64), intent(in), dimension(:) :: q
            !! Global pose vector.
        real(real64), intent(in), dimension(:) :: lambda
            !! Force multipliers including norm and prescribed-motion rows.
        integer, intent(in) :: side
            !! One for A, two for B.
        logical, intent(in) :: local
            !! Use attachment axes rather than world axes.
        logical, intent(in) :: com
            !! Reference the mass center rather than the attachment.
        real(real64), intent(out) :: force(3)
            !! Cartesian force on the selected side.
        real(real64), intent(out) :: moment(3)
            !! Moment about the selected point.
        real(real64) :: jac(6,7), load(7), p(4), rotation(3,3), arm(3)
        type(quaternion) :: orientation
        integer :: k, m

        call check_state(this, q)
        if (id < 1 .or. id > size(this%joints) .or. side < 1 .or. side > 2) &
            error stop "spatial: invalid joint or side"
        if (size(lambda) /= this%constraint_count() .or. &
            .not.all(ieee_is_finite(lambda))) error stop "invalid multipliers"
        associate (c => this%joints(id))
            k = 7*merge(c%edge%body_a, c%edge%body_b, side == 1)
            if (com .and. k == 0) error stop "spatial: ground has no center"
            m = c%last - c%first + 1
            call c%gradient(q, side, jac(:m,:))
            load = -matmul(lambda(c%first:c%last), jac(:m,:))
            p = [1.0d0, 0.0d0, 0.0d0, 0.0d0]
            if (k /= 0) p = q(k-3:k)
            orientation = quaternion(p)
            rotation = orientation%to_matrix()
            force = load(1:3)
            moment = 0.5d0*matmul(rotation, matmul(rate_map(p), load(4:7)))
            if (.not.com) then
                arm = matmul(rotation, c%frame(side)%position)
                moment = moment - matmul(to_skew_symmetric(arm), force)
            end if
            if (local) then
                rotation = matmul(rotation, &
                    c%frame(side)%orientation%to_matrix())
                force = matmul(transpose(rotation), force)
                moment = matmul(transpose(rotation), moment)
            end if
        end associate
    end subroutine
! ------------------------------------------------------------------------------
end module
