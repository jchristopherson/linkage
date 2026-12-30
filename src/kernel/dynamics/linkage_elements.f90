! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_elements
    !! Scalar elements act through virtual work. The same coordinate gradient
    !! maps a motor effort to body loads and defines a prescribed-motion row.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use linkage_joints, only : joint, revolute_joint, prismatic_joint
    use linkage_constraint_rows, only : constraint_row, CONSTRAINT_MOTION
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_spatial_joints, only : spatial_connection, frame_distance, &
        hinge_twist, joint_slide
    implicit none
    private
    public :: force_element
    public :: force_law
    public :: linear_spring
    public :: viscous_damper
    public :: effort_motor
    public :: compliant_stop
    public :: motion_constraint
    public :: element_set
    public :: motor_command
    public :: motion_profile
    public :: planar_projection

    abstract interface
        function motor_command(t, position, speed) result(effort)
            !! Return force or torque positive toward increasing position.
            import real64
            real(real64), intent(in) :: t
                !! Solver time, including trial and repeated evaluations.
            real(real64), intent(in) :: position
                !! Separation or relative angle in radians.
            real(real64), intent(in) :: speed
                !! Signed separation rate or angular speed.
            real(real64) :: effort
        end function

        function motion_profile(t) result(target)
            !! Return consistent displacement, velocity and acceleration.
            import real64
            real(real64), intent(in) :: t
                !! Solver time.
            real(real64) :: target(3)
        end function
    end interface

    type, abstract :: force_law
        !! Stateless scalar constitutive law. Implement effort; override
        !! potential when stored energy is known, including an explicit zero.
        !! By default speed_slope uses a central difference and the law is
        !! considered velocity dependent. Evaluations must be deterministic.
    contains
        procedure(law_effort), deferred :: effort
        procedure :: speed_slope => finite_difference_slope
        procedure :: velocity_dependent => law_velocity_dependent
        procedure :: potential => unknown_potential
        procedure :: validate => validate_law
    end type

    abstract interface
        function law_effort(this, t, position, speed, periodic) result(effort)
            !! Return signed effort positive toward increasing position.
            import force_law, real64
            class(force_law), intent(in) :: this
                !! Law and its parameters.
            real(real64), intent(in) :: t
                !! Solver time, including repeated trial evaluations.
            real(real64), intent(in) :: position
                !! Separation or revolute angle in radians.
            real(real64), intent(in) :: speed
                !! Signed separation or angular rate.
            logical, intent(in) :: periodic
                !! True for spatial hinge angles, which have no winding.
            real(real64) :: effort
                !! Finite force or torque.
        end function
    end interface

    type, extends(force_law) :: linear_spring
        !! Linear spring using the shortest deflection for spatial hinges.
        real(real64) :: stiffness = 0.0d0
            !! Nonnegative force or torque per unit displacement.
        real(real64) :: rest = 0.0d0
            !! Natural length or reference angle; lengths are nonnegative.
    contains
        procedure :: effort => spring_effort
        procedure :: speed_slope => spring_slope
        procedure :: velocity_dependent => spring_velocity_dependent
        procedure :: potential => spring_potential
        procedure :: validate => validate_spring
    end type

    type, extends(force_law) :: viscous_damper
        !! Linear viscous damper, storing no potential energy.
        real(real64) :: damping = 0.0d0
            !! Nonnegative force or torque per unit speed.
    contains
        procedure :: effort => damper_effort
        procedure :: speed_slope => damper_slope
        procedure :: potential => damper_potential
        procedure :: validate => validate_damper
    end type

    type, extends(force_law) :: effort_motor
        !! Constant effort plus an optional user command; stores no potential.
        real(real64) :: motor = 0.0d0
            !! Constant force or torque.
        procedure(motor_command), pointer, nopass :: command => null()
            !! Optional deterministic command; must outlive model and results.
    contains
        procedure :: effort => motor_effort
        procedure :: potential => motor_potential
        procedure :: validate => validate_motor
    end type

    type, extends(force_law) :: compliant_stop
        !! One unilateral linear stop with bounded viscous damping.
        real(real64) :: limit = 0.0d0
            !! Coordinate at first contact.
        real(real64) :: stiffness = 0.0d0
            !! Nonnegative spring stiffness.
        real(real64) :: damping = 0.0d0
            !! Nonnegative viscous damping coefficient.
        logical :: upper = .true.
            !! True for an upper bound; false for a lower bound.
    contains
        procedure :: effort => stop_effort
        procedure :: speed_slope => stop_slope
        procedure :: potential => stop_potential
        procedure :: validate => validate_stop
    end type

    type :: force_element
        !! Owned scalar law and mount. Use hinge for revolute rotation,
        !! joint_id for prismatic translation, or frames on distinct bodies.
        integer :: hinge = 0
            !! Revolute joint index, or zero for a distance mount.
        integer :: body_a = 0, body_b = 0, frame_a = 1, frame_b = 1
            !! Body and attachment-frame indices for a distance mount.
        integer :: joint_id = 0
            !! Prismatic joint index for signed axial displacement.
        class(force_law), allocatable, private :: law
    contains
        procedure :: set_law
        procedure :: get_law
    end type

    interface force_element
        module procedure make_force_element
    end interface

    type :: motion_constraint
        !! Prescribed displacement, speed and acceleration on a scalar mount.
        !! Use joint_id for a signed slider, hinge for a revolute joint, or
        !! body and frame indices for an unsigned frame distance.
        integer :: hinge = 0
            !! Revolute joint index, or zero for a distance mount.
        integer :: body_a = 0, body_b = 0, frame_a = 1, frame_b = 1
            !! Body and attachment-frame indices for a distance mount.
        procedure(motion_profile), pointer, nopass :: profile => null()
            !! Required profile; must outlive the model and results.
        integer :: joint_id = 0
            !! Prismatic joint index for signed axial displacement.
    end type

    type :: component
        type(force_element) :: element
        procedure(motion_profile), pointer, nopass :: motion => null()
        type(spatial_connection) :: link
        integer :: row = 0
            !! One-based index within the trailing motion block, zero for loads.
    end type

    type :: element_set
        !! Shared element equations inherited by planar and spatial models.
        private
        type(component), allocatable, dimension(:) :: items
        integer :: rows = 0
        integer :: stride = 7
        integer :: moving_count = 0
        integer :: base_rows = 0
    contains
        procedure :: compile_elements
        procedure :: reduce_elements
        procedure :: motion_count
        procedure :: map_motion_rows
        procedure :: velocity_dependent
        procedure :: element_connectivity
        procedure :: element_count
        procedure :: motion_rows
        procedure :: time_derivatives
        procedure :: add_loads
        procedure :: velocity_jacobian
        procedure :: spring_energy
        procedure :: element_effort
    end type

contains
! ------------------------------------------------------------------------------
    subroutine get_law(this, law)
        !! Return an independent copy of the element's law, if assigned.
        class(force_element), intent(in) :: this
            !! Element to inspect.
        class(force_law), allocatable, intent(out) :: law
            !! Copied law; unallocated if no law has been assigned.

        if (allocated(this%law)) allocate(law, source=this%law)
    end subroutine

! ------------------------------------------------------------------------------
    function make_force_element(hinge, body_a, body_b, frame_a, frame_b, &
        law, joint_id) result(element)
        !! Construct an element. A law is required before initialization.
        integer, intent(in), optional :: hinge
            !! Revolute joint index; zero selects a distance mount.
        integer, intent(in), optional :: body_a
            !! First body index, or zero for ground.
        integer, intent(in), optional :: body_b
            !! Second body index, or zero for ground.
        integer, intent(in), optional :: frame_a
            !! First attachment frame index.
        integer, intent(in), optional :: frame_b
            !! Second attachment frame index.
        class(force_law), intent(in), optional :: law
            !! Law copied into the element.
        integer, intent(in), optional :: joint_id
            !! Prismatic joint index for a signed axial mount.
        type(force_element) :: element
            !! Constructed element.

        if (present(hinge)) element%hinge = hinge
        if (present(body_a)) element%body_a = body_a
        if (present(body_b)) element%body_b = body_b
        if (present(frame_a)) element%frame_a = frame_a
        if (present(frame_b)) element%frame_b = frame_b
        if (present(joint_id)) element%joint_id = joint_id
        if (present(law)) call element%set_law(law)
    end function

! ------------------------------------------------------------------------------
    subroutine set_law(this, law)
        !! Replace the law with an owned copy.
        class(force_element), intent(inout) :: this
            !! Element to update.
        class(force_law), intent(in) :: law
            !! Law to copy; pointer components retain Fortran pointer semantics.

        if (allocated(this%law)) deallocate(this%law)
        allocate(this%law, source=law)
    end subroutine

! ------------------------------------------------------------------------------
    function finite_difference_slope(this, t, position, speed, &
        periodic) result(slope)
        !! Central difference in speed; the caller rejects nonfinite results.
        class(force_law), intent(in) :: this
            !! Law to evaluate.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: slope, delta
            !! Derivative of effort with respect to speed and difference step.
        delta = epsilon(1.0d0)**(1.0d0/3)*max(1.0d0,abs(speed))
        slope = (this%effort(t, position, speed+delta, periodic) - &
            this%effort(t, position, speed-delta, periodic))/(2.0d0*delta)
    end function

! ------------------------------------------------------------------------------
    logical function law_velocity_dependent(this) result(active)
        !! Conservatively assume custom laws can depend on speed.
        class(force_law), intent(in) :: this
            !! Law to inspect.
        !! Returns true unless overridden.
        active = .true.
    end function

! ------------------------------------------------------------------------------
    function unknown_potential(this, t, position, periodic) result(energy)
        !! Reject an energy query until the custom law provides its potential.
        class(force_law), intent(in) :: this
            !! Law to evaluate.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: energy
            !! Unavailable potential.
        error stop "element: potential energy unavailable"
    end function

! ------------------------------------------------------------------------------
    subroutine validate_law(this, is_length)
        !! Default validation for custom laws; override to reject invalid data.
        class(force_law), intent(in) :: this
            !! Law to validate.
        logical, intent(in) :: is_length
            !! True for a frame-distance mount.
    end subroutine

! ------------------------------------------------------------------------------
    function spring_effort(this, t, position, speed, periodic) result(effort)
        !! Return the restoring force or torque.
        class(linear_spring), intent(in) :: this
            !! Spring parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: effort, dx
            !! Signed effort and deflection.
        dx = position - this%rest
        if (periodic) dx = atan2(sin(dx),cos(dx))
        effort = -this%stiffness*dx
    end function

! ------------------------------------------------------------------------------
    function spring_slope(this, t, position, speed, periodic) result(slope)
        !! The spring effort is independent of speed.
        class(linear_spring), intent(in) :: this
            !! Spring parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: slope
            !! Zero speed derivative.
        slope = 0.0d0
    end function

! ------------------------------------------------------------------------------
    logical function spring_velocity_dependent(this) result(active)
        !! Report that the spring effort is independent of speed.
        class(linear_spring), intent(in) :: this
            !! Spring parameters.
        active = .false.
    end function

! ------------------------------------------------------------------------------
    function spring_potential(this, t, position, periodic) result(energy)
        !! Return elastic potential using the same deflection as effort.
        class(linear_spring), intent(in) :: this
            !! Spring parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: energy, dx
            !! Potential and deflection.
        dx = position - this%rest
        if (periodic) dx = atan2(sin(dx),cos(dx))
        energy = 0.5d0*this%stiffness*dx**2
    end function

! ------------------------------------------------------------------------------
    subroutine validate_spring(this, is_length)
        !! Reject nonfinite or negative stiffness and negative rest lengths.
        class(linear_spring), intent(in) :: this
            !! Spring parameters.
        logical, intent(in) :: is_length
            !! True for a frame-distance mount.
        if (.not.all(ieee_is_finite([this%stiffness, this%rest]))) &
            error stop "element: nonfinite spring"
        if (this%stiffness < 0.0d0) error stop "element: negative stiffness"
        if (is_length .and. this%rest < 0.0d0) &
            error stop "element: negative length"
    end subroutine

! ------------------------------------------------------------------------------
    function damper_effort(this, t, position, speed, periodic) result(effort)
        !! Return the effort opposing element speed.
        class(viscous_damper), intent(in) :: this
            !! Damper parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: effort
            !! Signed force or torque.
        effort = -this%damping*speed
    end function

! ------------------------------------------------------------------------------
    function damper_slope(this, t, position, speed, periodic) result(slope)
        !! Return the analytic speed derivative.
        class(viscous_damper), intent(in) :: this
            !! Damper parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: slope
            !! Negative damping coefficient.
        slope = -this%damping
    end function

! ------------------------------------------------------------------------------
    subroutine validate_damper(this, is_length)
        !! Reject a nonfinite or negative damping coefficient.
        class(viscous_damper), intent(in) :: this
            !! Damper parameters.
        logical, intent(in) :: is_length
            !! True for a frame-distance mount.
        if (.not.ieee_is_finite(this%damping)) &
            error stop "element: nonfinite damping"
        if (this%damping < 0.0d0) error stop "element: negative damping"
    end subroutine

! ------------------------------------------------------------------------------
    function motor_effort(this, t, position, speed, periodic) result(effort)
        !! Return the bias plus any user command.
        class(effort_motor), intent(in) :: this
            !! Motor parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        real(real64), intent(in) :: speed
            !! Element speed.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: effort
            !! Signed force or torque.
        effort = this%motor
        if (associated(this%command)) &
            effort = effort + this%command(t,position,speed)
    end function

! ------------------------------------------------------------------------------
    function damper_potential(this, t, position, periodic) result(energy)
        !! A viscous damper stores no potential.
        class(viscous_damper), intent(in) :: this
            !! Damper parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: energy
            !! Zero potential.
        energy = 0.0d0
    end function

! ------------------------------------------------------------------------------
    function motor_potential(this, t, position, periodic) result(energy)
        !! The motor contribution is treated as external work.
        class(effort_motor), intent(in) :: this
            !! Motor parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Element position.
        logical, intent(in) :: periodic
            !! True for a spatial hinge.
        real(real64) :: energy
            !! Zero potential.
        energy = 0.0d0
    end function

! ------------------------------------------------------------------------------
    subroutine validate_motor(this, is_length)
        !! Reject a nonfinite constant motor effort.
        class(effort_motor), intent(in) :: this
            !! Motor parameters.
        logical, intent(in) :: is_length
            !! True for a frame-distance mount.
        if (.not.ieee_is_finite(this%motor)) &
            error stop "element: nonfinite motor"
    end subroutine

! ------------------------------------------------------------------------------
    function stop_effort(this, t, position, speed, periodic) result(effort)
        !! Return the repulsive stop effort with bounded damping.
        class(compliant_stop), intent(in) :: this
            !! Stop parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Signed mounted coordinate.
        real(real64), intent(in) :: speed
            !! Coordinate rate.
        logical, intent(in) :: periodic
            !! True for a spatial hinge using a principal angle.
        real(real64) :: effort, direction, penetration, elastic, damp

        call check_stop_angle(this, periodic)
        direction = merge(1.0d0, -1.0d0, this%upper)
        penetration = max(0.0d0, direction*(position-this%limit))
        elastic = this%stiffness*penetration
        damp = max(-elastic, min(elastic, this%damping*direction*speed))
        effort = -direction*(elastic+damp)
    end function

! ------------------------------------------------------------------------------
    function stop_slope(this, t, position, speed, periodic) result(slope)
        !! Return the speed derivative, choosing zero at saturation.
        class(compliant_stop), intent(in) :: this
            !! Stop parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Signed mounted coordinate.
        real(real64), intent(in) :: speed
            !! Coordinate rate.
        logical, intent(in) :: periodic
            !! True for a spatial hinge using a principal angle.
        real(real64) :: slope, direction, elastic

        call check_stop_angle(this, periodic)
        direction = merge(1.0d0, -1.0d0, this%upper)
        elastic = this%stiffness*max(0.0d0, direction*(position-this%limit))
        slope = 0.0d0
        if (abs(this%damping*speed) < elastic) slope = -this%damping
    end function

! ------------------------------------------------------------------------------
    function stop_potential(this, t, position, periodic) result(energy)
        !! Return the stop's stored elastic energy.
        class(compliant_stop), intent(in) :: this
            !! Stop parameters.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(in) :: position
            !! Signed mounted coordinate.
        logical, intent(in) :: periodic
            !! True for a spatial hinge using a principal angle.
        real(real64) :: energy, direction, penetration

        call check_stop_angle(this, periodic)
        direction = merge(1.0d0, -1.0d0, this%upper)
        penetration = max(0.0d0, direction*(position-this%limit))
        energy = 0.5d0*this%stiffness*penetration**2
    end function

! ------------------------------------------------------------------------------
    subroutine validate_stop(this, is_length)
        !! Reject nonfinite values or negative stiffness and damping.
        class(compliant_stop), intent(in) :: this
            !! Stop parameters.
        logical, intent(in) :: is_length
            !! True for an unsigned frame-distance mount.
        if (.not.all(ieee_is_finite([this%limit,this%stiffness,this%damping]))) &
            error stop "element: nonfinite stop"
        if (this%stiffness < 0.0d0 .or. this%damping < 0.0d0) &
            error stop "element: negative stop parameter"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine check_stop_angle(this, periodic)
        !! Reject spatial hinge limits outside the principal branch.
        class(compliant_stop), intent(in) :: this
            !! Stop parameters.
        logical, intent(in) :: periodic
            !! True for a spatial hinge using a principal angle.
        real(real64), parameter :: pi = acos(-1.0d0)
        if (periodic .and. abs(this%limit) >= pi) &
            error stop "element: spatial stop outside principal angle"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine compile_elements(this, laws, motions, bodies, ground, joints, &
        rows)
        !! Validate mounts and cache offsets relative to each mass center.
        !! Missing laws or profiles and invalid mounts cause error stop.
        class(element_set), intent(inout) :: this
            !! Replaced on each mechanism initialization.
        type(force_element), intent(in), optional, dimension(:) :: laws
            !! Elements in user order, independent of joint numbering.
        type(motion_constraint), intent(in), optional, dimension(:) :: motions
            !! Prescribed motions in user order, after the force elements.
        type(rigid_body), intent(in), dimension(:) :: bodies
            !! Validated bodies and local frames.
        type(rigid_pose), intent(in), dimension(:) :: ground
            !! World frames.
        type(joint), intent(in), dimension(:) :: joints
            !! Validated connections.
        integer, intent(in) :: rows
            !! Spatial joint rows before normalization.
        integer :: i, j, b, f, n, m

        if (allocated(this%items)) deallocate(this%items)
        n = 0
        m = 0
        if (present(laws)) n = size(laws)
        if (present(motions)) m = size(motions)
        allocate(this%items(n+m))
        this%rows = 0
        this%stride = 7
        this%moving_count = size(bodies)
        this%base_rows = rows + size(bodies)
        do i = 1, n
            this%items(i)%element = laws(i)
            if (.not.allocated(this%items(i)%element%law)) &
                error stop "element: missing force law"
        end do
        do i = 1, m
            if (.not.associated(motions(i)%profile)) &
                error stop "element: missing motion profile"
            this%items(n+i)%element%hinge = motions(i)%hinge
            this%items(n+i)%element%body_a = motions(i)%body_a
            this%items(n+i)%element%body_b = motions(i)%body_b
            this%items(n+i)%element%frame_a = motions(i)%frame_a
            this%items(n+i)%element%frame_b = motions(i)%frame_b
            this%items(n+i)%element%joint_id = motions(i)%joint_id
            this%items(n+i)%motion => motions(i)%profile
            this%items(n+i)%row = i
        end do
        this%rows = m
        do i = 1, n+m
            associate (a => this%items(i)%element, c => this%items(i)%link)
                if (allocated(a%law)) &
                    call a%law%validate(a%hinge == 0 .and. a%joint_id == 0)
                if (a%hinge /= 0 .and. a%joint_id /= 0) &
                    error stop "element: conflicting joint mounts"
                if (a%joint_id /= 0) then
                    if (a%body_a /= 0 .or. a%body_b /= 0 .or. &
                        a%frame_a /= 1 .or. a%frame_b /= 1) &
                        error stop "element: joint defines its own frames"
                    if (a%joint_id < 1 .or. a%joint_id > size(joints)) &
                        error stop "element: invalid joint index"
                    c%edge = joints(a%joint_id)
                    if (c%edge%kind /= prismatic_joint) &
                        error stop "element: expected prismatic joint"
                    c%measure = joint_slide
                else if (a%hinge == 0) then
                    if (min(a%body_a,a%body_b) < 0 .or. &
                        max(a%body_a,a%body_b) > size(bodies) .or. &
                        a%body_a == a%body_b) error stop "element: bodies"
                    c%measure = frame_distance
                    c%edge%body_a = a%body_a
                    c%edge%body_b = a%body_b
                    c%edge%frame_a = a%frame_a
                    c%edge%frame_b = a%frame_b
                else
                    if (a%body_a /= 0 .or. a%body_b /= 0 .or. &
                        a%frame_a /= 1 .or. a%frame_b /= 1) &
                        error stop "element: hinge defines its own frames"
                    if (a%hinge < 1 .or. a%hinge > size(joints)) &
                        error stop "element: invalid hinge index"
                    c%edge = joints(a%hinge)
                    if (c%edge%kind /= revolute_joint) &
                        error stop "element: expected revolute joint"
                    c%measure = hinge_twist
                end if
                do j = 1, 2
                    b = merge(c%edge%body_a, c%edge%body_b, j == 1)
                    f = merge(c%edge%frame_a, c%edge%frame_b, j == 1)
                    if (f < 1) error stop "element: invalid frame"
                    if (b == 0) then
                        if (f > size(ground)) error stop "element: ground frame"
                        c%frame(j) = ground(f)
                    else
                        if (.not.allocated(bodies(b)%frames)) &
                            error stop "element: missing frames"
                        if (f > size(bodies(b)%frames)) &
                            error stop "element: invalid body frame"
                        c%frame(j) = bodies(b)%frames(f)
                        c%frame(j)%position = c%frame(j)%position - &
                            bodies(b)%center_of_mass
                    end if
                    call c%frame(j)%orientation%normalize()
                end do
            end associate
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine reduce_elements(this, pins)
        !! Select planar coordinates only for coplanar attachment points.
        class(element_set), intent(inout) :: this
            !! Copy of a compiled element set.
        integer, intent(in) :: pins
            !! Number of planar two-row connections.
        integer :: i, j

        this%stride = 3
        this%base_rows = 2*pins
        do i = 1, this%element_count()
            do j = 1, 2
                if (this%items(i)%link%frame(j)%position(3) /= 0.0d0) &
                    error stop "element: attachment outside body plane"
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    integer function element_count(this) result(n)
        !! Number of scalar elements including prescribed actuators.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        n = 0
        if (allocated(this%items)) n = size(this%items)
    end function

! ------------------------------------------------------------------------------
    subroutine element_connectivity(this, endpoints, adjacent, positions)
        !! Complete the Newton graph. A prescribed element adds a constraint
        !! row; a rate-dependent load can couple the two body tangent blocks.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        integer, intent(inout) :: endpoints(:,:)
            !! Two body IDs per constraint, with motion rows last.
        logical, intent(inout) :: adjacent(:,:)
            !! Moving-body adjacency, excluding ground.
        logical, intent(in) :: positions
            !! Include position-dependent forces for a full DAE Jacobian.
        integer :: i, a, b, j

        do i = 1, this%element_count()
            associate (c => this%items(i))
                a = c%link%edge%body_a
                b = c%link%edge%body_b
                if (c%row > 0) then
                    j = size(endpoints,2) - this%rows + c%row
                    endpoints(:,j) = [a,b]
                else if (min(a,b) > 0 .and. (positions .or. &
                    c%element%law%velocity_dependent())) then
                    adjacent(a,b) = .true.
                    adjacent(b,a) = .true.
                end if
            end associate
        end do
    end subroutine

! ------------------------------------------------------------------------------
    logical function velocity_dependent(this) result(active)
        !! True if any force law can depend on endpoint rates.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        integer :: i

        active = .true.
        do i = 1, this%element_count()
            if (this%items(i)%row > 0) cycle
            if (this%items(i)%element%law%velocity_dependent()) return
        end do
        active = .false.
    end function

! ------------------------------------------------------------------------------
    integer function motion_count(this) result(n)
        !! Number of trailing prescribed-motion rows.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        n = this%rows
    end function

! ------------------------------------------------------------------------------
    subroutine map_motion_rows(this, map)
        !! Describe the trailing prescribed-motion rows.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        type(constraint_row), intent(inout), dimension(:) :: map
            !! One entry per constraint; only motion rows are replaced.
        integer :: i, row

        do i = 1, this%element_count()
            if (this%items(i)%row == 0) cycle
            row = size(map) - this%rows + this%items(i)%row
            associate (edge => this%items(i)%link%edge)
                map(row) = constraint_row( &
                    row=row, &
                    kind=CONSTRAINT_MOTION, &
                    index=this%items(i)%row, &
                    body_a=edge%body_a, &
                    body_b=edge%body_b, &
                    is_length=this%items(i)%element%hinge == 0 &
                )
            end associate
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_measure(c, q, x, grad, d, v, mixed)
        !! Differentiate distance using the projected relative point velocity.
        type(spatial_connection), intent(in) :: c
            !! Element with mass-center offsets.
        real(real64), intent(in), dimension(:) :: q
            !! Planar coordinates.
        real(real64), intent(out) :: x
            !! Distance or unwrapped relative rotation.
        real(real64), intent(out), dimension(:) :: grad
            !! Virtual displacement per coordinate.
        real(real64), intent(in), optional, dimension(:) :: d, v
            !! Independent curvature seeds.
        real(real64), intent(out), optional :: mixed
            !! Directional derivative of grad times v.
        real(real64) :: a(3,3), r(3,3), arm(2), tangent(2), delta(2)
        real(real64) :: point(2,size(q)), second(2), unit(2), s, theta
        real(real64) :: axis(2), offsets(2,2)
        integer :: i, k, ids(2)

        ids = [c%edge%body_a, c%edge%body_b]
        grad = 0.0d0
        if (c%measure == hinge_twist) then
            a = c%frame(1)%orientation%to_matrix()
            r = matmul(transpose(a), c%frame(2)%orientation%to_matrix())
            s = sign(1.0d0, a(3,3))
            if (ids(1) > 0) grad(3*ids(1)) = -s
            if (ids(2) > 0) grad(3*ids(2)) = s
            x = dot_product(grad,q) + atan2(r(2,1),r(1,1))
            if (present(mixed)) mixed = 0.0d0
            return
        end if
        if (c%measure == joint_slide) then
            a = c%frame(1)%orientation%to_matrix()
            axis = a(1:2,3)
            offsets(:,1) = c%frame(1)%position(1:2)
            offsets(:,2) = c%frame(2)%position(1:2)
            call planar_projection(ids, offsets, axis, q, x, grad, d, v, mixed)
            return
        end if
        delta = 0.0d0
        point = 0.0d0
        second = 0.0d0
        do i = 1, 2
            s = merge(-1.0d0, 1.0d0, i == 1)
            k = 3*ids(i)
            arm = s*c%frame(i)%position(:2)
            if (k > 0) then
                theta = q(k)
                arm = cos(theta)*arm + sin(theta)*[-arm(2),arm(1)]
                tangent = [-arm(2),arm(1)]
                delta = delta + s*q(k-2:k-1)
                point(1,k-2) = s
                point(2,k-1) = s
                point(:,k) = tangent
                if (present(mixed)) second = second - arm*d(k)*v(k)
            end if
            delta = delta + arm
        end do
        x = norm2(delta)
        if (x == 0.0d0) error stop "element: coincident frames"
        unit = delta/x
        grad = matmul(unit,point)
        if (present(mixed)) mixed = dot_product(unit,second) + &
            (dot_product(matmul(point,d), matmul(point,v)) - &
            dot_product(grad,d)*dot_product(grad,v))/x
    end subroutine

! ------------------------------------------------------------------------------
    subroutine planar_projection(ids, offsets, axis, q, x, grad, d, v, mixed)
        !! Signed projection of B minus A onto an axis fixed in A.
        integer, intent(in) :: ids(2)
        real(real64), intent(in) :: offsets(2,2), axis(2), q(:)
        real(real64), intent(out) :: x, grad(:)
        real(real64), intent(in), optional :: d(:), v(:)
        real(real64), intent(out), optional :: mixed
        real(real64) :: delta(2), point(2,size(q)), second(2), arm(2)
        real(real64) :: origin(2,2), arms(2,2)
        real(real64) :: u(2), ju(2), s, theta, da, va
        integer :: i, k

        origin = 0.0d0
        arms = 0.0d0
        point = 0.0d0
        second = 0.0d0
        do i = 1, 2
            s = merge(-1.0d0, 1.0d0, i == 1)
            k = 3*ids(i)
            arm = s*offsets(:,i)
            if (k > 0) then
                theta = q(k)
                arm = cos(theta)*arm + sin(theta)*[-arm(2),arm(1)]
                origin(:,i) = q(k-2:k-1)
                point(1,k-2) = s
                point(2,k-1) = s
                point(:,k) = [-arm(2),arm(1)]
                if (present(mixed)) second = second - arm*d(k)*v(k)
            end if
            arms(:,i) = arm
        end do
        delta = (origin(:,2)-origin(:,1)) + (arms(:,1)+arms(:,2))
        u = axis
        if (ids(1) > 0) then
            theta = q(3*ids(1))
            u = cos(theta)*axis + sin(theta)*[-axis(2),axis(1)]
        end if
        ju = [-u(2),u(1)]
        x = dot_product(u,delta)
        grad = matmul(u,point)
        if (ids(1) > 0) grad(3*ids(1)) = grad(3*ids(1)) + dot_product(ju,delta)
        if (present(mixed)) then
            da = 0.0d0
            va = 0.0d0
            if (ids(1) > 0) then
                da = d(3*ids(1))
                va = v(3*ids(1))
            end if
            mixed = dot_product(u,second) + &
                da*dot_product(ju,matmul(point,v)) + &
                va*dot_product(ju,matmul(point,d)) - da*va*x
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine measure(this, i, q, x, grad, d, v, mixed)
        !! Use the same scalar coordinate for loads and constraint derivatives.
        class(element_set), intent(in) :: this
            !! Compiled elements.
        integer, intent(in) :: i
            !! Element index.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates.
        real(real64), intent(out) :: x
            !! Element position.
        real(real64), intent(out), dimension(:) :: grad
            !! Coordinate gradient.
        real(real64), intent(in), optional, dimension(:) :: d, v
            !! Curvature seeds.
        real(real64), intent(out), optional :: mixed
            !! Mixed derivative.
        real(real64) :: value(1), block(1,7)
        integer :: side, k

        associate (c => this%items(i)%link)
            if (this%stride == 3) then
                call planar_measure(c, q, x, grad, d, v, mixed)
                return
            end if
            call c%evaluate(q, value)
            x = value(1)
            grad = 0.0d0
            do side = 1, 2
                k = 7*merge(c%edge%body_a, c%edge%body_b, side == 1)
                if (k == 0) cycle
                call c%gradient(q, side, block)
                grad(k-6:k) = block(1,:)
            end do
            if (present(mixed)) then
                call c%evaluate(q, value, d, v)
                mixed = value(1)
            end if
        end associate
    end subroutine

! ------------------------------------------------------------------------------
    function prescription(item, t) result(target)
        !! Validate the complete motion even during position initialization.
        type(component), intent(in) :: item
            !! Prescribed actuator.
        real(real64), intent(in) :: t
            !! Evaluation time.
        real(real64) :: target(3)

        target = item%motion(t)
        if (.not.all(ieee_is_finite(target))) error stop "nonfinite motion"
        if (item%link%measure == frame_distance .and. target(1) <= 0.0d0) &
            error stop "element: prescribed length must be positive"
    end function

! ------------------------------------------------------------------------------
    subroutine time_derivatives(this, t, gt, gtt)
        !! Partial time derivatives of h(q) - target(t) for DIFFEQ.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        real(real64), intent(in) :: t
            !! Solver time.
        real(real64), intent(out), dimension(:) :: gt, gtt
            !! Full constraint vectors, including time-independent rows.
        integer :: i, j
        real(real64) :: target(3)

        if (size(gt) < this%rows .or. size(gt) /= size(gtt)) &
            error stop "element: incorrect time derivative size"
        gt = 0.0d0
        gtt = 0.0d0
        do i = 1, this%element_count()
            if (this%items(i)%row == 0) cycle
            j = size(gt) - this%rows + this%items(i)%row
            target = prescription(this%items(i), t)
            gt(j) = -target(2)
            gtt(j) = -target(3)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine motion_rows(this, q, g, t, jac, d, v, curvature)
        !! Fill only trailing rows. Spatial twist errors use the nearest
        !! equivalent target, so a smooth drive can cross the angle cut.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates.
        real(real64), intent(inout), optional, dimension(:) :: g
            !! Full position residual.
        real(real64), intent(in), optional :: t
            !! Time, default zero.
        real(real64), intent(inout), optional, dimension(:,:) :: jac
            !! Full Jacobian.
        real(real64), intent(in), optional, dimension(:) :: d, v
            !! Curvature seeds.
        real(real64), intent(inout), optional, dimension(:) :: curvature
            !! Full mixed derivative.
        integer :: i, j
        real(real64) :: x, grad(size(q)), target(3), time

        time = 0.0d0
        if (present(t)) time = t
        do i = 1, this%element_count()
            if (this%items(i)%row == 0) cycle
            j = this%items(i)%row - this%rows
            if (present(curvature)) then
                call measure(this, i, q, x, grad, d, v, &
                    curvature(size(curvature)+j))
                cycle
            end if
            call measure(this, i, q, x, grad)
            if (present(jac)) jac(size(jac,1)+j,:) = grad
            if (.not.present(g)) cycle
            target = prescription(this%items(i), time)
            x = x - target(1)
            if (this%stride == 7 .and. this%items(i)%element%hinge > 0) &
                x = atan2(sin(x),cos(x))
            g(size(g)+j) = x
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function element_effort(this, id, t, q, v, lambda, gradient) result(load)
        !! Net scalar effort, positive for extension or positive B rotation.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        integer, intent(in) :: id
            !! One-based ID: force elements first, then prescribed motions.
        real(real64), intent(in) :: t
            !! Time of the sample.
        real(real64), intent(in), dimension(:) :: q, v
            !! Coordinates and physical rates.
        real(real64), intent(in), optional, dimension(:) :: lambda
            !! Full force multipliers, required for prescribed actuators.
        real(real64), intent(out), optional, dimension(:) :: gradient
            !! Virtual displacement gradient for force assembly.
        real(real64) :: load, x, speed, grad(size(q))

        if (id < 1 .or. id > this%element_count()) &
            error stop "element: invalid index"
        if (size(q) /= this%stride*this%moving_count .or. size(v) /= size(q)) &
            error stop "element: invalid state size"
        if (present(gradient)) then
            if (size(gradient) /= size(q)) error stop "element: gradient size"
        end if
        associate (item => this%items(id))
            if (item%row > 0) then
                if (.not.present(lambda)) error stop "missing actuator load"
                if (size(lambda) /= this%base_rows + this%rows) &
                    error stop "element: invalid multiplier count"
                load = -lambda(size(lambda)-this%rows+item%row)
                if (.not.ieee_is_finite(load)) error stop "nonfinite actuator"
                if (.not.present(gradient)) return
            end if
            call measure(this, id, q, x, grad)
            if (present(gradient)) gradient = grad
            if (item%row > 0) return
            speed = dot_product(grad,v)
            load = item%element%law%effort(t, x, speed, &
                this%stride == 7 .and. item%link%measure == hinge_twist)
        end associate
        if (.not.ieee_is_finite(load)) error stop "nonfinite element effort"
    end function

! ------------------------------------------------------------------------------
    subroutine add_loads(this, q, v, force, t, lambda)
        !! Include prescribed reactions only for postprocessing, never in
        !! the DAE right-hand side where GGL already supplies them.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        real(real64), intent(in), dimension(:) :: q, v
            !! Coordinates and physical rates.
        real(real64), intent(inout), dimension(:) :: force
            !! Generalized force accumulator.
        real(real64), intent(in), optional :: t
            !! Time, default zero.
        real(real64), intent(in), optional, dimension(:) :: lambda
            !! Full force multipliers for postprocessing.
        real(real64) :: time, grad(size(q)), load
        integer :: i

        time = 0.0d0
        if (present(t)) time = t
        do i = 1, this%element_count()
            if (this%items(i)%row > 0 .and. .not.present(lambda)) cycle
            load = this%element_effort(i, time, q, v, lambda, grad)
            force = force + load*grad
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine velocity_jacobian(this, q, v, t, jac)
        !! Derivative of element loads with respect to rates. Laws may
        !! override the scalar speed derivative; the default is a central
        !! difference. A nonfinite slope causes error stop.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates.
        real(real64), intent(in), dimension(:) :: v
            !! Physical rates.
        real(real64), intent(in) :: t
            !! Evaluation time.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Square matrix dF/dv of order size(q).
        real(real64) :: x, speed, slope, grad(size(q))
        integer :: i, j

        jac = 0.0d0
        do i = 1, this%element_count()
            if (this%items(i)%row > 0) cycle
            associate (a => this%items(i)%element)
                if (.not.a%law%velocity_dependent()) cycle
                call measure(this, i, q, x, grad)
                speed = dot_product(grad, v)
                slope = a%law%speed_slope(t, x, speed, &
                    this%stride == 7 .and. &
                    this%items(i)%link%measure == hinge_twist)
            end associate
            if (.not.ieee_is_finite(slope)) error stop "nonfinite element slope"
            do j = 1, size(q)
                jac(:,j) = jac(:,j) + slope*grad(j)*grad
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function spring_energy(this, q, t) result(u)
        !! Sum law potentials. Missing or nonfinite potentials cause error stop.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates.
        real(real64), intent(in), optional :: t
            !! Evaluation time; default zero.
        real(real64) :: u, x, grad(size(q)), time, value
            !! Total stored potential and evaluation workspace.
        integer :: i

        u = 0.0d0
        time = 0.0d0
        if (present(t)) time = t
        do i = 1, this%element_count()
            if (this%items(i)%row > 0) cycle
            associate (a => this%items(i)%element)
                call measure(this, i, q, x, grad)
                value = a%law%potential(time, x, &
                    this%stride == 7 .and. &
                    this%items(i)%link%measure == hinge_twist)
                if (.not.ieee_is_finite(value)) error stop "nonfinite potential"
                u = u + value
                if (.not.ieee_is_finite(u)) &
                    error stop "nonfinite total potential"
            end associate
        end do
    end function
end module
