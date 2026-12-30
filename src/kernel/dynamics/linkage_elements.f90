! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_elements
    !! Scalar elements act through virtual work. The same coordinate gradient
    !! maps a motor effort to body loads and defines a prescribed-motion row.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use linkage_joints, only : joint, revolute_joint
    use linkage_constraint_rows, only : constraint_row, CONSTRAINT_MOTION
    use linkage_rigid_body, only : rigid_body, rigid_pose
    use linkage_spatial_joints, only : spatial_connection, frame_distance, &
        hinge_twist
    implicit none
    private
    public :: force_element
    public :: element_set
    public :: motor_command
    public :: motion_profile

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

    type :: force_element
        !! Use a positive hinge ID for torsion, otherwise supply two frames.
        !! Passive and motor terms act in parallel. A prescribed actuator
        !! instead supplies whatever effort enforces its motion.
        integer :: hinge = 0
        integer :: body_a = 0, body_b = 0, frame_a = 1, frame_b = 1
        real(real64) :: stiffness = 0.0d0, damping = 0.0d0
        real(real64) :: rest = 0.0d0
            !! Natural length or reference angle.
        real(real64) :: motor = 0.0d0
            !! Constant effort bias added to the optional command.
        procedure(motor_command), pointer, nopass :: command => null()
        procedure(motion_profile), pointer, nopass :: motion => null()
    end type

    type :: component
        type(force_element) :: law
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
    subroutine compile_elements(this, laws, bodies, ground, joints, rows)
        !! Validate mounts and cache offsets relative to each mass center.
        class(element_set), intent(inout) :: this
            !! Replaced on each mechanism initialization.
        type(force_element), intent(in), dimension(:) :: laws
            !! Elements in user order, independent of joint numbering.
        type(rigid_body), intent(in), dimension(:) :: bodies
            !! Validated bodies and local frames.
        type(rigid_pose), intent(in), dimension(:) :: ground
            !! World frames.
        type(joint), intent(in), dimension(:) :: joints
            !! Validated connections.
        integer, intent(in) :: rows
            !! Spatial joint rows before normalization.
        integer :: i, j, b, f

        if (allocated(this%items)) deallocate(this%items)
        allocate(this%items(size(laws)))
        this%rows = 0
        this%stride = 7
        this%moving_count = size(bodies)
        this%base_rows = rows + size(bodies)
        do i = 1, size(laws)
            associate (a => laws(i), c => this%items(i)%link)
                if (.not.all(ieee_is_finite([a%stiffness, a%damping, &
                    a%rest, a%motor]))) error stop "element: nonfinite law"
                if (min(a%stiffness,a%damping) < 0.0d0) &
                    error stop "element: negative stiffness or damping"
                this%items(i)%law = a
                if (associated(a%motion)) then
                    if (associated(a%command) .or. a%motor /= 0.0d0 .or. &
                        a%stiffness /= 0.0d0 .or. a%damping /= 0.0d0) &
                        error stop "element: separate loads from motion"
                    this%rows = this%rows + 1
                    this%items(i)%row = this%rows
                end if
                if (a%hinge == 0) then
                    if (min(a%body_a,a%body_b) < 0 .or. &
                        max(a%body_a,a%body_b) > size(bodies) .or. &
                        a%body_a == a%body_b) error stop "element: bodies"
                    if (a%rest < 0.0d0) error stop "element: negative length"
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
            !! Number of planar revolute connections.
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
                    c%law%damping /= 0.0d0 &
                    .or. associated(c%law%command))) then
                    adjacent(a,b) = .true.
                    adjacent(b,a) = .true.
                end if
            end associate
        end do
    end subroutine

! ------------------------------------------------------------------------------
    logical function velocity_dependent(this) result(active)
        !! Only dampers and user motor laws can depend on endpoint rates.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        integer :: i

        active = .true.
        do i = 1, this%element_count()
            associate (a => this%items(i)%law)
                if (a%damping /= 0.0d0 .or. associated(a%command)) return
            end associate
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
                    index=i, &
                    body_a=edge%body_a, &
                    body_b=edge%body_b, &
                    is_length=this%items(i)%law%hinge == 0 &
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

        target = item%law%motion(t)
        if (.not.all(ieee_is_finite(target))) error stop "nonfinite motion"
        if (item%law%hinge == 0 .and. target(1) <= 0.0d0) &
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
            if (this%stride == 7 .and. this%items(i)%law%hinge > 0) &
                x = atan2(sin(x),cos(x))
            g(size(g)+j) = x
        end do
    end subroutine

! ------------------------------------------------------------------------------
    real(real64) function extension(this, i, x) result(dx)
        !! Spatial quaternions cannot store winding; use the shortest twist.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        integer, intent(in) :: i
            !! Element index.
        real(real64), intent(in) :: x
            !! Current coordinate.
        dx = x - this%items(i)%law%rest
        if (this%stride == 7 .and. this%items(i)%law%hinge > 0) &
            dx = atan2(sin(dx),cos(dx))
    end function

! ------------------------------------------------------------------------------
    function element_effort(this, id, t, q, v, lambda, gradient) result(load)
        !! Net scalar effort, positive for extension or positive B rotation.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        integer, intent(in) :: id
            !! One-based element ID.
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
            associate (a => item%law)
                load = a%motor - a%stiffness*extension(this,id,x) - &
                    a%damping*speed
                if (associated(a%command)) load = load + a%command(t,x,speed)
            end associate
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
        !! Derivative of the element loads of add_loads with respect to the
        !! rates. Dampers are analytic. A user command has no derivative, so
        !! its scalar speed slope alone is a central difference. A nonfinite
        !! slope causes error stop.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates.
        real(real64), intent(in), dimension(:) :: v
            !! Physical rates.
        real(real64), intent(in) :: t
            !! Motor command time.
        real(real64), intent(out), dimension(:,:) :: jac
            !! Square matrix dF/dv of order size(q).
        real(real64) :: x, speed, slope, delta, grad(size(q))
        integer :: i, j

        jac = 0.0d0
        do i = 1, this%element_count()
            if (this%items(i)%row > 0) cycle
            associate (a => this%items(i)%law)
                if (a%damping == 0.0d0 .and. .not.associated(a%command)) cycle
                call measure(this, i, q, x, grad)
                slope = -a%damping
                if (associated(a%command)) then
                    speed = dot_product(grad, v)
                    delta = epsilon(1.0d0)**(1.0d0/3)*max(1.0d0,abs(speed))
                    slope = slope + (a%command(t, x, speed+delta) - &
                        a%command(t, x, speed-delta))/(2.0d0*delta)
                end if
            end associate
            if (.not.ieee_is_finite(slope)) error stop "nonfinite element slope"
            do j = 1, size(q)
                jac(:,j) = jac(:,j) + slope*grad(j)*grad
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    function spring_energy(this, q) result(u)
        !! Elastic energy only; motors and dampers store no potential.
        class(element_set), intent(in) :: this
            !! Compiled equations.
        real(real64), intent(in), dimension(:) :: q
            !! Coordinates.
        real(real64) :: u, x, grad(size(q))
        integer :: i

        u = 0.0d0
        do i = 1, this%element_count()
            associate (k => this%items(i)%law%stiffness)
                if (k == 0.0d0) cycle
                call measure(this, i, q, x, grad)
                u = u + 0.5d0*k*extension(this,i,x)**2
            end associate
        end do
    end function
end module
