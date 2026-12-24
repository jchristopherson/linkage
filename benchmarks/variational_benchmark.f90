! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program variational_benchmark
    !! End-to-end comparisons, including instantaneous load recovery.
    use iso_fortran_env, only : real64, int64, compiler_version
    use ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_num_threads, omp_get_wtime
    use linkage
    use linkage_elements, only : element_set
    use diffeq, only : ode_results, ode_integrator, ggl_container, &
        ode_callback_error, bdf, rosenbrock, kennedy_carpenter_4, &
        kennedy_carpenter_5, DIFFEQ_SPARSE_DIRECT
    implicit none
    integer, parameter :: repeats = 5, jobs = 12
    real(real64), parameter :: times(3) = [0.0d0,0.008d0,0.016d0]
    character(16) :: mode
    integer, parameter :: vi = 5
    real(real64), parameter :: grid(6) = [0.0d0,0.02d0,0.04d0,0.06d0, &
        0.08d0,0.10d0], target = 1.0d-5

    call get_command_argument(1, mode)
    print '(a)', compiler_version()
    if (mode == "bdf") then
        print '(a)', "case bodies backend steps ms scaled_error"
        call race(.true.)
        call race(.false.)
        call chain(24,.false.,.false.)
        call chain(8,.true.,.false.)
        call chain(16,.true.,.false.)
        stop
    end if
    if (mode == "integrators") then
        call race(.true.)
        call race(.false.)
        stop
    end if
    print '(a)', "case bodies solver half_band total_ms setup_ms linear_ms " &
        //"other_step_ms recovery_ms max_abs_diff inertia_ms constraints_ms " &
        //"forces_ms residuals_ms remaining_ms"
    select case (mode)
    case ("", "suite")
        call chain(8, .false., .false.)
        call chain(16, .false., .false.)
        call chain(32, .false., .false.)
        call chain(64, .false., .false.)
        call chain(128, .false., .false.)
        call chain(64, .false., .true.)
        call chain(32, .true., .false.)
        call chain(64, .true., .false.)
        call chain(32, .true., .true.)
    case ("single")
        call chain(128, .false., .false.)
        call chain(64, .true., .false.)
    case ("batch")
        call chain(64, .false., .false.)
    case default
        error stop "expected suite, single, batch, integrators or bdf"
    end select
contains
! ------------------------------------------------------------------------------
    subroutine race(hub)
        !! Change connectivity, not the number of bodies or pin equations.
        !! Each link has a different orientation encoded in its local mounts.
        logical, intent(in) :: hub
        integer, parameter :: nb = 8
        character(12), parameter :: names(vi) = [character(12) :: &
            "BDF","Rosenbrock","KC4","KC5","Variational"]
        type(rigid_body) :: bodies(nb)
        type(joint) :: edges(nb)
        type(mechanism) :: assembly
        type(planar_mechanism) :: model
        type(variational_integrator) :: probe
        type(variational_profile) :: p
        real(real64) :: initial(6*nb), tip(3,0:nb), offset(3), angle
        real(real64) :: elapsed(repeats), error, seconds, setting
        real(real64), allocatable :: reference(:,:), result(:,:)
        integer :: i, parent, method, level, steps

        initial = 0.0d0
        tip(:,0) = 0.0d0
        do i = 1, nb
            parent = i-1
            if (hub .and. i > 1) parent = 1
            angle = 0.7d0*(i-1)
            offset = 0.5d0*[cos(angle),sin(angle),0.0d0]
            bodies(i)%frames = [rigid_pose(-offset),rigid_pose(offset)]
            edges(i) = joint(revolute_joint,parent,i,merge(1,2,i==1),1)
            initial(3*i-2:3*i-1) = tip(:2,parent)+offset(:2)
            tip(:,i) = tip(:,parent)+2*offset
        end do
        call assembly%initialize(bodies, edges, [rigid_pose()], &
            [0.0d0,-9.81d0,0.0d0])
        call model%initialize(assembly)
        if (mode == "bdf") then
            call compare_bdf(model,initial,merge("hub  ","chain",hub),nb)
            return
        end if
        call probe%solve(model, grid, initial, profile=p)
        if (p%method /= merge(VI_DENSE,VI_BANDED,hub)) &
            error stop "unexpected variational backend"
        print '(a,i0)', merge("hub   w=","chain w=",hub), p%bandwidth

        ! Check the reference independently of the timing search.
        call run(model, initial, vi, 256.0d0, reference, seconds, steps)
        call run(model, initial, vi, 128.0d0, result, seconds, steps)
        error = scaled_error(result, reference)
        print '(a,es11.4)', "reference refinement gap ",error
        if (error > target/100) error stop "refine reference"
        print '(a)', "integrator tolerance_or_substeps steps ms scaled_error"
        do method = 1, vi
            ! The first passing trial also warms up the selected setting.
            do level = 0, 7
                setting = merge(2.0d0**level,10.0d0**(-4-level),method==vi)
                call run(model, initial, method, setting, result, seconds, &
                    steps)
                error = scaled_error(result, reference)
                if (error <= target) exit
            end do
            if (error > target) error stop "target not met"
            do i = 1, repeats
                call run(model, initial, method, setting, result, elapsed(i), &
                    steps)
                error = max(error,scaled_error(result,reference))
                if (error > target) error stop "timed run missed target"
            end do
            print '(a,1x,es10.3,1x,i0,1x,f12.4,1x,es11.4)', names(method), &
                setting,steps,1000*elapsed(median_index(elapsed)),error
        end do
    end subroutine

! ------------------------------------------------------------------------------
    real(real64) function scaled_error(result, reference) result(value)
        !! Unit floor avoids relative errors at zero crossings.
        real(real64), intent(in) :: result(:,:), reference(:,:)
        value = maxval(abs(result(:,2:)-reference(:,2:)) / &
            max(1.0d0,abs(reference(:,2:))))
    end function

! ------------------------------------------------------------------------------
    subroutine compare_bdf(model,initial,label,nb)
        !! Compare the same BDF tolerances and grid. The two sparse paths
        !! share the colored Jacobian but not the numerical factorization.
        class(element_set), intent(in) :: model
        real(real64), intent(in) :: initial(:)
        character(*), intent(in) :: label
        integer, intent(in) :: nb
        character(8), parameter :: names(3) = ["dense   ","direct  ","graph   "]
        real(real64), allocatable :: reference(:,:), result(:,:)
        real(real64) :: elapsed(repeats,3), seconds, worst(3)
        integer :: i,j,k,steps(3)

        call run(model,initial,vi,128.0d0,reference,seconds,steps(1))
        call run(model,initial,vi,64.0d0,result,seconds,steps(1))
        if (scaled_error(result,reference) > target/100) &
            error stop "refine BDF reference"
        worst = 0.0d0
        do i = 0,repeats
            do j = 1,3
                k = 1+mod(i+j-1,3)
                call run(model,initial,1,1.0d-7,result,seconds,steps(k),k)
                worst(k) = max(worst(k),scaled_error(result,reference))
                if (worst(k) > target) error stop "BDF missed target"
                if (i > 0) elapsed(i,k) = seconds
            end do
        end do
        do k = 1,3
            print '(a,1x,i0,1x,a,1x,i0,1x,f12.4,1x,es11.4)', &
                trim(label),nb,names(k),steps(k), &
                1000*elapsed(median_index(elapsed(:,k)),k),worst(k)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine run(model,initial,method,setting,result,seconds,steps,backend)
        !! Time a fresh solver including initialization and copying its
        !! results, but not conversion to a matrix or accuracy checks.
        class(element_set), intent(in) :: model
        real(real64), intent(in) :: initial(:), setting
        integer, intent(in) :: method
        real(real64), allocatable, intent(out) :: result(:,:)
        real(real64), intent(out) :: seconds
        integer, intent(out) :: steps
        integer, intent(in), optional :: backend
        class(ode_integrator), allocatable :: adaptive
        type(variational_integrator) :: fixed
        class(ggl_container), allocatable :: dae
        type(ode_callback_error) :: err
        type(ode_results) :: raw
        real(real64), allocatable :: state(:)
        integer(int64) :: start, finish, rate
        integer :: path, columns

        path = 1
        if (present(backend)) path = backend
        select type (model)
        type is (planar_mechanism)
            columns = 1+2*(model%coordinate_count()+model%constraint_count())
        type is (spatial_mechanism)
            columns = 1+2*(model%coordinate_count()+model%constraint_count())
        end select

        call system_clock(start,rate)
        if (method == vi) then
            fixed%substeps = nint(setting)
            call fixed%solve(model, grid, initial)
            raw = fixed%get_ode_results()
        else
            select case (method)
            case (1)
                allocate(bdf :: adaptive)
            case (2)
                allocate(rosenbrock :: adaptive)
            case (3)
                allocate(kennedy_carpenter_4 :: adaptive)
            case (4)
                allocate(kennedy_carpenter_5 :: adaptive)
            end select
            if (path == 1) then
                allocate(ggl_container :: dae)
                select type (model)
                type is (planar_mechanism)
                    call configure_planar_dae(model,dae)
                type is (spatial_mechanism)
                    call configure_spatial_dae(model,dae)
                end select
            else
                allocate(sparse_linkage_dae :: dae)
                select type (dae)
                type is (sparse_linkage_dae)
                    select type (adaptive)
                    type is (bdf)
                        call configure_sparse_bdf(model,dae,adaptive)
                        if (path == 2) then
                            call adaptive%clear_custom_sparse_solver()
                            call adaptive%set_sparse_solver( &
                                DIFFEQ_SPARSE_DIRECT)
                        end if
                    end select
                end select
            end if
            allocate(state(dae%get_state_count()), source=0.0d0)
            state(:size(initial)) = initial
            call dae%initialize_multipliers(grid(1),state,args=model,err=err)
            if (err%error_flag /= 0) error stop "initial multiplier failure"
            call adaptive%set_absolute_tolerance(setting)
            call adaptive%set_relative_tolerance(setting)
            call adaptive%solve(dae, grid, state, args=model, err=err)
            if (err%error_flag /= 0) error stop "adaptive solve failed"
            raw = adaptive%get_ode_results()
        end if
        call system_clock(finish)
        seconds = real(finish-start,real64)/rate
        steps = raw%statistics%successful_steps
        result = raw%to_matrix()
        if (size(result,1) /= size(grid) .or. size(result,2) /= columns) &
            error stop "incomplete history"
        if (.not.all(ieee_is_finite(result))) error stop "nonfinite history"
        if (any(abs(result(:,1)-grid) > 1.0d-14)) error stop "wrong grid"
    end subroutine

! ------------------------------------------------------------------------------
    subroutine chain(nb, spatial, closed)
        !! Zigzag offsets give the two-ground-pin case a regular initial
        !! configuration. Only the first end is anchored in the open case.
        integer, intent(in) :: nb
        logical, intent(in) :: spatial, closed
        type(rigid_body) :: bodies(nb)
        type(rigid_pose) :: ground(2)
        type(joint) :: edges(nb+1)
        type(mechanism) :: assembly
        type(planar_mechanism) :: plane
        type(spatial_mechanism) :: space
        real(real64) :: offset(3), point(3), gravity(3), center(3)
        real(real64) :: initial(merge(14,6,spatial)*nb)
        integer :: i, k, kind, count
        character(16) :: label

        initial = 0.0d0
        point = 0.0d0
        gravity = 0.0d0
        gravity(merge(3,2,spatial)) = -9.81d0
        kind = merge(spherical_joint,revolute_joint,spatial)
        do i = 1, nb
            offset = [0.5d0,(-1)**i*0.25d0,0.0d0]
            bodies(i)%frames = [rigid_pose(-offset), rigid_pose(offset)]
            edges(i) = joint(kind,i-1,i,merge(1,2,i == 1),1)
            center = point + offset
            point = point + 2*offset
            if (spatial) then
                k = 7*i
                initial(k-6:k-4) = center
                initial(k-3) = 1.0d0
            else
                k = 3*i
                initial(k-2:k-1) = center(:2)
            end if
        end do
        count = nb
        if (closed) then
            count = nb+1
            ground(2)%position = point
            edges(count) = joint(kind,nb,0,2,2)
        end if
        call assembly%initialize(bodies, edges(:count), ground, gravity)
        label = merge("3D","2D",spatial)//merge("-loop","-open",closed)
        if (spatial) then
            call space%initialize(assembly)
            if (mode == "bdf") then
                call compare_bdf(space,initial,label,nb)
            else
                call compare(space, initial, label, nb)
            end if
        else
            call plane%initialize(assembly)
            if (mode == "bdf") then
                call compare_bdf(plane,initial,label,nb)
            else
                call compare(plane, initial, label, nb)
            end if
        end if
    end subroutine

! ------------------------------------------------------------------------------
    subroutine compare(model, initial, label, nb)
        !! Warm up both paths and alternate their order. Validation and
        !! result copying are outside each reported single-solve time.
        class(element_set), intent(in) :: model
        real(real64), intent(in) :: initial(:)
        character(*), intent(in) :: label
        integer, intent(in) :: nb
        type(variational_integrator) :: solver
        type(variational_profile) :: p, samples(repeats,2)
        type(ode_results) :: raw
        real(real64), allocatable :: reference(:,:)
        real(real64) :: gap, worst(2)
        integer :: i, j, method, mid
        character(6), parameter :: names(2) = ["dense ", "banded"]

        solver%substeps = 8
        worst = 0.0d0
        do i = 0, repeats
            do j = 1, 2
                method = merge(j,3-j,mod(i,2)==0)
                solver%linear_solver = method
                call solver%solve(model, times, initial, profile=p)
                raw = solver%get_ode_results()
                if (.not.allocated(reference)) reference = raw%to_matrix()
                gap = difference(raw, reference)
                worst(method) = max(worst(method),gap)
                if (i > 0) samples(i,method) = p
            end do
        end do
        do method = 1, 2
            mid = median_index(samples(:,method)%total)
            p = samples(mid,method)
            print '(a,1x,i0,1x,a,1x,i0,5(1x,f10.4),1x,es10.3,5(1x,f9.4))', &
                trim(label), nb, names(method), p%bandwidth, &
                1000*[p%total,p%setup,p%linear,p%steps-p%linear,p%recovery], &
                worst(method),1000*[p%inertia,p%constraints,p%forces, &
                p%residuals,p%steps-p%linear-p%inertia-p%constraints- &
                p%forces-p%residuals]
            if (mode == "batch") call batch(model, initial, method, reference)
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine batch(model, initial, method, reference)
        !! Each replica has a private solver and output. Only the immutable
        !! mechanism and initial data are shared among OpenMP workers.
        class(element_set), intent(in) :: model
        real(real64), intent(in) :: initial(:), reference(:,:)
        integer, intent(in) :: method
        type(variational_integrator) :: solvers(jobs)
        real(real64) :: start, elapsed(repeats), seconds, gap
        integer :: i, j, workers

        solvers%linear_solver = method
        solvers%substeps = 8
        gap = 0.0d0
        do i = 0, repeats
            start = omp_get_wtime()
            !$omp parallel default(none) shared(solvers,model,initial,workers)
            !$omp single
            workers = omp_get_num_threads()
            !$omp end single
            !$omp do schedule(static)
            do j = 1, jobs
                call solvers(j)%solve(model, times, initial)
            end do
            !$omp end do
            !$omp end parallel
            if (i > 0) elapsed(i) = omp_get_wtime()-start
            do j = 1, jobs
                gap = max(gap, difference(solvers(j)%get_ode_results(), &
                    reference))
            end do
        end do
        seconds = elapsed(median_index(elapsed))
        print '(a,i0,a,f10.3,a,f10.2,a,es10.3)', "workers=",workers, &
            " batch_ms=",1000*seconds," solves/s=",jobs/seconds," gap=",gap
    end subroutine

! ------------------------------------------------------------------------------
    real(real64) function difference(raw, reference) result(gap)
        !! Compare all saved coordinates, rates and both multiplier blocks.
        type(ode_results), intent(in) :: raw
        real(real64), intent(in) :: reference(:,:)
        real(real64), allocatable :: actual(:,:)

        actual = raw%to_matrix()
        if (any(shape(actual) /= shape(reference)) .or. &
            raw%count() /= size(times) .or. &
            raw%statistics%successful_steps /= 16) error stop "incomplete run"
        if (.not.all(ieee_is_finite(actual))) error stop "nonfinite benchmark"
        gap = maxval(abs(actual-reference))
        if (gap > 1.0d-7) error stop "benchmark solutions disagree"
    end function

! ------------------------------------------------------------------------------
    integer function median_index(values) result(idx)
        !! Keep all phase timings from the same median wall-time run.
        real(real64), intent(in) :: values(:)
        integer :: i

        do i = 1, size(values)
            if (count(values < values(i)) > size(values)/2) cycle
            if (count(values > values(i)) > size(values)/2) cycle
            idx = i
            return
        end do
        error stop "invalid benchmark timings"
    end function
end program
