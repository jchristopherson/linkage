! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_step_system
    !! Order and solve the nonsymmetric Newton saddle system
    !! [A, normal^T; gradient, 0]. The two constraint blocks need not agree.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use lapack, only : dgetrf, dgetrs
    use linkage_elements, only : element_set
    use linkage_planar, only : planar_mechanism, planar_revolute_joint
    use linkage_spatial, only : spatial_mechanism
    implicit none
    private
    public :: step_system
    public :: model_graph, order_system
    public :: VI_DENSE
    public :: VI_BANDED
    public :: VI_AUTO

    integer, parameter :: VI_DENSE = 1, VI_BANDED = 2, VI_AUTO = 3

    type :: step_system
        !! Symbolic ordering and reusable factor storage for one solve.
        integer :: method, bandwidth
        integer, allocatable :: permutation(:), pivots(:)
        real(real64), allocatable :: factors(:,:), work(:,:)
    contains
        procedure :: initialize
        procedure :: solve
    end type

    ! LINALG's lapack module does not currently expose the band driver.
    interface
        subroutine dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
            import real64
            integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb
            real(real64), intent(inout) :: ab(ldab,*), b(ldb,*)
            integer, intent(out) :: ipiv(*), info
        end subroutine
    end interface

contains
! ------------------------------------------------------------------------------
    subroutine initialize(this, model, n, m, method)
        !! Use structural connectivity, not a numerical Jacobian: entries
        !! that vanish in a straight starting pose may become nonzero later.
        class(step_system), intent(out) :: this
            !! Workspace owned by the calling integrator.
        class(element_set), intent(in) :: model
            !! Initialized planar or spatial equations.
        integer, intent(in) :: n, m, method
            !! Coordinates, constraints and requested factorization.
        integer :: ld, stride
        integer, allocatable :: endpoints(:,:)
        logical, allocatable :: adjacent(:,:)

        ld = n+m
        this%method = VI_DENSE
        this%bandwidth = ld-1
        ! Below the smallest profiled order, keep the dense reference path.
        if (method == VI_BANDED .or. (method == VI_AUTO .and. ld >= 40)) then
            call model_graph(model,n,m,.false.,stride,endpoints,adjacent)
            allocate(this%permutation(ld))
            call order_system(adjacent, endpoints, stride, this%permutation, &
                this%bandwidth)
            ! Pivoted band LU uses an extra lower bandwidth of fill space.
            if (method == VI_BANDED .or. 3*this%bandwidth+1 < ld) then
                this%method = VI_BANDED
                ld = 3*this%bandwidth+1
            end if
        end if
        allocate(this%pivots(n+m), this%factors(ld,n+m), this%work(n+m,1))
    end subroutine

! ------------------------------------------------------------------------------
    subroutine model_graph(model,n,m,positions,stride,endpoints,adjacent)
        !! Share physical topology between velocity-only and full tangents.
        class(element_set), intent(in) :: model
        integer, intent(in) :: n, m
        logical, intent(in) :: positions
        integer, intent(out) :: stride
        integer, allocatable, intent(out) :: endpoints(:,:)
        logical, allocatable, intent(out) :: adjacent(:,:)
        integer :: i, a, b
        type(planar_revolute_joint) :: pin

        allocate(endpoints(2,m))
        select type (model)
        type is (planar_mechanism)
            stride = 3
            do i = 1, (m-model%motion_count())/2
                pin = model%get_joint(i)
                endpoints(1,2*i-1:2*i) = pin%body_a
                endpoints(2,2*i-1:2*i) = pin%body_b
            end do
        type is (spatial_mechanism)
            stride = 7
            call model%constraint_bodies(endpoints)
        class default
            error stop "step system: unsupported model"
        end select
        allocate(adjacent(n/stride,n/stride),source=.false.)
        call model%element_connectivity(endpoints,adjacent,positions)
        do i = 1, m
            a = endpoints(1,i)
            b = endpoints(2,i)
            if (min(a,b) == 0) cycle
            adjacent(a,b) = .true.
            adjacent(b,a) = .true.
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine order_system(adjacent, endpoints, stride, perm, width)
        !! Reverse Cuthill-McKee on moving bodies. Insert each multiplier
        !! immediately after the later endpoint. Ground does not couple
        !! otherwise independent bodies through a fictitious unknown.
        logical, intent(in) :: adjacent(:,:)
            !! Symmetric structural graph including velocity couplings.
        integer, intent(in) :: endpoints(:,:), stride
            !! Constraint body IDs and coordinates per body.
        integer, intent(out) :: perm(:), width
            !! Original index at each reordered position and half-bandwidth.
        integer :: nb, n, i, j, k, a, b, head, tail, first
        integer :: queue(size(adjacent,1)), degree(size(adjacent,1))
        integer :: start(0:size(adjacent,1)), owner(size(endpoints,2))
        logical :: pending(size(adjacent,1))

        nb = size(adjacent,1)
        n = nb*stride
        degree = count(adjacent,dim=1)
        pending = .true.
        tail = 0
        do head = 1, nb
            if (head > tail) then
                ! Start another connected component at a low-degree body.
                a = minloc(degree,dim=1,mask=pending)
                tail = tail+1
                queue(tail) = a
                pending(a) = .false.
            end if
            a = queue(head)
            first = tail+1
            do b = 1, nb
                if (.not.pending(b) .or. .not.adjacent(b,a)) cycle
                pending(b) = .false.
                tail = tail+1
                j = tail
                do while (j > first)
                    if (degree(queue(j-1)) <= degree(b)) exit
                    queue(j) = queue(j-1)
                    j = j-1
                end do
                queue(j) = b
            end do
        end do

        start(0) = 0
        do i = 1, nb
            start(queue(i)) = nb+1-i
        end do
        do j = 1, size(owner)
            owner(j) = maxval(start(endpoints(:,j)))
        end do
        k = 0
        width = stride-1
        do i = 1, nb
            a = queue(nb+1-i)
            start(a) = k+1
            do j = 1, stride
                k = k+1
                perm(k) = (a-1)*stride+j
            end do
            do j = 1, size(owner)
                if (owner(j) /= i) cycle
                k = k+1
                perm(k) = n+j
                first = minval(start(endpoints(:,j)),mask=endpoints(:,j)>0)
                width = max(width,k-first)
            end do
        end do
        ! Bound all possible off-diagonal body blocks, even for a motor
        ! whose speed derivative happens to be zero at initialization.
        do a = 1, nb
            do b = a+1, nb
                if (adjacent(b,a)) width = max(width, &
                    abs(start(a)-start(b))+stride-1)
            end do
        end do
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve(this, tangent, normal, gradient, rhs, info)
        !! Assemble directly into LAPACK storage and restore the original
        !! body and multiplier order after pivoted LU.
        class(step_system), intent(inout) :: this
            !! Reusable symbolic pattern and numeric workspace.
        real(real64), intent(in) :: tangent(:,:), normal(:,:), gradient(:,:)
            !! Momentum derivative and starting/ending constraint normals.
        real(real64), intent(inout) :: rhs(:,:)
            !! Single right-hand side, overwritten with the correction.
        integer, intent(out) :: info
            !! LAPACK status; -1 for nonfinite data before factorization.
        integer :: n, total, i, j, r, c, w, ld

        n = size(tangent,1)
        total = size(rhs,1)
        info = -1
        if (.not.all(ieee_is_finite(rhs))) return
        associate (lu => this%factors)
            if (this%method == VI_DENSE) then
                lu(:n,:n) = tangent
                lu(:n,n+1:) = transpose(normal)
                lu(n+1:,:n) = gradient
                lu(n+1:,n+1:) = 0.0d0
                if (.not.all(ieee_is_finite(lu))) return
                call dgetrf(total, total, lu, total, this%pivots, info)
                if (info == 0) call dgetrs('N', total, 1, lu, total, &
                    this%pivots, rhs, total, info)
                return
            end if
            w = this%bandwidth
            ld = size(lu,1)
            lu = 0.0d0
            do j = 1, total
                c = this%permutation(j)
                this%work(j,1) = rhs(c,1)
                do i = max(1,j-w), min(total,j+w)
                    r = this%permutation(i)
                    if (r <= n .and. c <= n) then
                        lu(2*w+1+i-j,j) = tangent(r,c)
                    else if (c <= n) then
                        lu(2*w+1+i-j,j) = gradient(r-n,c)
                    else if (r <= n) then
                        lu(2*w+1+i-j,j) = normal(c-n,r)
                    end if
                end do
            end do
            if (.not.all(ieee_is_finite(lu))) return
            call dgbsv(total, w, w, 1, lu, ld, this%pivots, this%work, &
                total, info)
            if (info == 0) rhs(this%permutation,1) = this%work(:,1)
        end associate
    end subroutine
end module
