! Copyright (c) 2022-2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linkage_sparse_bdf
    !! Graph-colored GGL Jacobians and a pivoted direct solver for BDF.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use diffeq, only : bdf, ggl_container, ode_callback_error, &
        sparse_linear_solver, DIFFEQ_SPARSE_FAILURE, DIFFEQ_SPARSE_SUCCESS, &
        DIFFEQ_SPARSE_NONCONVERGENCE
    use linalg, only : csr_matrix, create_csr_matrix, matmul, size
    use diffeq_errors, only : DIFFEQ_ARRAY_SIZE_ERROR, &
        DIFFEQ_INVALID_OPERATION_ERROR
    use lapack, only : dgetrf, dgetrs
    use linkage_elements, only : element_set
    use linkage_planar, only : planar_mechanism
    use linkage_spatial, only : spatial_mechanism
    use linkage_planar_dae, only : configure_planar_dae, configure_spatial_dae
    use linkage_step_system, only : model_graph, order_system
    implicit none
    private
    public :: sparse_linkage_dae, configure_sparse_bdf

    type, extends(ggl_container) :: sparse_linkage_dae
        !! Pattern belongs to one immutable mechanism, not a particular pose.
        private
        integer, allocatable :: color(:), first(:), rows(:)
    contains
        procedure :: has_sparse_jacobian => has_pattern
        procedure :: compute_sparse_jacobian => differentiate
    end type

    type, extends(sparse_linear_solver) :: graph_lu
        !! DIFFEQ owns this object after set_custom_sparse_solver.
        integer, allocatable :: index(:), pivots(:)
        real(real64), allocatable :: lu(:,:)
        type(csr_matrix) :: matrix
        integer :: width
        logical :: banded, ready = .false.
    contains
        procedure :: prepare
        procedure :: solve
    end type

    interface
        subroutine dgbtrf(m,n,kl,ku,ab,ldab,ipiv,info)
            import real64
            integer, intent(in) :: m,n,kl,ku,ldab
            real(real64), intent(inout) :: ab(ldab,*)
            integer, intent(out) :: ipiv(*),info
        end subroutine
        subroutine dgbtrs(trans,n,kl,ku,nrhs,ab,ldab,ipiv,b,ldb,info)
            import real64
            character, intent(in) :: trans
            integer, intent(in) :: n,kl,ku,nrhs,ldab,ipiv(*),ldb
            real(real64), intent(in) :: ab(ldab,*)
            real(real64), intent(inout) :: b(ldb,*)
            integer, intent(out) :: info
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine configure_sparse_bdf(model, dae, solver)
        !! Configure both halves together so the pattern and ordering agree.
        class(element_set), intent(in) :: model
            !! Same model to pass as args throughout integration.
        type(sparse_linkage_dae), intent(out) :: dae
            !! GGL supplies the augmented sparse mass, including spatial M(q).
        class(bdf), intent(inout) :: solver
            !! Other settings, including tolerances, are preserved.
        class(sparse_linear_solver), allocatable :: linear
        integer, allocatable :: endpoints(:,:), perm(:)
        logical, allocatable :: adjacent(:,:)
        integer :: n,m,stride,i,j,width

        select type (model)
        type is (planar_mechanism)
            call configure_planar_dae(model,dae%ggl_container)
            n = model%coordinate_count()
            m = model%constraint_count()
        type is (spatial_mechanism)
            call configure_spatial_dae(model,dae%ggl_container)
            n = model%coordinate_count()
            m = model%constraint_count()
        class default
            error stop "sparse BDF: unsupported mechanism"
        end select
        call model_graph(model,n,m,.true.,stride,endpoints,adjacent)
        call color_columns(dae,adjacent,endpoints,stride)
        allocate(perm(n+m))
        call order_system(adjacent,endpoints,stride,perm,width)
        allocate(graph_lu :: linear)
        select type (linear)
        type is (graph_lu)
            ! Interleave q/v and lambda/mu in the scalar saddle ordering.
            allocate(linear%index(2*(n+m)))
            do i = 1,n+m
                j = perm(i)
                if (j > n) j = j+n
                linear%index(j) = 2*i-1
                linear%index(j+merge(n,m,j<=n)) = 2*i
            end do
        end select
        call solver%set_custom_sparse_solver(linear)
    end subroutine

! ------------------------------------------------------------------------------
    subroutine color_columns(dae, adjacent, endpoints, stride)
        !! Each body depends on neighboring bodies and incident multipliers.
        !! Each constraint uses BOTH endpoints' qdot and acceleration, hence
        !! their complete dependencies (including loads on other mounts).
        type(sparse_linkage_dae), intent(inout) :: dae
        logical, intent(in) :: adjacent(:,:)
        integer, intent(in) :: endpoints(:,:), stride
        logical, allocatable :: support(:,:), used(:,:)
        integer, allocatable :: owner(:)
        integer :: nb,n,m,total,i,j,k,a,c,last

        nb = size(adjacent,1)
        n = nb*stride
        m = size(endpoints,2)
        total = 2*(n+m)
        allocate(support(nb+m,total),used(nb+m,total),source=.false.)
        allocate(owner(total),dae%color(total),dae%first(total+1))
        do j = 1,n
            a = (j-1)/stride+1
            owner(j) = a
            owner(n+j) = a
            support(:nb,j) = adjacent(:,a)
            support(a,j) = .true.
            support(:nb,n+j) = support(:nb,j)
        end do
        do i = 1,m
            owner(2*n+i) = nb+i
            owner(2*n+m+i) = nb+i
            do k = 1,2
                a = endpoints(k,i)
                if (a == 0) cycle
                support(a,2*n+i) = .true.
                support(a,2*n+m+i) = .true.
            end do
        end do
        do i = 1,m
            do k = 1,2
                a = endpoints(k,i)
                if (a /= 0) support(nb+i,:) = support(nb+i,:) .or. support(a,:)
            end do
        end do

        ! Columns with disjoint row blocks can share one perturbation.
        last = 0
        dae%first(1) = 1
        do j = 1,total
            do c = 1,last
                if (.not.any(used(:,c) .and. support(:,j))) exit
            end do
            last = max(last,c)
            used(:,c) = used(:,c) .or. support(:,j)
            dae%color(j) = c
            dae%first(j+1) = dae%first(j)+count(support(owner,j))
        end do
        allocate(dae%rows(dae%first(total+1)-1))
        do j = 1,total
            dae%rows(dae%first(j):dae%first(j+1)-1) = &
                pack([(i,i=1,total)],support(owner,j))
        end do
    end subroutine

! ------------------------------------------------------------------------------
    logical function has_pattern(this) result(rst)
        class(sparse_linkage_dae), intent(in) :: this
        rst = allocated(this%color)
    end function

! ------------------------------------------------------------------------------
    subroutine differentiate(this,x,y,jac,args,err)
        !! Differentiate the entire stabilized RHS, not just physical loads.
        class(sparse_linkage_dae), intent(inout) :: this
        real(real64), intent(in) :: x,y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        type(ode_callback_error), intent(out), optional :: err
        type(ode_callback_error) :: status
        real(real64) :: delta(size(y)), plus(size(y)), minus(size(y))
        real(real64), allocatable :: values(:)
        integer, allocatable :: rows(:),cols(:)
        integer :: n,c,j,k,i,nz

        n = size(y)
        if (.not.this%has_sparse_jacobian()) then
            if (.not.present(err)) error stop "sparse BDF: no pattern"
            err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR)
            return
        end if
        if (n /= size(this%color)) then
            if (.not.present(err)) error stop "sparse BDF: wrong state size"
            err = ode_callback_error(DIFFEQ_ARRAY_SIZE_ERROR)
            return
        end if
        allocate(rows(size(this%rows)),cols(size(this%rows)), &
            values(size(this%rows)))
        nz = 0
        do c = 1,maxval(this%color)
            delta = 0.0d0
            where (this%color == c) delta = epsilon(1.0d0)**(1.0d0/3) * &
                max(1.0d0,abs(y))
            call this%compute_rhs(x,y+delta,plus,err=status,args=args)
            if (status%error_flag /= 0) exit
            call this%compute_rhs(x,y-delta,minus,err=status,args=args)
            if (status%error_flag /= 0) exit
            do j = 1,n
                if (this%color(j) /= c) cycle
                do k = this%first(j),this%first(j+1)-1
                    i = this%rows(k)
                    if (plus(i) == minus(i)) cycle
                    nz = nz+1
                    rows(nz) = i
                    cols(nz) = j
                    values(nz) = (plus(i)-minus(i))/(2*delta(j))
                end do
            end do
        end do
        if (present(err)) err = status
        if (status%error_flag /= 0) then
            if (.not.present(err)) error stop "sparse BDF: RHS failure"
            return
        end if
        jac = create_csr_matrix(n,n,rows(:nz),cols(:nz),values(:nz))
    end subroutine

! ------------------------------------------------------------------------------
    subroutine prepare(this,a,allow_reuse,status,reused)
        !! Refactor each new c*M-J. Reuse factors only for subsequent solves
        !! of that same matrix, even when stale reuse would be permitted.
        class(graph_lu), intent(inout) :: this
        type(csr_matrix), intent(in) :: a
        logical, intent(in) :: allow_reuse
        integer, intent(out) :: status
        logical, intent(out) :: reused
        integer :: i,j,k,n,w,ld,r,info

        reused = .false.
        this%ready = .false.
        status = DIFFEQ_SPARSE_FAILURE
        n = size(this%index)
        if (size(a,1) /= n .or. size(a,2) /= n) return
        if (.not.all(ieee_is_finite(a%values))) return
        w = 0
        do i = 1,n
            do k = a%row_indices(i),a%row_indices(i+1)-1
                j = a%column_indices(k)
                w = max(w,abs(this%index(i)-this%index(j)))
            end do
        end do
        this%width = w
        this%banded = 3*w+1 < n
        ld = merge(3*w+1,n,this%banded)
        if (allocated(this%lu)) then
            if (size(this%lu,1) /= ld) deallocate(this%lu)
        end if
        if (.not.allocated(this%lu)) allocate(this%lu(ld,n))
        if (.not.allocated(this%pivots)) allocate(this%pivots(n))
        this%lu = 0.0d0
        do i = 1,n
            do k = a%row_indices(i),a%row_indices(i+1)-1
                j = this%index(a%column_indices(k))
                r = this%index(i)
                if (this%banded) r = 2*w+1+r-j
                this%lu(r,j) = this%lu(r,j)+a%values(k)
            end do
        end do
        if (this%banded) then
            call dgbtrf(n,n,w,w,this%lu,ld,this%pivots,info)
        else
            call dgetrf(n,n,this%lu,n,this%pivots,info)
        end if
        if (info < 0) return
        status = DIFFEQ_SPARSE_NONCONVERGENCE
        if (info /= 0) return
        this%matrix = a
        this%ready = .true.
        status = DIFFEQ_SPARSE_SUCCESS
    end subroutine

! ------------------------------------------------------------------------------
    subroutine solve(this,b,x,rtol,status)
        !! Test the true residual in DIFFEQ's original state ordering.
        class(graph_lu), intent(inout) :: this
        real(real64), intent(in) :: b(:),rtol
        real(real64), intent(out) :: x(:)
        integer, intent(out) :: status
        real(real64) :: rhs(size(b),1), residual(size(b))
        integer :: n,w,info

        status = DIFFEQ_SPARSE_FAILURE
        n = size(b)
        if (.not.this%ready .or. n /= size(this%index) .or. size(x) /= n) return
        if (.not.all(ieee_is_finite(b)) .or. .not.ieee_is_finite(rtol)) return
        if (rtol <= 0.0d0 .or. rtol >= 1.0d0) return
        rhs(this%index,1) = b
        w = this%width
        if (this%banded) then
            call dgbtrs('N',n,w,w,1,this%lu,3*w+1,this%pivots,rhs,n,info)
        else
            call dgetrs('N',n,1,this%lu,n,this%pivots,rhs,n,info)
        end if
        if (info /= 0) return
        x = rhs(this%index,1)
        status = DIFFEQ_SPARSE_NONCONVERGENCE
        if (.not.all(ieee_is_finite(x))) return
        residual = b-matmul(this%matrix,x)
        if (norm2(residual) <= rtol*norm2(b)) status = DIFFEQ_SPARSE_SUCCESS
    end subroutine
end module
