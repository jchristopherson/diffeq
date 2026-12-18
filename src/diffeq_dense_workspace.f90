! This file is part of diffeq.
!
! diffeq is free software: you can redistribute it and/or modify
! it under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! diffeq is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with diffeq. If not, see <https://www.gnu.org/licenses/>.

module diffeq_dense_workspace
    !! Reusable dense linear-system storage for the implicit integrators.
    !!
    !! A system is factored with pivoted LU unless QR is explicitly requested.
    !! LU is rejected if its reciprocal one-norm condition estimate is no
    !! larger than machine epsilon. Each LU solution is also checked against
    !! a true residual scaled by \(100\epsilon(\|A\|_\infty\|x\|_\infty+
    !! \|b\|_\infty)\). A rejected LU uses LAPACK DGELSY's
    !! rank-revealing complete orthogonal factorization and minimum-norm
    !! least-squares solution, with epsilon as the relative rank threshold.
    !! A full-rank QR path is factored once with DGEQP3 and reused by later
    !! solves of the same matrix; rank-deficient systems use DGELSY each time.
    !! Factors are discarded when a new matrix is set. A workspace must not
    !! be used concurrently by multiple solves.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use blas, only : dtrsv
    use lapack, only : dgetrf, dgetrs, dgelsy, dgeqp3, dormqr
    implicit none
    private
    public :: dense_solver_workspace

    interface
        subroutine dgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
            !! LAPACK condition estimator; the bundled lapack module does not expose it.
            import :: real64
            character, intent(in) :: norm
            integer, intent(in) :: n, lda
            real(real64), intent(in) :: a(lda,*), anorm
            real(real64), intent(out) :: rcond, work(*)
            integer, intent(out) :: iwork(*), info
        end subroutine
    end interface

    type :: dense_solver_workspace
        !! Scratch and factorizations for one square system at a time.
        !! Buffers are retained until the matrix dimension changes.
        private
        real(real64), allocatable :: matrix(:,:), factors(:,:), qr(:,:)
            !! Original matrix, LU factors, and disposable QR input.
        real(real64), allocatable :: rhs(:), work(:), condition_work(:)
            !! QR right-hand side, LAPACK work, and condition-estimation work.
        real(real64), allocatable :: residual(:), row_norms(:)
            !! Residual scratch and cached absolute row sums of the current matrix.
        real(real64), allocatable :: tau(:)
            !! Householder scalars of the retained QR factorization.
        integer, allocatable :: pivots(:), qr_pivots(:), condition_iwork(:)
            !! LU pivots, QR column pivots, and condition-estimation work.
        logical :: use_qr = .true.
            !! True if the current matrix requires the rank-revealing path.
        logical :: qr_factored = .false.
            !! True once the current matrix has been factored by DGEQP3.
        logical :: qr_full_rank = .false.
            !! True if the retained DGEQP3 factorization has full rank.
        logical :: ready = .false.
            !! True only after a successful factorization request.
    contains
        procedure :: factor => dense_factor
            !! Stores a new system and prepares LU where appropriate.
        procedure :: solve => dense_solve
            !! Solves a right-hand side using the currently stored system.
    end type

contains
! ------------------------------------------------------------------------------
subroutine dense_factor(this, matrix, info, qr_only)
    !! Stores a new square coefficient matrix and prepares it for solving.
    !! Previous factors are invalidated at the start of every call. Scratch
    !! buffers are allocated on the first call and reused while the dimension
    !! remains unchanged.
    !!
    !! By default, the routine computes a pivoted LU factorization and
    !! estimates its reciprocal one-norm condition number. Singular,
    !! non-finite, or numerically ill-conditioned LU factors select the
    !! rank-revealing QR path instead. Set `qr_only` to true to select that
    !! path without attempting LU.
    !!
    !! `info` is zero when the workspace is ready, including when QR is
    !! selected. Invalid matrix dimensions or non-finite entries return -1;
    !! otherwise, a nonzero LAPACK status is returned if factorization or
    !! condition estimation fails. Failure of the initial DGELSY workspace
    !! query is treated as an unrecoverable internal error and stops execution.
    class(dense_solver_workspace), intent(inout) :: this
        !! Workspace whose previous matrix and factors are invalidated.
    real(real64), intent(in) :: matrix(:,:)
        !! Nonempty, finite square coefficient matrix to store and prepare.
    integer, intent(out) :: info
        !! Zero on success, -1 for invalid input, or a nonzero LAPACK status.
    logical, intent(in), optional :: qr_only
        !! If true, always use the rank-revealing QR solve for this matrix.
    integer :: n, i, j, rank, lwork
    real(real64) :: anorm, rcond, query(1)

    ! A failed attempt must not leave the previous system available to solve.
    this%ready = .false.
    this%qr_factored = .false.
    n = size(matrix,1)
    info = -1
    if (n < 1 .or. size(matrix,2) /= n) return
    if (.not.all(ieee_is_finite(matrix))) return

    ! Keep allocated work arrays when possible; their sizes depend only on n.
    if (allocated(this%pivots)) then
        if (size(this%pivots) /= n) deallocate(this%matrix, this%factors, this%qr, &
            this%rhs, this%work, this%condition_work, this%tau, this%pivots, &
            this%qr_pivots, this%condition_iwork, this%residual, this%row_norms)
    end if

    if (.not.allocated(this%pivots)) then
        allocate(this%matrix(n,n), this%factors(n,n), this%qr(n,n), this%rhs(n), &
            this%tau(n), this%pivots(n), this%qr_pivots(n), this%condition_work(4*n), &
            this%condition_iwork(n), this%residual(n), this%row_norms(n))

        ! Query DGELSY once so subsequent solves need no workspace allocation.
        ! The work array also serves DGEQP3 and DORMQR, which need 3n+1 and n.
        this%qr = 0.0d0
        this%rhs = 0.0d0
        this%qr_pivots = 0
        call dgelsy(n, n, 1, this%qr, n, this%rhs, n, this%qr_pivots, &
            epsilon(1.0d0), rank, query, -1, info)
        if (info /= 0 .or. .not.ieee_is_finite(query(1))) error stop "DGELSY workspace query failed"
        lwork = max(3*n + 1, ceiling(query(1)))
        allocate(this%work(lwork))
    end if
    this%matrix = matrix
    this%use_qr = .false.
    if (present(qr_only)) this%use_qr = qr_only
    info = 0

    ! Skip LU and condition estimation when QR was explicitly requested.
    if (this%use_qr) then
        this%ready = .true.
        return
    end if
    this%factors = matrix
    call dgetrf(n, n, this%factors, n, this%pivots, info)
    if (info < 0) return
    if (info > 0) then
        this%use_qr = .true.
        info = 0
        this%ready = .true.
        return
    end if
    if (.not.all(ieee_is_finite(this%factors))) then
        this%use_qr = .true.
        this%ready = .true.
        return
    end if
    anorm = 0.0d0
    do j = 1, n
        anorm = max(anorm, sum(abs(matrix(:,j))))
    end do
    if (.not.ieee_is_finite(anorm)) then
        this%use_qr = .true.
        this%ready = .true.
        return
    end if
    call dgecon('1', n, this%factors, n, anorm, rcond, &
        this%condition_work, this%condition_iwork, info)
    if (info /= 0) return

    ! LU is accepted only when its estimated reciprocal condition exceeds eps.
    this%use_qr = .not.ieee_is_finite(rcond)
    if (ieee_is_finite(rcond)) this%use_qr = rcond <= epsilon(1.0d0)
    if (.not.this%use_qr) then
        this%row_norms = 0.0d0
        do j = 1, n
            do i = 1, n
                this%row_norms(i) = this%row_norms(i) + abs(this%matrix(i,j))
            end do
        end do
    end if
    this%ready = .true.
end subroutine

! ------------------------------------------------------------------------------
subroutine dense_solve(this, b, x, info)
    !! Solves the system most recently prepared by dense_factor without
    !! allocating per-call scratch.
    !!
    !! When LU is selected, the solution is checked against the original
    !! matrix. If it is non-finite or its infinity-norm residual exceeds
    !! `100*epsilon*scale`, where `scale` is the maximum row-wise value of
    !! `sum(abs(A(i,:)))*maxval(abs(x)) + maxval(abs(b))`, the solve retries
    !! with DGELSY. The QR path uses epsilon as its relative rank threshold
    !! and returns a minimum-norm least-squares solution. Once a solve uses
    !! this fallback, subsequent solves use QR until dense_factor is
    !! called again.
    !!
    !! `info` is zero on success, -1 when the workspace or right-hand side is
    !! invalid (including a non-finite right-hand side or result), or a
    !! nonzero LAPACK status when the underlying solve fails.
    class(dense_solver_workspace), intent(inout) :: this
        !! Workspace previously prepared by `factor`.
    real(real64), intent(in) :: b(:)
        !! Finite right-hand side with one entry per matrix row.
    real(real64), intent(out) :: x(:)
        !! Solution, with one entry per matrix column; valid only on success.
    integer, intent(out) :: info
        !! Zero on success, -1 for invalid input or non-finite output, or a
        !! nonzero LAPACK status.
    integer :: n, i, j, rank
    real(real64) :: error_norm, scale, xnorm, bnorm, row_error, row_scale
    logical :: fallback

    n = size(b)
    info = -1
    if (.not.this%ready) return
    if (.not.allocated(this%pivots)) return
    if (size(this%pivots) /= n .or. size(x) /= n .or. .not.all(ieee_is_finite(b))) return
    fallback = this%use_qr
    if (.not.fallback) then
        x = b
        call dgetrs('N', n, 1, this%factors, n, this%pivots, x, n, info)
        if (info /= 0) return
        fallback = .not.all(ieee_is_finite(x))
        if (.not.fallback) then
            ! Accumulate by column for contiguous access to the original matrix.
            this%residual = 0.0d0
            do j = 1, n
                do i = 1, n
                    this%residual(i) = this%residual(i) + this%matrix(i,j) * x(j)
                end do
            end do
            fallback = .not.all(ieee_is_finite(this%residual)) .or. &
                .not.all(ieee_is_finite(this%row_norms))
            error_norm = 0.0d0
            bnorm = maxval(abs(b))
            xnorm = maxval(abs(x))
            scale = bnorm
            if (.not.fallback) then
                do i = 1, n
                    row_error = abs(this%residual(i) - b(i))
                    row_scale = this%row_norms(i) * xnorm + bnorm
                    if (.not.ieee_is_finite(row_error) .or. .not.ieee_is_finite(row_scale)) then
                        fallback = .true.
                        exit
                    end if
                    error_norm = max(error_norm, row_error)
                    scale = max(scale, row_scale)
                end do
            end if
            if (.not.fallback) fallback = error_norm > 100.0d0 * epsilon(1.0d0) * scale
        end if
    end if

    if (fallback) then
        ! DGELSY may recover a stable least-squares solution when LU is poor.
        this%use_qr = .true.
        info = 0
        if (.not.this%qr_factored) call dense_qr_factor(this, info)
        if (info /= 0) return
        if (this%qr_full_rank) then
            call dense_qr_apply(this, b, x, info)
            if (info /= 0) return
        else
            this%qr = this%matrix
            this%rhs = b
            this%qr_pivots = 0
            call dgelsy(n, n, 1, this%qr, n, this%rhs, n, this%qr_pivots, &
                epsilon(1.0d0), rank, this%work, size(this%work), info)
            if (info /= 0) return
            x = this%rhs
        end if
        if (.not.all(ieee_is_finite(x))) info = -1
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine dense_qr_factor(this, info)
    !! Computes the column-pivoted QR factorization of the stored matrix and
    !! records whether it is full rank. The rank test declares a column
    !! deficient when |R(j,j)| <= epsilon*|R(1,1)|.
    class(dense_solver_workspace), intent(inout) :: this
        !! Workspace whose stored matrix is factored.
    integer, intent(out) :: info
        !! Zero on success, or the nonzero DGEQP3 status.
    integer :: n, j

    n = size(this%pivots)
    this%qr = this%matrix
    this%qr_pivots = 0
    call dgeqp3(n, n, this%qr, n, this%qr_pivots, this%tau, this%work, size(this%work), info)
    if (info /= 0) return
    this%qr_full_rank = .true.
    do j = 1, n
        if (abs(this%qr(j,j)) <= epsilon(1.0d0) * abs(this%qr(1,1))) then
            this%qr_full_rank = .false.
            exit
        end if
    end do
    this%qr_factored = .true.
end subroutine

! ------------------------------------------------------------------------------
subroutine dense_qr_apply(this, b, x, info)
    !! Solves with a retained full-rank DGEQP3 factorization: applies Q^T,
    !! back-substitutes with R, and undoes the column permutation.
    class(dense_solver_workspace), intent(inout) :: this
        !! Workspace holding a full-rank factorization from dense_qr_factor.
    real(real64), intent(in) :: b(:)
        !! Right-hand side.
    real(real64), intent(out) :: x(:)
        !! Solution of the stored system.
    integer, intent(out) :: info
        !! Zero on success, or a nonzero LAPACK status.
    integer :: n, j

    n = size(b)
    x = b
    call dormqr('L', 'T', n, 1, n, this%qr, n, this%tau, x, n, this%work, &
        size(this%work), info)
    if (info /= 0) return
    this%rhs = x
    call dtrsv('U', 'N', 'N', n, this%qr, n, this%rhs, 1)
    do j = 1, n
        x(this%qr_pivots(j)) = this%rhs(j)
    end do
end subroutine

! ------------------------------------------------------------------------------
end module
