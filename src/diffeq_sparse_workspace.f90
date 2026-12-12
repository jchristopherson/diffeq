module diffeq_sparse_workspace
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg, only : csr_matrix, msr_matrix, size, lu_factor, pgmres_solve
    use linalg_errors, only : LA_NO_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_MATRIX_FORMAT_ERROR, LA_MATRIX_NOT_SQUARE_ERROR, &
        LA_MATRIX_DIMENSION_ERROR, LA_NOT_INITIALIZED_ERROR, LA_SINGULAR_MATRIX_ERROR
    implicit none
    private
    public :: sparse_solver_workspace

    type :: sparse_solver_workspace
        private
        type(msr_matrix) :: ilu
        integer, allocatable :: ju(:)
    contains
        procedure :: factor => sparse_factor
        procedure :: solve => sparse_solve
    end type

contains
subroutine sparse_factor(this, a, flag)
    class(sparse_solver_workspace), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    integer, intent(out) :: flag
    integer :: n, ierr, stored

    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.allocated(a%row_indices) .or. .not.allocated(a%column_indices) .or. &
        .not.allocated(a%values)) return
    n = size(a, 1)
    flag = LA_INVALID_INPUT_ERROR
    if (n < 1 .or. .not.all(ieee_is_finite(a%values))) return
    flag = LA_MATRIX_NOT_SQUARE_ERROR
    if (size(a, 2) /= n) return
    stored = size(a%values)
    flag = LA_MATRIX_FORMAT_ERROR
    if (size(a%column_indices) /= stored) return
    if (a%row_indices(1) /= 1 .or. a%row_indices(n+1) /= stored+1) return
    if (any(a%row_indices < 1) .or. any(a%row_indices > stored+1)) return
    if (any(a%row_indices(2:) < a%row_indices(:n))) return
    if (any(a%column_indices < 1) .or. any(a%column_indices > n)) return

    if (allocated(this%ju)) then
        if (size(this%ju) /= n) deallocate(this%ju)
    end if
    if (.not.allocated(this%ju)) allocate(this%ju(n))
    call lu_factor(a, this%ilu, this%ju, droptol=epsilon(1.0d0), flag=ierr)
    if (ierr /= LA_NO_ERROR) then
        flag = ierr
        return
    end if
    flag = LA_SINGULAR_MATRIX_ERROR
    if (.not.allocated(this%ilu%values)) return
    if (.not.all(ieee_is_finite(this%ilu%values))) return
    flag = LA_NO_ERROR
end subroutine

subroutine sparse_solve(this, a, b, x, flag)
    class(sparse_solver_workspace), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    real(real64), intent(in) :: b(:)
    real(real64), intent(out) :: x(:)
    integer, intent(out) :: flag
    integer :: n, ierr
    real(real64) :: tol
    real(real64), allocatable :: solution(:)

    n = size(b)
    flag = LA_INVALID_INPUT_ERROR
    if (size(x) /= n .or. .not.all(ieee_is_finite(b))) return
    x = 0.0d0
    flag = LA_NO_ERROR
    if (all(b == 0.0d0)) return
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.allocated(this%ju) .or. .not.allocated(this%ilu%values)) return
    flag = LA_MATRIX_DIMENSION_ERROR
    if (size(this%ju) /= n .or. this%ilu%m /= n .or. this%ilu%n /= n) return
    tol = sqrt(epsilon(1.0d0))
    call pgmres_solve(a, this%ilu, this%ju, b, solution, im=min(n,50), &
        tol=tol, maxits=200, iout=0, flag=ierr)
    flag = ierr
    if (allocated(solution)) x = solution
end subroutine
end module
