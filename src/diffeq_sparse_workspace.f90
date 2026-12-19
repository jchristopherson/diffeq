module diffeq_sparse_workspace
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg, only : csr_matrix, msr_matrix, size, lu_factor, linear_operator, &
        csr_operator, ilu_preconditioner, gmres_solve, iterative_solver_info, &
        validate_csr_storage, validate_msr_lu, default_triangular_parallel_work, &
        sparse_direct_solver, amg_preconditioner, amg_setup
#ifdef DIFFEQ_HAVE_MKL_PARDISO
    use linalg_pardiso, only : pardiso_solver
#endif
    use diffeq_errors, only : DIFFEQ_INVALID_INPUT_ERROR
    use linalg_errors, only : LA_NO_ERROR, LA_INVALID_INPUT_ERROR, &
        LA_MATRIX_FORMAT_ERROR, LA_MATRIX_NOT_SQUARE_ERROR, &
        LA_MATRIX_DIMENSION_ERROR, LA_NOT_INITIALIZED_ERROR, &
        LA_INVALID_OPERATION_ERROR, LA_CONVERGENCE_ERROR
    implicit none
    private
    public :: sparse_solver_workspace, sparse_preconditioner, sparse_linear_solver
    public :: DIFFEQ_SPARSE_DIRECT, DIFFEQ_SPARSE_GMRES_ILUT, DIFFEQ_SPARSE_GMRES_AMG, DIFFEQ_SPARSE_PARDISO
    public :: DIFFEQ_SPARSE_SUCCESS, DIFFEQ_SPARSE_NONCONVERGENCE, DIFFEQ_SPARSE_FAILURE

    integer, parameter :: DIFFEQ_SPARSE_DIRECT = 1, DIFFEQ_SPARSE_GMRES_ILUT = 2, &
        DIFFEQ_SPARSE_GMRES_AMG = 3, DIFFEQ_SPARSE_PARDISO = 4
    integer, parameter :: DIFFEQ_SPARSE_SUCCESS = 0, DIFFEQ_SPARSE_NONCONVERGENCE = 1, DIFFEQ_SPARSE_FAILURE = 2

    type, abstract :: sparse_linear_solver
        !! User-defined solver for the assembled CSR iteration matrix.
        !! The integrator owns this object and may call solve repeatedly after
        !! preparing a matrix. A solver must not retain an alias to the matrix.
        !! See the sparse linear solver documentation for the full contract.
    contains
        procedure(prepare_custom_sparse_solver), deferred :: prepare
        procedure(solve_custom_sparse_system), deferred :: solve
    end type

    type, abstract, extends(linear_operator) :: sparse_preconditioner
        !! User-defined right preconditioner. `setup` receives the current CSR
        !! iteration matrix and must return zero on success. Its size bindings
        !! must report both dimensions, and `apply` must compute the approximate
        !! inverse times its input. The operator must remain fixed during GMRES.
    contains
        procedure(prepare_sparse_preconditioner), deferred :: setup
    end type

    abstract interface
        subroutine prepare_custom_sparse_solver(this, a, allow_reuse, status, reused)
            import :: sparse_linear_solver, csr_matrix
            class(sparse_linear_solver), intent(inout) :: this
            type(csr_matrix), intent(in) :: a
            logical, intent(in) :: allow_reuse
                !! Whether numerical setup from an earlier matrix may be reused.
            integer, intent(out) :: status
                !! DIFFEQ_SPARSE_SUCCESS, DIFFEQ_SPARSE_NONCONVERGENCE, or DIFFEQ_SPARSE_FAILURE.
            logical, intent(out) :: reused
                !! True only if potentially stale numerical setup was retained.
        end subroutine

        subroutine solve_custom_sparse_system(this, b, x, rtol, status)
            import :: sparse_linear_solver, real64
            class(sparse_linear_solver), intent(inout) :: this
            real(real64), intent(in) :: b(:), rtol
                !! RHS and requested relative true-residual tolerance.
            real(real64), intent(out) :: x(:)
                !! Solution; defined only on success.
            integer, intent(out) :: status
        end subroutine

        subroutine prepare_sparse_preconditioner(this, a, flag)
            import :: sparse_preconditioner, csr_matrix
            class(sparse_preconditioner), intent(inout) :: this
            type(csr_matrix), intent(in) :: a
            integer, intent(out) :: flag
        end subroutine
    end interface

    type :: sparse_solver_workspace
        private
        type(csr_operator), allocatable :: op
        type(ilu_preconditioner), allocatable :: preconditioner
        type(amg_preconditioner), allocatable :: amg
        type(sparse_direct_solver), allocatable :: direct
#ifdef DIFFEQ_HAVE_MKL_PARDISO
        type(pardiso_solver), allocatable :: pardiso
#endif
        class(sparse_preconditioner), pointer :: custom_preconditioner => null()
        class(sparse_linear_solver), allocatable :: custom_solver
        logical :: custom_ready = .false.
        integer :: custom_size = 0
        type(csr_matrix), allocatable :: checked_matrix
            ! Snapshot for detecting changes in the matrix-taking solve interface.
        integer :: min_parallel_work = default_triangular_parallel_work
        real(real64) :: drop_tolerance = 0.01d0
        real(real64) :: gmres_tolerance = 1.0d-8
        integer :: solver = DIFFEQ_SPARSE_GMRES_ILUT
    contains
        procedure :: factor => sparse_factor
        procedure :: solve => sparse_solve
        procedure :: solve_prepared => sparse_solve_prepared
            ! Uses the last successfully prepared matrix without comparing it.
        procedure :: prepare_matrix => sparse_prepare_matrix
            ! Replaces the operator while retaining the fixed preconditioner.
        procedure :: get_min_parallel_work => sparse_get_min_parallel_work
        procedure :: set_min_parallel_work => sparse_set_min_parallel_work
        procedure :: get_drop_tolerance => sparse_get_drop_tolerance
        procedure :: set_drop_tolerance => sparse_set_drop_tolerance
        procedure :: get_gmres_tolerance => sparse_get_gmres_tolerance
        procedure :: set_gmres_tolerance => sparse_set_gmres_tolerance
        procedure :: set_preconditioner => sparse_set_preconditioner
        procedure :: clear_preconditioner => sparse_clear_preconditioner
        procedure :: get_solver => sparse_get_solver
        procedure :: set_solver => sparse_set_solver
        procedure :: is_iterative => sparse_is_iterative
        procedure :: is_custom => sparse_is_custom
        procedure :: set_custom_solver => sparse_set_custom_solver
        procedure :: clear_custom_solver => sparse_clear_custom_solver
    end type

contains
pure function sparse_get_solver(this) result(value)
    class(sparse_solver_workspace), intent(in) :: this
    integer :: value
    value = this%solver
end function

pure logical function sparse_is_iterative(this) result(value)
    class(sparse_solver_workspace), intent(in) :: this
    value = this%solver == DIFFEQ_SPARSE_GMRES_ILUT .or. this%solver == DIFFEQ_SPARSE_GMRES_AMG
end function

pure logical function sparse_is_custom(this) result(value)
    class(sparse_solver_workspace), intent(in) :: this
    value = allocated(this%custom_solver)
end function

subroutine sparse_set_custom_solver(this, solver)
    class(sparse_solver_workspace), intent(inout) :: this
    class(sparse_linear_solver), allocatable, intent(inout) :: solver
    if (.not.allocated(solver)) error stop DIFFEQ_INVALID_INPUT_ERROR
    call sparse_invalidate(this)
    if (allocated(this%custom_solver)) deallocate(this%custom_solver)
    call move_alloc(solver, this%custom_solver)
end subroutine

subroutine sparse_clear_custom_solver(this)
    class(sparse_solver_workspace), intent(inout) :: this
    call sparse_invalidate(this)
    if (allocated(this%custom_solver)) deallocate(this%custom_solver)
end subroutine

subroutine sparse_set_solver(this, value)
    class(sparse_solver_workspace), intent(inout) :: this
    integer, intent(in) :: value
    select case (value)
    case (DIFFEQ_SPARSE_DIRECT, DIFFEQ_SPARSE_GMRES_ILUT, DIFFEQ_SPARSE_GMRES_AMG)
    case (DIFFEQ_SPARSE_PARDISO)
#ifndef DIFFEQ_HAVE_MKL_PARDISO
        error stop "PARDISO is not enabled in this DIFFEQ build"
#endif
    case default
        error stop DIFFEQ_INVALID_INPUT_ERROR
    end select
    if (value == this%solver .and. .not.allocated(this%custom_solver)) return
    call sparse_invalidate(this)
    if (allocated(this%custom_solver)) deallocate(this%custom_solver)
    this%solver = value
end subroutine

subroutine sparse_set_preconditioner(this, preconditioner)
    class(sparse_solver_workspace), intent(inout) :: this
    class(sparse_preconditioner), target, intent(inout) :: preconditioner
    call sparse_invalidate(this)
    this%custom_preconditioner => preconditioner
end subroutine

subroutine sparse_clear_preconditioner(this)
    class(sparse_solver_workspace), intent(inout) :: this
    call sparse_invalidate(this)
    nullify(this%custom_preconditioner)
end subroutine

pure function sparse_get_min_parallel_work(this) result(value)
    class(sparse_solver_workspace), intent(in) :: this
    integer :: value
    value = this%min_parallel_work
end function

subroutine sparse_set_min_parallel_work(this, value)
    class(sparse_solver_workspace), intent(inout) :: this
    integer, intent(in) :: value

    if (value < 0) error stop DIFFEQ_INVALID_INPUT_ERROR
    if (value == this%min_parallel_work) return
    this%min_parallel_work = value
    call sparse_invalidate(this)
end subroutine

pure function sparse_get_drop_tolerance(this) result(value)
    class(sparse_solver_workspace), intent(in) :: this
    real(real64) :: value
    value = this%drop_tolerance
end function

subroutine sparse_set_drop_tolerance(this, value)
    class(sparse_solver_workspace), intent(inout) :: this
    real(real64), intent(in) :: value
    if (.not.ieee_is_finite(value)) error stop DIFFEQ_INVALID_INPUT_ERROR
    if (value < 0.0d0) error stop DIFFEQ_INVALID_INPUT_ERROR
    if (value == this%drop_tolerance) return
    this%drop_tolerance = value
    call sparse_invalidate(this)
end subroutine

pure function sparse_get_gmres_tolerance(this) result(value)
    class(sparse_solver_workspace), intent(in) :: this
    real(real64) :: value
    value = this%gmres_tolerance
end function

subroutine sparse_set_gmres_tolerance(this, value)
    class(sparse_solver_workspace), intent(inout) :: this
    real(real64), intent(in) :: value
    if (.not.ieee_is_finite(value)) error stop DIFFEQ_INVALID_INPUT_ERROR
    if (value < epsilon(1.0d0) .or. value >= 1.0d0) error stop DIFFEQ_INVALID_INPUT_ERROR
    this%gmres_tolerance = value
end subroutine

subroutine sparse_invalidate(this)
    class(sparse_solver_workspace), intent(inout) :: this
    this%custom_ready = .false.
    this%custom_size = 0
    if (allocated(this%op)) deallocate(this%op)
    if (allocated(this%preconditioner)) deallocate(this%preconditioner)
    if (allocated(this%amg)) deallocate(this%amg)
    if (allocated(this%direct)) deallocate(this%direct)
#ifdef DIFFEQ_HAVE_MKL_PARDISO
    if (allocated(this%pardiso)) deallocate(this%pardiso)
#endif
    if (allocated(this%checked_matrix)) deallocate(this%checked_matrix)
end subroutine

subroutine sparse_factor(this, a, flag)
    class(sparse_solver_workspace), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    integer, intent(out) :: flag
    integer :: n, ierr, stored
    integer, allocatable :: ju(:)
    type(msr_matrix) :: ilu

    call sparse_invalidate(this)
    if (allocated(this%custom_solver)) then
        call sparse_prepare_custom(this, a, .false., flag)
        return
    end if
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
    if (size(a%row_indices) /= n+1) return
    if (size(a%column_indices) /= stored) return
    if (a%row_indices(1) /= 1 .or. a%row_indices(n+1) /= stored+1) return
    if (any(a%row_indices < 1) .or. any(a%row_indices > stored+1)) return
    if (any(a%row_indices(2:) < a%row_indices(:n))) return
    if (any(a%column_indices < 1) .or. any(a%column_indices > n)) return
    if (this%solver == DIFFEQ_SPARSE_DIRECT) then
        allocate(this%direct)
        call this%direct%analyze(a, flag)
        if (flag == LA_NO_ERROR) call this%direct%factor(a, flag)
        if (flag == LA_NO_ERROR) allocate(this%checked_matrix, source=a)
        return
    end if
#ifdef DIFFEQ_HAVE_MKL_PARDISO
    if (this%solver == DIFFEQ_SPARSE_PARDISO) then
        allocate(this%pardiso)
        call this%pardiso%analyze(a, flag)
        if (flag == LA_NO_ERROR) call this%pardiso%factor(a, flag)
        if (flag == LA_NO_ERROR) allocate(this%checked_matrix, source=a)
        return
    end if
#endif
    if (associated(this%custom_preconditioner)) then
        flag = validate_csr_storage(a)
        if (flag /= LA_NO_ERROR) return
        call this%custom_preconditioner%setup(a, flag)
        if (flag /= LA_NO_ERROR) return
        call this%prepare_matrix(a, flag)
        return
    end if
    if (this%solver == DIFFEQ_SPARSE_GMRES_AMG) then
        allocate(this%amg)
        call amg_setup(a, this%amg, flag)
        if (flag == LA_NO_ERROR) call this%prepare_matrix(a, flag)
        if (flag /= LA_NO_ERROR) deallocate(this%amg)
        return
    end if
    allocate(ju(n))
    call lu_factor(a, ilu, ju, droptol=this%drop_tolerance, flag=ierr)
    if (ierr /= LA_NO_ERROR) then
        flag = ierr
        return
    end if
    flag = validate_msr_lu(ilu, ju)
    if (flag /= LA_NO_ERROR) return
    allocate(this%preconditioner, source=ilu_preconditioner(ilu, ju, this%min_parallel_work))
    call this%prepare_matrix(a, flag)
    if (flag /= LA_NO_ERROR) deallocate(this%preconditioner)
end subroutine

subroutine sparse_prepare_matrix(this, a, flag, reused)
    class(sparse_solver_workspace), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    integer, intent(out) :: flag
    logical, intent(out), optional :: reused

    if (present(reused)) reused = .false.
    if (allocated(this%custom_solver)) then
        call sparse_prepare_custom(this, a, .true., flag, reused)
        return
    end if
    if (allocated(this%op)) deallocate(this%op)
    if (allocated(this%checked_matrix)) deallocate(this%checked_matrix)
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.allocated(this%preconditioner) .and. .not.allocated(this%amg) .and. &
        .not.associated(this%custom_preconditioner)) return
    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    flag = LA_MATRIX_NOT_SQUARE_ERROR
    if (size(a, 1) /= size(a, 2)) return
    flag = LA_MATRIX_DIMENSION_ERROR
    if (associated(this%custom_preconditioner)) then
        if (size(a, 1) /= this%custom_preconditioner%size(1) .or. &
            size(a, 2) /= this%custom_preconditioner%size(2)) return
    else if (allocated(this%amg)) then
        if (size(a, 1) /= this%amg%size(1)) return
    else
        if (size(a, 1) /= this%preconditioner%size(1)) return
    end if
    allocate(this%op, source=csr_operator(a))
    flag = LA_NO_ERROR
    if (present(reused)) reused = .true.
end subroutine

subroutine sparse_prepare_custom(this, a, allow_reuse, flag, reused)
    class(sparse_solver_workspace), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    logical, intent(in) :: allow_reuse
    integer, intent(out) :: flag
    logical, intent(out), optional :: reused
    logical :: retained
    integer :: status

    this%custom_ready = .false.
    this%custom_size = 0
    if (present(reused)) reused = .false.
    flag = validate_csr_storage(a)
    if (flag /= LA_NO_ERROR) return
    flag = LA_MATRIX_NOT_SQUARE_ERROR
    if (size(a, 1) /= size(a, 2)) return
    call this%custom_solver%prepare(a, allow_reuse, status, retained)
    flag = sparse_custom_status(status)
    if (flag /= LA_NO_ERROR) return
    if (retained .and. .not.allow_reuse) then
        flag = LA_INVALID_OPERATION_ERROR
        return
    end if
    this%custom_ready = .true.
    this%custom_size = size(a, 1)
    if (present(reused)) reused = retained
end subroutine

integer function sparse_custom_status(status) result(flag)
    integer, intent(in) :: status
    select case (status)
    case (DIFFEQ_SPARSE_SUCCESS)
        flag = LA_NO_ERROR
    case (DIFFEQ_SPARSE_NONCONVERGENCE)
        flag = LA_CONVERGENCE_ERROR
    case default
        flag = LA_INVALID_OPERATION_ERROR
    end select
end function

subroutine sparse_solve(this, a, b, x, flag)
    class(sparse_solver_workspace), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    real(real64), intent(in) :: b(:)
    real(real64), intent(out) :: x(:)
    integer, intent(out) :: flag
    logical :: matches

    flag = LA_INVALID_INPUT_ERROR
    if (size(x) /= size(b) .or. .not.all(ieee_is_finite(b))) return
    if (allocated(this%custom_solver)) then
        ! The matrix-taking API cannot assume that a matches the prepared matrix.
        call this%factor(a, flag)
        if (flag == LA_NO_ERROR) call this%solve_prepared(b, x, flag)
        return
    end if
    if (.not.this%is_iterative()) then
        if (.not.allocated(this%checked_matrix)) then
            flag = LA_NOT_INITIALIZED_ERROR
            return
        end if
        if (.not.sparse_same_matrix(this%checked_matrix, a)) then
            flag = LA_INVALID_OPERATION_ERROR
            return
        end if
        call this%solve_prepared(b, x, flag)
        return
    end if
    x = 0.0d0
    flag = LA_NO_ERROR
    if (all(b == 0.0d0)) return
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.allocated(this%preconditioner) .and. .not.allocated(this%amg) .and. &
        .not.associated(this%custom_preconditioner)) return
    flag = LA_MATRIX_DIMENSION_ERROR
    if (associated(this%custom_preconditioner)) then
        if (this%custom_preconditioner%size(1) /= size(b)) return
    else if (allocated(this%amg)) then
        if (this%amg%size(1) /= size(b)) return
    else
        if (this%preconditioner%size(1) /= size(b)) return
    end if

    matches = .false.
    if (allocated(this%checked_matrix) .and. allocated(this%op)) then
        matches = sparse_same_matrix(this%checked_matrix, a)
    end if
    if (.not.matches) then
        call this%prepare_matrix(a, flag)
        if (flag /= LA_NO_ERROR) return
        allocate(this%checked_matrix, source=a)
    end if
    call this%solve_prepared(b, x, flag)
end subroutine

logical function sparse_same_matrix(a, b) result(matches)
    type(csr_matrix), intent(in) :: a, b

    matches = .false.
    if (.not.allocated(b%row_indices) .or. .not.allocated(b%column_indices) .or. &
        .not.allocated(b%values)) return
    if (size(a, 1) /= size(b, 1) .or. size(a, 2) /= size(b, 2)) return
    if (size(a%row_indices) /= size(b%row_indices)) return
    if (size(a%column_indices) /= size(b%column_indices)) return
    if (size(a%values) /= size(b%values)) return
    matches = all(a%row_indices == b%row_indices) .and. &
        all(a%column_indices == b%column_indices) .and. all(a%values == b%values)
end function

subroutine sparse_solve_prepared(this, b, x, flag, applications, tolerance)
    class(sparse_solver_workspace), intent(inout) :: this
    real(real64), intent(in) :: b(:)
    real(real64), intent(out) :: x(:)
    integer, intent(out) :: flag
    integer, intent(out), optional :: applications
    real(real64), intent(in), optional :: tolerance
    integer :: n, ierr, scale_exponent
    real(real64) :: solve_tolerance, rhs_scale, safe_rhs_norm, max_scaled_value, rhs_multiplier
    real(real64), allocatable :: solution(:), rhs(:)
    type(iterative_solver_info) :: info

    n = size(b)
    if (present(applications)) applications = 0
    flag = LA_INVALID_INPUT_ERROR
    if (size(x) /= n .or. .not.all(ieee_is_finite(b))) return
    if (allocated(this%custom_solver)) then
        flag = LA_NOT_INITIALIZED_ERROR
        if (.not.this%custom_ready) return
        flag = LA_MATRIX_DIMENSION_ERROR
        if (n /= this%custom_size) return
        solve_tolerance = this%gmres_tolerance
        if (present(tolerance)) solve_tolerance = tolerance
        flag = LA_INVALID_INPUT_ERROR
        if (.not.ieee_is_finite(solve_tolerance)) return
        if (solve_tolerance < epsilon(1.0d0) .or. solve_tolerance >= 1.0d0) return
        call this%custom_solver%solve(b, x, solve_tolerance, ierr)
        flag = sparse_custom_status(ierr)
        if (flag == LA_NO_ERROR) then
            if (.not.all(ieee_is_finite(x))) flag = LA_CONVERGENCE_ERROR
        end if
        return
    end if
    if (.not.this%is_iterative()) then
        flag = LA_NOT_INITIALIZED_ERROR
        if (allocated(this%direct)) then
            call this%direct%solve(b, x, flag)
        end if
#ifdef DIFFEQ_HAVE_MKL_PARDISO
        if (allocated(this%pardiso)) then
            call this%pardiso%solve(b, x, flag)
        end if
#endif
        return
    end if
    solve_tolerance = this%gmres_tolerance
    if (present(tolerance)) then
        if (.not.ieee_is_finite(tolerance)) return
        if (tolerance < epsilon(1.0d0) .or. tolerance >= 1.0d0) return
        solve_tolerance = tolerance
    end if
    x = 0.0d0
    flag = LA_NO_ERROR
    if (all(b == 0.0d0)) return
    flag = LA_NOT_INITIALIZED_ERROR
    if (.not.allocated(this%op)) return
    if (.not.allocated(this%preconditioner) .and. .not.allocated(this%amg) .and. &
        .not.associated(this%custom_preconditioner)) return
    flag = LA_MATRIX_DIMENSION_ERROR
    if (this%op%size(1) /= n) return
    rhs = b
    rhs_scale = 1.0d0
    safe_rhs_norm = sqrt(huge(1.0d0) / real(n, real64))
    if (maxval(abs(rhs)) > safe_rhs_norm) then
        scale_exponent = min(exponent(maxval(abs(rhs))), maxexponent(1.0d0) - 2)
        rhs_scale = scale(1.0d0, scale_exponent)
        rhs_multiplier = scale(1.0d0, -scale_exponent)
        rhs = rhs * rhs_multiplier
    end if
    if (associated(this%custom_preconditioner)) then
        if (this%custom_preconditioner%size(1) /= n) return
        call gmres_solve(this%op, rhs, solution, preconditioner=this%custom_preconditioner, &
            im=min(n,50), tol=solve_tolerance, maxits=200, flag=ierr, info=info)
    else if (allocated(this%amg)) then
        if (this%amg%size(1) /= n) return
        call gmres_solve(this%op, rhs, solution, preconditioner=this%amg, &
            im=min(n,50), tol=solve_tolerance, maxits=200, flag=ierr, info=info)
    else
        if (this%preconditioner%size(1) /= n) return
        call gmres_solve(this%op, rhs, solution, preconditioner=this%preconditioner, &
            im=min(n,50), tol=solve_tolerance, maxits=200, flag=ierr, info=info)
    end if
    if (present(applications)) applications = info%preconditioner_applications
    if (ierr == LA_INVALID_OPERATION_ERROR .or. info%backend_status /= 0) ierr = LA_CONVERGENCE_ERROR
    flag = ierr
    if (allocated(solution)) then
        if (rhs_scale > 1.0d0) then
            max_scaled_value = huge(1.0d0) * rhs_multiplier
            if (any(abs(solution) - max_scaled_value > &
                16.0d0 * epsilon(1.0d0) * max_scaled_value)) then
                x = 0.0d0
                flag = LA_CONVERGENCE_ERROR
                return
            end if
            where (abs(solution) >= (1.0d0 - 16.0d0 * epsilon(1.0d0)) * max_scaled_value)
                x = sign(huge(1.0d0), solution)
            elsewhere
                x = solution * rhs_scale
            end where
        else
            x = solution
        end if
        if (.not.all(ieee_is_finite(x))) then
            x = 0.0d0
            flag = LA_CONVERGENCE_ERROR
        end if
    end if
end subroutine
end module
