module rosenbrock_sparse_test_support
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use diffeq
    use diffeq_sparse_workspace, only : sparse_solver_workspace
    use linalg, only : csr_matrix, create_csr_matrix, diag_to_csr, size
    use linalg_errors, only : LA_NO_ERROR, LA_INVALID_OPERATION_ERROR, LA_MATRIX_DIMENSION_ERROR
    implicit none

    integer :: mass_calls = 0, apply_calls = 0
    integer :: custom_prepares = 0, custom_solves = 0, custom_reuses = 0, custom_retries = 0, custom_finalizations = 0
    integer :: custom_prepare_status = DIFFEQ_SPARSE_SUCCESS, custom_solve_status = DIFFEQ_SPARSE_SUCCESS
    logical :: custom_fail_stale = .false., custom_first_allow = .false., custom_invalid_reuse = .false.
    logical :: custom_nonfinite = .false.
    real(real64) :: custom_max_tolerance = 0.0d0

    type, extends(sparse_linear_solver) :: diagonal_linear_solver
        real(real64), allocatable :: diagonal(:)
        logical :: stale = .false.
    contains
        procedure :: prepare => linear_prepare
        procedure :: solve => linear_solve
        final :: linear_finalize
    end type

    type, extends(sparse_preconditioner) :: diagonal_preconditioner
        real(real64), allocatable :: inverse(:)
        integer :: setups = 0
        logical :: fail = .false.
        logical :: fail_apply = .false.
    contains
        procedure :: setup => diagonal_setup
        procedure :: size => diagonal_size
        procedure :: apply => diagonal_apply
    end type

contains
    subroutine linear_prepare(this, a, allow_reuse, status, reused)
        class(diagonal_linear_solver), intent(inout) :: this
        type(csr_matrix), intent(in) :: a
        logical, intent(in) :: allow_reuse
        integer, intent(out) :: status
        logical, intent(out) :: reused
        integer :: i, j, n

        custom_prepares = custom_prepares + 1
        if (custom_prepares == 1) custom_first_allow = allow_reuse
        status = custom_prepare_status
        reused = .false.
        if (status /= DIFFEQ_SPARSE_SUCCESS) return
        reused = (allow_reuse .and. allocated(this%diagonal)) .or. custom_invalid_reuse
        if (reused) custom_reuses = custom_reuses + 1
        this%stale = reused
        n = size(a, 1)
        if (allocated(this%diagonal)) deallocate(this%diagonal)
        allocate(this%diagonal(n), source=0.0d0)
        do i = 1, n
            do j = a%row_indices(i), a%row_indices(i+1) - 1
                if (a%column_indices(j) == i) then
                    this%diagonal(i) = a%values(j)
                else if (a%values(j) /= 0.0d0) then
                    status = DIFFEQ_SPARSE_FAILURE
                    return
                end if
            end do
        end do
        if (any(this%diagonal == 0.0d0)) status = DIFFEQ_SPARSE_NONCONVERGENCE
    end subroutine

    subroutine linear_solve(this, b, x, rtol, status)
        class(diagonal_linear_solver), intent(inout) :: this
        real(real64), intent(in) :: b(:), rtol
        real(real64), intent(out) :: x(:)
        integer, intent(out) :: status
        custom_solves = custom_solves + 1
        custom_max_tolerance = max(custom_max_tolerance, rtol)
        status = custom_solve_status
        if (status /= DIFFEQ_SPARSE_SUCCESS) return
        if (this%stale .and. custom_fail_stale) then
            custom_fail_stale = .false.
            custom_retries = custom_retries + 1
            status = DIFFEQ_SPARSE_NONCONVERGENCE
            return
        end if
        if (custom_nonfinite) then
            x = ieee_value(0.0d0, ieee_quiet_nan)
        else
            x = b / this%diagonal
        end if
    end subroutine

    subroutine linear_finalize(this)
        type(diagonal_linear_solver), intent(inout) :: this
        custom_finalizations = custom_finalizations + 1
    end subroutine

    subroutine diagonal_setup(this, a, flag)
        class(diagonal_preconditioner), intent(inout) :: this
        type(csr_matrix), intent(in) :: a
        integer, intent(out) :: flag
        integer :: i, j, n

        this%setups = this%setups + 1
        flag = LA_INVALID_OPERATION_ERROR
        if (this%fail) return
        n = size(a, 1)
        if (allocated(this%inverse)) deallocate(this%inverse)
        allocate(this%inverse(n), source=0.0d0)
        do i = 1, n
            do j = a%row_indices(i), a%row_indices(i+1) - 1
                if (a%column_indices(j) == i) this%inverse(i) = a%values(j)
            end do
        end do
        if (any(this%inverse == 0.0d0)) return
        this%inverse = 1.0d0 / this%inverse
        flag = LA_NO_ERROR
    end subroutine

    pure function diagonal_size(this, dim) result(n)
        class(diagonal_preconditioner), intent(in) :: this
        integer, intent(in) :: dim
        integer :: n
        n = 0
        if ((dim == 1 .or. dim == 2) .and. allocated(this%inverse)) n = size(this%inverse)
    end function

    subroutine diagonal_apply(this, x, y)
        class(diagonal_preconditioner), intent(in) :: this
        real(real64), intent(in) :: x(:)
        real(real64), intent(out) :: y(:)
        apply_calls = apply_calls + 1
        if (this%fail_apply) then
            y = ieee_value(0.0d0, ieee_quiet_nan)
        else
            y = this%inverse * x
        end if
    end subroutine

    subroutine decay_rhs(x, y, f, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = [-y(1), -2.0d0 * y(2)]
    end subroutine

    subroutine decay_dense_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: jac(:,:)
        class(*), intent(in), optional :: args
        jac = 0.0d0
        jac(1,1) = -1.0d0
        jac(2,2) = -2.0d0
    end subroutine

    subroutine decay_sparse_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = diag_to_csr([-1.0d0, -2.0d0])
    end subroutine

    subroutine mass_rhs(x, y, f, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = [-2.0d0 * y(1), -6.0d0 * y(2)]
    end subroutine

    subroutine mass_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = diag_to_csr([-2.0d0, -6.0d0])
    end subroutine

    subroutine nonsingular_mass(x, y, mass, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: mass
        class(*), intent(in), optional :: args
        mass_calls = mass_calls + 1
        mass = diag_to_csr([2.0d0, 3.0d0])
    end subroutine

    subroutine dae_rhs(x, y, f, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = [-y(1), y(2) - y(1)**2]
    end subroutine

    subroutine dae_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = create_csr_matrix(2, 2, [1, 2, 2], [1, 1, 2], [-1.0d0, -2.0d0*y(1), 1.0d0])
    end subroutine

    subroutine dae_mass(x, y, mass, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: mass
        class(*), intent(in), optional :: args
        mass_calls = mass_calls + 1
        mass = diag_to_csr([1.0d0, 0.0d0])
    end subroutine

    subroutine failing_jac(x, y, jac, err, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        err = ode_callback_error(105)
    end subroutine

    subroutine failing_mass(x, y, mass, err, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: mass
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        err = ode_callback_error(106)
    end subroutine

    subroutine wrong_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = diag_to_csr([-1.0d0])
    end subroutine

    subroutine malformed_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = diag_to_csr([-1.0d0, -2.0d0])
        jac%row_indices(2) = 0
    end subroutine

    subroutine quadratic_rhs(x, y, f, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = y**2
    end subroutine

    subroutine quadratic_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = diag_to_csr(2.0d0 * y)
    end subroutine

    subroutine nonautonomous_rhs(x, y, f, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = -y + sin(x)
    end subroutine

    subroutine nonautonomous_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        jac = diag_to_csr([-1.0d0])
    end subroutine

    subroutine time_event(x, y, values, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: values(:)
        class(*), intent(in), optional :: args
        values = x - 0.4d0
    end subroutine

    subroutine heat_rhs(x, y, f, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        integer :: n
        n = size(y)
        f = -20001.0d0 * y
        f(2:n) = f(2:n) + 10000.0d0 * y(1:n-1)
        f(1:n-1) = f(1:n-1) + 10000.0d0 * y(2:n)
    end subroutine

    subroutine heat_jac(x, y, jac, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        integer :: n, i, k
        integer, allocatable :: rows(:), cols(:)
        real(real64), allocatable :: vals(:)
        n = size(y)
        allocate(rows(3*n-2), cols(3*n-2), vals(3*n-2))
        k = 0
        do i = 1, n
            if (i > 1) then
                k = k + 1
                rows(k) = i
                cols(k) = i - 1
                vals(k) = 10000.0d0
            end if
            k = k + 1
            rows(k) = i
            cols(k) = i
            vals(k) = -20001.0d0
            if (i < n) then
                k = k + 1
                rows(k) = i
                cols(k) = i + 1
                vals(k) = 10000.0d0
            end if
        end do
        jac = create_csr_matrix(n, n, rows, cols, vals)
    end subroutine
end module

program diffeq_rosenbrock_sparse_tests
    use rosenbrock_sparse_test_support
    use diffeq_errors, only : DIFFEQ_INVALID_OPERATION_ERROR, DIFFEQ_MATRIX_SIZE_ERROR, DIFFEQ_CONVERGENCE_ERROR
    implicit none
    type(rosenbrock) :: solver
    type(bdf) :: bdf_solver
    type(ode_container) :: model
    type(ode_callback_error) :: status
    type(ode_results) :: results
    type(diagonal_preconditioner), target :: preconditioner
    class(sparse_linear_solver), allocatable :: custom_solver
    type(sparse_solver_workspace) :: custom_workspace
    type(csr_matrix) :: custom_matrix
    real(real64), allocatable :: sol(:,:), initial(:)
    real(real64) :: errors(3), y(1), f(1), yn(1), fn(1), yerr(1), stages(1,6), h, t, pi, lambda
    real(real64) :: custom_x(2), short_x(1)
    integer :: i, j, n, setups, custom_flag, solves_before
    character(len=32) :: test_mode

    model%fcn => decay_rhs
    call get_command_argument(1, test_mode)
    if (trim(test_mode) == "custom_unallocated") then
        call solver%set_custom_sparse_solver(custom_solver)
        stop
    end if
    if (trim(test_mode) == "pardiso") then
        model%sparse_jacobian => decay_sparse_jac
        call solver%set_sparse_solver(DIFFEQ_SPARSE_PARDISO)
        call solver%set_absolute_tolerance(1.0d-9)
        call solver%set_relative_tolerance(1.0d-9)
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
        call require(status%error_flag == 0, "PARDISO Rosenbrock solve")
        sol = solver%get_solution()
        call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-0.1d0), exp(-0.2d0)])) < 1.0d-7, &
            "PARDISO Rosenbrock accuracy")
        call bdf_solver%set_sparse_solver(DIFFEQ_SPARSE_PARDISO)
        call bdf_solver%set_absolute_tolerance(1.0d-9)
        call bdf_solver%set_relative_tolerance(1.0d-9)
        call bdf_solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
        call require(status%error_flag == 0, "PARDISO BDF solve")
        sol = bdf_solver%get_solution()
        call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-0.1d0), exp(-0.2d0)])) < 1.0d-7, &
            "PARDISO BDF accuracy")
        stop
    end if
    model%sparse_jacobian => decay_sparse_jac
    allocate(diagonal_linear_solver :: custom_solver)
    call solver%set_custom_sparse_solver(custom_solver)
    call require(.not.allocated(custom_solver) .and. solver%has_custom_sparse_solver(), "Rosenbrock solver ownership")
    nullify(model%sparse_jacobian)
    model%jacobian => decay_dense_jac
    custom_prepares = 0
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. custom_prepares == 0, "custom solver leaves dense path unchanged")
    call solver%clear_buffer()
    nullify(model%jacobian)
    model%sparse_jacobian => decay_sparse_jac
    call solver%set_sparse_preconditioner_reuse(.true.)
    call solver%set_sparse_linear_tolerance(1.0d-7)
    custom_prepares = 0
    custom_solves = 0
    custom_reuses = 0
    custom_retries = 0
    custom_max_tolerance = 0.0d0
    custom_fail_stale = .true.
    call solver%solve(model, [0.0d0, 0.2d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0, "custom Rosenbrock solve")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-0.2d0), exp(-0.4d0)])) < 1.0d-5, &
        "custom Rosenbrock accuracy")
    call require(custom_prepares > 1 .and. custom_solves > custom_prepares .and. custom_reuses > 0 .and. &
        custom_retries == 1 .and. .not.custom_first_allow, "Rosenbrock preparation and stale retry")
    call require(custom_max_tolerance == 1.0d-7, "Rosenbrock custom tolerance")
    custom_prepares = 0
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. .not.custom_first_allow, "new Rosenbrock solve starts fresh")
    model%fcn => mass_rhs
    model%sparse_jacobian => mass_jac
    model%sparse_mass_matrix => nonsingular_mass
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    sol = solver%get_solution()
    call require(status%error_flag == 0 .and. &
        maxval(abs(sol(size(sol,1),2:3) - [exp(-0.1d0), exp(-0.2d0)])) < 1.0d-5, &
        "custom Rosenbrock sparse mass matrix")
    model%fcn => nonautonomous_rhs
    model%sparse_jacobian => nonautonomous_jac
    nullify(model%sparse_mass_matrix)
    custom_prepares = 0
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status)
    sol = solver%get_solution()
    call require(status%error_flag == 0 .and. .not.custom_first_allow .and. &
        abs(sol(size(sol,1),2) - (sin(0.1d0) - cos(0.1d0)) / 2.0d0 - 1.5d0 * exp(-0.1d0)) < 1.0d-5, &
        "custom solver handles a new dimension")
    model%fcn => decay_rhs
    model%sparse_jacobian => decay_sparse_jac
    custom_prepare_status = DIFFEQ_SPARSE_FAILURE
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "Rosenbrock custom preparation failure")
    custom_prepare_status = DIFFEQ_SPARSE_SUCCESS
    custom_solve_status = DIFFEQ_SPARSE_FAILURE
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "Rosenbrock custom solve failure")
    custom_solve_status = DIFFEQ_SPARSE_NONCONVERGENCE
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_CONVERGENCE_ERROR, "Rosenbrock custom nonconvergence")
    custom_solve_status = DIFFEQ_SPARSE_SUCCESS
    custom_invalid_reuse = .true.
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "reject unpermitted custom reuse")
    custom_invalid_reuse = .false.
    custom_nonfinite = .true.
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_CONVERGENCE_ERROR, "reject nonfinite custom solution")
    custom_nonfinite = .false.
    call solver%clear_custom_sparse_solver()
    call require(.not.solver%has_custom_sparse_solver() .and. custom_finalizations == 1, &
        "clear and finalize Rosenbrock custom solver")
    call solver%set_sparse_linear_tolerance(1.0d-8)

    allocate(diagonal_linear_solver :: custom_solver)
    call bdf_solver%set_custom_sparse_solver(custom_solver)
    call require(.not.allocated(custom_solver) .and. bdf_solver%has_custom_sparse_solver(), "BDF solver ownership")
    call bdf_solver%set_sparse_preconditioner_reuse(.true.)
    call bdf_solver%set_sparse_adaptive_gmres(.true.)
    custom_prepares = 0
    custom_solves = 0
    custom_reuses = 0
    custom_retries = 0
    custom_max_tolerance = 0.0d0
    custom_fail_stale = .true.
    call bdf_solver%solve(model, [0.0d0, 0.2d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0, "custom BDF solve")
    sol = bdf_solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-0.2d0), exp(-0.4d0)])) < 1.0d-4, &
        "custom BDF accuracy")
    call require(custom_prepares > 1 .and. custom_reuses > 0 .and. custom_retries == 1 .and. &
        .not.custom_first_allow, "BDF preparation and stale retry")
    call require(custom_max_tolerance == 1.0d-2, "BDF adaptive custom tolerance")
    custom_prepares = 0
    call bdf_solver%clear_buffer()
    call bdf_solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. .not.custom_first_allow, "new BDF solve starts fresh")
    model%fcn => mass_rhs
    model%sparse_jacobian => mass_jac
    model%sparse_mass_matrix => nonsingular_mass
    call bdf_solver%clear_buffer()
    call bdf_solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    sol = bdf_solver%get_solution()
    call require(status%error_flag == 0 .and. &
        maxval(abs(sol(size(sol,1),2:3) - [exp(-0.1d0), exp(-0.2d0)])) < 1.0d-4, &
        "custom BDF sparse mass matrix")
    model%fcn => decay_rhs
    model%sparse_jacobian => decay_sparse_jac
    nullify(model%sparse_mass_matrix)
    custom_prepare_status = DIFFEQ_SPARSE_FAILURE
    call bdf_solver%clear_buffer()
    call bdf_solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "BDF custom preparation failure")
    custom_prepare_status = DIFFEQ_SPARSE_SUCCESS
    custom_solve_status = DIFFEQ_SPARSE_FAILURE
    call bdf_solver%clear_buffer()
    call bdf_solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "BDF custom solve failure")
    custom_solve_status = DIFFEQ_SPARSE_SUCCESS
    call bdf_solver%set_sparse_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    call require(.not.bdf_solver%has_custom_sparse_solver() .and. custom_finalizations == 2, &
        "built-in selection finalizes BDF custom solver")
    call bdf_solver%set_sparse_preconditioner_reuse(.false.)
    call bdf_solver%set_sparse_adaptive_gmres(.false.)
    call bdf_solver%clear_buffer()
    allocate(diagonal_linear_solver :: custom_solver)
    call custom_workspace%set_custom_solver(custom_solver)
    custom_matrix = diag_to_csr([2.0d0, 4.0d0])
    call custom_workspace%factor(custom_matrix, custom_flag)
    call require(custom_flag == LA_NO_ERROR, "custom workspace preparation")
    solves_before = custom_solves
    call custom_workspace%solve_prepared([1.0d0], short_x, custom_flag)
    call require(custom_flag == LA_MATRIX_DIMENSION_ERROR .and. custom_solves == solves_before, &
        "reject custom RHS of wrong dimension")
    custom_matrix = diag_to_csr([4.0d0, 8.0d0])
    call custom_workspace%solve(custom_matrix, [4.0d0, 8.0d0], custom_x, custom_flag)
    call require(custom_flag == LA_NO_ERROR .and. all(custom_x == 1.0d0), "custom matrix-taking solve uses new matrix")
    call custom_workspace%clear_custom_solver()
    call solver%clear_buffer()
    nullify(model%sparse_jacobian)
    model%jacobian => decay_dense_jac
    call solver%set_absolute_tolerance(1.0d-9)
    call solver%set_relative_tolerance(1.0d-9)
    call solver%solve(model, [0.0d0, 1.0d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0, "dense baseline")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-1.0d0), exp(-2.0d0)])) < 1.0d-7, "dense accuracy")

    nullify(model%jacobian)
    model%sparse_jacobian => decay_sparse_jac
    call require(solver%get_sparse_solver() == DIFFEQ_SPARSE_GMRES_ILUT, "default ILUT solver")
    call require(solver%get_sparse_ilu_drop_tolerance() == 0.01d0, "default ILUT drop tolerance")
    call require(solver%get_sparse_gmres_tolerance() == 1.0d-8, "default GMRES tolerance")
    call solver%set_sparse_preconditioner_reuse(.true.)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 1.0d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0, "sparse decay")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-1.0d0), exp(-2.0d0)])) < 1.0d-7, "sparse accuracy")
    call solver%clear_buffer()
    call solver%solve(model, [1.0d0, 0.0d0], [exp(-1.0d0), exp(-2.0d0)], err=status)
    call require(status%error_flag == 0, "reverse sparse solve")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - 1.0d0)) < 1.0d-7, "reverse accuracy")

    call solver%set_sparse_solver(DIFFEQ_SPARSE_DIRECT)
    call solver%set_sparse_preconditioner(preconditioner)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. preconditioner%setups == 0, "custom setup does not select GMRES")
    call solver%clear_sparse_preconditioner()
    call solver%set_sparse_solver(DIFFEQ_SPARSE_GMRES_AMG)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0, "AMG sparse solve")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-0.1d0), exp(-0.2d0)])) < 1.0d-7, "AMG accuracy")
    call solver%set_sparse_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    call solver%set_sparse_preconditioner(preconditioner)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 1.0d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. preconditioner%setups > 0 .and. apply_calls > 0, "custom preconditioner")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-1.0d0), exp(-2.0d0)])) < 1.0d-7, "custom accuracy")
    results = solver%get_ode_results()
    call require(preconditioner%setups < results%statistics%jacobian_evaluations, "preconditioner reuse")
    call require(results%statistics%matrix_factorizations == 0, "custom setup statistics")
    setups = preconditioner%setups
    call solver%set_sparse_preconditioner_reuse(.false.)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    results = solver%get_ode_results()
    call require(status%error_flag == 0 .and. &
        preconditioner%setups - setups >= results%statistics%jacobian_evaluations, "preconditioner refresh")
    call solver%set_sparse_preconditioner_reuse(.true.)
    setups = preconditioner%setups
    call solver%clear_sparse_preconditioner()
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. preconditioner%setups == setups, "restore ILUT")
    preconditioner%fail = .true.
    call solver%set_sparse_preconditioner(preconditioner)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "custom setup failure")
    preconditioner%fail = .false.
    preconditioner%fail_apply = .true.
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_CONVERGENCE_ERROR .and. &
        .not.solver%get_integration_successful(), "custom application failure")
    call solver%clear_sparse_preconditioner()

    model%fcn => mass_rhs
    model%sparse_jacobian => mass_jac
    model%sparse_mass_matrix => nonsingular_mass
    mass_calls = 0
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 1.0d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. mass_calls == 1, "constant nonsingular mass")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-1.0d0), exp(-2.0d0)])) < 1.0d-7, "mass accuracy")

    model%fcn => dae_rhs
    model%sparse_jacobian => dae_jac
    model%sparse_mass_matrix => dae_mass
    mass_calls = 0
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.5d0, 1.0d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0 .and. mass_calls == 1, "constant singular mass")
    sol = solver%get_solution()
    call require(maxval(abs(sol(:,3) - sol(:,2)**2)) < 1.0d-6, "DAE constraints")
    call require(maxval(abs(sol(3,2:3) - [exp(-1.0d0), exp(-2.0d0)])) < 1.0d-6, "DAE accuracy")
    call model%set_is_mass_matrix_dependent(.true.)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "reject dependent sparse mass")
    call model%set_is_mass_matrix_dependent(.false.)
    nullify(model%sparse_jacobian)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "reject sparse mass without sparse Jacobian")
    model%sparse_jacobian => wrong_jac
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_MATRIX_SIZE_ERROR, "reject wrong Jacobian size")
    model%sparse_jacobian => malformed_jac
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "reject malformed CSR")
    nullify(model%sparse_jacobian, model%sparse_mass_matrix)
    model%sparse_jacobian_aware => failing_jac
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 105 .and. .not.solver%get_integration_successful(), "Jacobian status")
    nullify(model%sparse_jacobian_aware)
    model%sparse_jacobian => dae_jac
    model%sparse_mass_matrix_aware => failing_mass
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 106 .and. .not.solver%get_integration_successful(), "mass status")
    nullify(model%sparse_mass_matrix_aware)

    model%fcn => decay_rhs
    model%jacobian => decay_dense_jac
    nullify(model%sparse_jacobian)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 1.0d0], [1.0d0, 1.0d0], err=status)
    call require(status%error_flag == 0, "return to dense")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:3) - [exp(-1.0d0), exp(-2.0d0)])) < 1.0d-7, "dense reuse accuracy")
    nullify(model%jacobian)

    model%fcn => quadratic_rhs
    model%sparse_jacobian => quadratic_jac
    do j = 1, 3
        n = 20 * 2**(j-1)
        h = 0.5d0 / n
        t = 0.0d0
        y = 1.0d0
        f = 1.0d0
        do i = 1, n
            call solver%pre_step_action(.true., model, h, t, y, f, err=status)
            call require(status%error_flag == 0, "order matrix")
            call solver%attempt_step(model, h, t, y, f, yn, fn, yerr, stages, err=status)
            call require(status%error_flag == 0, "order step")
            t = t + h
            y = yn
            f = fn
        end do
        errors(j) = abs(y(1) - 2.0d0)
    end do
    call require(all(errors > 0.0d0) .and. all(errors(1:2) / errors(2:3) > 2.0d0**3.3d0), "fourth order")

    model%fcn => nonautonomous_rhs
    model%sparse_jacobian => nonautonomous_jac
    model%event_function => time_event
    call model%set_event_equation_count(1)
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 1.0d0], [0.0d0], err=status)
    call require(status%error_flag == 0, "sparse event")
    sol = solver%get_solution()
    call require(abs(sol(size(sol,1),1) - 0.4d0) < 1.0d-9, "sparse event time")
    call require(abs(sol(size(sol,1),2) - &
        (sin(0.4d0) - cos(0.4d0) + exp(-0.4d0))/2.0d0) < 1.0d-7, "sparse event state")
    nullify(model%event_function)
    call model%set_event_equation_count(0)
    call solver%set_dense_output_enabled(.false.)

    model%fcn => heat_rhs
    model%sparse_jacobian => heat_jac
    n = 6400
    pi = acos(-1.0d0)
    allocate(initial(n))
    initial = [(sin(pi * i / (n+1)), i = 1, n)]
    lambda = -1.0d0 - 40000.0d0 * sin(pi / (2*(n+1)))**2
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], initial, err=status)
    call require(status%error_flag == 0, "large sparse solve")
    sol = solver%get_solution()
    call require(maxval(abs(sol(size(sol,1),2:) - exp(0.1d0*lambda)*initial)) < 1.0d-7, "large sparse accuracy")
    print *, "Sparse Rosenbrock tests passed"
contains
    subroutine require(condition, message)
        logical, intent(in) :: condition
        character(*), intent(in) :: message
        if (.not.condition) then
            print *, "FAILED: ", message
            error stop 1
        end if
    end subroutine
end program
