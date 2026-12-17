program sparse_bdf_benchmark
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use benchmark_clock, only : benchmark_time
    use diffeq, only : bdf, ode_container, ode_results, DIFFEQ_SPARSE_DIRECT, DIFFEQ_SPARSE_GMRES_ILUT, &
        DIFFEQ_SPARSE_GMRES_AMG, DIFFEQ_SPARSE_PARDISO
    use linalg, only : csr_matrix, create_csr_matrix
    implicit none

    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: times(3) = [0.0d0, 0.005d0, 0.02d0]
    real(real64), parameter :: tolerance = 1.0d-6, error_limit = 2.0d-4
    integer :: grid, n, max_reuse, parallel_work, reuse_ilu, adaptive, i, j, k, output, stat
    real(real64) :: start, finish
    real(real64) :: dx, rate, band, drop, linear_tol, x, y, lambda1, lambda2, expected, max_error
    real(real64), allocatable :: initial(:), solution(:,:)
    character(len=80) :: arg, method
    type(bdf) :: integrator
    type(ode_container) :: model
    type(ode_results) :: results

    grid = 80
    max_reuse = integrator%get_jacobian_max_reuse()
    band = integrator%get_jacobian_step_band()
    parallel_work = integrator%get_sparse_parallel_work()
    drop = integrator%get_sparse_ilu_drop_tolerance()
    linear_tol = integrator%get_sparse_gmres_tolerance()
    reuse_ilu = 0
    adaptive = 0
    method = "ilut"
    if (command_argument_count() > 9) error stop "Too many arguments"
    if (command_argument_count() >= 1) then
        call get_command_argument(1, arg)
        read(arg, *, iostat=stat) grid
        if (stat /= 0) error stop "Invalid grid size"
    end if
    if (grid < 4 .or. grid > 160) error stop "Grid size must be between 4 and 160"
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg)
        read(arg, *, iostat=stat) max_reuse
        if (stat /= 0) error stop "Invalid reuse limit"
    end if
    if (max_reuse < 0) error stop "Reuse limit must be nonnegative"
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=stat) band
        if (stat /= 0) error stop "Invalid step-size band"
    end if
    if (.not.ieee_is_finite(band)) error stop "Step-size band must be finite"
    if (band < 0.0d0) error stop "Step-size band must be nonnegative"
    if (command_argument_count() >= 4) then
        call get_command_argument(4, arg)
        read(arg, *, iostat=stat) parallel_work
        if (stat /= 0) error stop "Invalid parallel work threshold"
    end if
    if (parallel_work < 0) error stop "Parallel work threshold must be nonnegative"
    if (command_argument_count() >= 5) then
        call get_command_argument(5, arg)
        read(arg, *, iostat=stat) drop
        if (stat /= 0) error stop "Invalid ILUT drop tolerance"
    end if
    if (.not.ieee_is_finite(drop)) error stop "ILUT drop tolerance must be finite"
    if (drop < 0.0d0) error stop "ILUT drop tolerance must be nonnegative"
    if (command_argument_count() >= 6) then
        call get_command_argument(6, arg)
        read(arg, *, iostat=stat) linear_tol
        if (stat /= 0) error stop "Invalid GMRES tolerance"
    end if
    if (.not.ieee_is_finite(linear_tol)) error stop "GMRES tolerance must be finite"
    if (linear_tol < epsilon(1.0d0) .or. linear_tol >= 1.0d0) error stop "GMRES tolerance out of range"
    if (command_argument_count() >= 7) then
        call get_command_argument(7, arg)
        read(arg, *, iostat=stat) reuse_ilu
        if (stat /= 0) error stop "Invalid ILUT reuse flag"
    end if
    if (reuse_ilu /= 0 .and. reuse_ilu /= 1) error stop "ILUT reuse flag must be 0 or 1"
    if (command_argument_count() >= 8) then
        call get_command_argument(8, arg)
        read(arg, *, iostat=stat) adaptive
        if (stat /= 0) error stop "Invalid adaptive GMRES flag"
    end if
    if (adaptive /= 0 .and. adaptive /= 1) error stop "Adaptive GMRES flag must be 0 or 1"
    if (command_argument_count() >= 9) call get_command_argument(9, method)

    n = grid * grid
    dx = 1.0d0 / (grid + 1)
    rate = 1.0d0 / dx**2
    allocate(initial(n))
    do j = 1, grid
        y = j * dx
        do i = 1, grid
            x = i * dx
            k = i + (j-1)*grid
            initial(k) = sin(pi*x)*sin(pi*y) + 0.5d0*sin(5.0d0*pi*x)*sin(3.0d0*pi*y)
        end do
    end do
    model%fcn => heat_rhs
    model%sparse_jacobian => heat_jacobian
    call integrator%set_absolute_tolerance(tolerance)
    call integrator%set_relative_tolerance(tolerance)
    call integrator%set_jacobian_max_reuse(max_reuse)
    call integrator%set_jacobian_step_band(band)
    call integrator%set_sparse_parallel_work(parallel_work)
    call integrator%set_sparse_ilu_drop_tolerance(drop)
    call integrator%set_sparse_gmres_tolerance(linear_tol)
    call integrator%set_sparse_preconditioner_reuse(reuse_ilu == 1)
    call integrator%set_sparse_adaptive_gmres(adaptive == 1)
    select case (trim(method))
    case ("direct")
        call integrator%set_sparse_solver(DIFFEQ_SPARSE_DIRECT)
    case ("ilut")
        call integrator%set_sparse_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    case ("amg")
        call integrator%set_sparse_solver(DIFFEQ_SPARSE_GMRES_AMG)
    case ("pardiso")
        call integrator%set_sparse_solver(DIFFEQ_SPARSE_PARDISO)
    case default
        error stop "Unknown sparse solver"
    end select

    start = benchmark_time()
    call integrator%solve(model, times, initial)
    finish = benchmark_time()
    if (.not.ieee_is_finite(finish-start) .or. finish < start) error stop "Invalid wall clock"
    if (.not.integrator%get_integration_successful()) error stop "Integration failed"
    solution = integrator%get_solution()
    results = integrator%get_ode_results()
    if (size(solution, 1) /= size(times) .or. size(solution, 2) /= n+1) &
        error stop "Unexpected solution shape"
    if (.not.all(ieee_is_finite(solution))) error stop "Non-finite solution"

    lambda1 = -8.0d0 * rate * sin(pi / (2.0d0*(grid+1)))**2
    lambda2 = -4.0d0 * rate * (sin(5.0d0*pi / (2.0d0*(grid+1)))**2 + &
        sin(3.0d0*pi / (2.0d0*(grid+1)))**2)
    max_error = 0.0d0
    do output = 1, size(times)
        if (abs(solution(output,1) - times(output)) > 1.0d-12) error stop "Unexpected output time"
        do j = 1, grid
            y = j * dx
            do i = 1, grid
                x = i * dx
                k = i + (j-1)*grid
                expected = exp(lambda1*times(output))*sin(pi*x)*sin(pi*y) + &
                    0.5d0*exp(lambda2*times(output))*sin(5.0d0*pi*x)*sin(3.0d0*pi*y)
                max_error = max(max_error, abs(solution(output,k+1) - expected))
            end do
        end do
    end do
    print "(A,I0,A,I0)", "Grid: ", grid, " x ", grid
    print "(A,A)", "Sparse solver: ", trim(method)
    print "(A,I0,A,I0)", "Equations: ", n, "; Jacobian nonzeros: ", 5*n - 4*grid
    print "(A,ES12.4)", "Absolute and relative tolerances: ", tolerance
    print "(A,I0,A,F0.3)", "Maximum matrix reuses: ", max_reuse, "; step-size band: ", band
    print "(A,I0)", "ILUT parallel work threshold: ", parallel_work
    print "(A,ES12.4,A,ES12.4)", "ILUT drop tolerance: ", drop, "; GMRES tolerance: ", linear_tol
    print "(A,L1,A,L1)", "Reuse ILUT after matrix changes: ", reuse_ilu == 1, "; adaptive GMRES: ", adaptive == 1
    print "(A,F0.6,A)", "Solve wall time: ", finish-start, " s"
    print "(A,I0)", "Successful steps: ", results%statistics%successful_steps
    print "(A,I0)", "Failed steps: ", results%statistics%failed_steps
    print "(A,I0)", "RHS evaluations: ", results%statistics%function_evaluations
    print "(A,I0)", "Jacobian evaluations: ", results%statistics%jacobian_evaluations
    print "(A,I0)", "Matrix factorizations: ", results%statistics%matrix_factorizations
    print "(A,ES12.4)", "Maximum error against discrete exact solution: ", max_error
    if (max_error > error_limit) error stop "Accuracy check failed"

contains
    subroutine heat_rhs(t, state, derivative, args)
        real(real64), intent(in) :: t, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        integer :: row, col, p

        do row = 1, grid
            do col = 1, grid
                p = col + (row-1)*grid
                derivative(p) = -4.0d0 * state(p)
                if (col > 1) derivative(p) = derivative(p) + state(p-1)
                if (col < grid) derivative(p) = derivative(p) + state(p+1)
                if (row > 1) derivative(p) = derivative(p) + state(p-grid)
                if (row < grid) derivative(p) = derivative(p) + state(p+grid)
                derivative(p) = rate * derivative(p)
            end do
        end do
    end subroutine

    subroutine heat_jacobian(t, state, jac, args)
        real(real64), intent(in) :: t, state(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        integer :: row, col, p, count
        integer :: rows(5*n-4*grid), columns(5*n-4*grid)
        real(real64) :: values(5*n-4*grid)

        count = 0
        do row = 1, grid
            do col = 1, grid
                p = col + (row-1)*grid
                if (row > 1) call add_entry(rows, columns, values, count, p, p-grid, rate)
                if (col > 1) call add_entry(rows, columns, values, count, p, p-1, rate)
                call add_entry(rows, columns, values, count, p, p, -4.0d0*rate)
                if (col < grid) call add_entry(rows, columns, values, count, p, p+1, rate)
                if (row < grid) call add_entry(rows, columns, values, count, p, p+grid, rate)
            end do
        end do
        jac = create_csr_matrix(n, n, rows, columns, values)
    end subroutine

    subroutine add_entry(rows, columns, values, count, r, c, value)
        integer, intent(inout) :: rows(:), columns(:), count
        real(real64), intent(inout) :: values(:)
        integer, intent(in) :: r, c
        real(real64), intent(in) :: value
        count = count + 1
        rows(count) = r
        columns(count) = c
        values(count) = value
    end subroutine
end program
