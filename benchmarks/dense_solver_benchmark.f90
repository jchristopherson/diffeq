program dense_solver_benchmark
    use iso_fortran_env, only : int64, real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use diffeq, only : ode_integrator, ode_container, ode_results, adams, bdf, &
        runge_kutta_23, runge_kutta_45, runge_kutta_853, tsitouras_54, rosenbrock, &
        kennedy_carpenter_4, kennedy_carpenter_5, DIFFEQ_FULL_NEWTON_SOLVE, &
        DIFFEQ_MODIFIED_NEWTON_SOLVE, DIFFEQ_QUASI_NEWTON_SOLVE
    implicit none

    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: regular_times(5) = [0.0d0, 0.5d0, 1.0d0, 1.5d0, 2.0d0]
    real(real64), parameter :: transient_times(7) = [0.0d0, 0.005d0, 0.02d0, 0.5d0, 1.0d0, 1.5d0, 2.0d0]
    real(real64), parameter :: tolerance = 1.0d-7, error_limit = 1.0d-4
    integer :: n, repetitions, stat, i, j, run, output, max_reuse
    integer(int64) :: started, finished, clock_rate
    real(real64) :: seconds, max_error, error_time, output_error, jac_error, h, reuse_band, coupling_frequency
    real(real64), allocatable :: weights(:,:), amplitudes(:), rates(:), initial(:), solution(:,:), times(:)
    real(real64), allocatable :: jac(:,:), state(:), perturbed(:), f0(:), f1(:)
    character(len=80) :: solver_name, problem, arg
    logical :: numerical_jacobian
    class(ode_integrator), allocatable :: solver
    type(ode_container) :: model
    type(ode_results) :: results

    solver_name = "bdf-modified"
    problem = "stiff"
    n = 64
    repetitions = 5
    max_reuse = -1
    reuse_band = -1.0d0
    if (command_argument_count() > 6) &
        error stop "Usage: dense_solver_benchmark [solver [problem [states [repetitions [reuses [band]]]]]]"
    if (command_argument_count() >= 1) call get_command_argument(1, solver_name)
    if (command_argument_count() >= 2) call get_command_argument(2, problem)
    select case (trim(problem))
    case ("stiff", "nonstiff", "transient", "stiff-fd", "strong", "strong-fd", "linear", "linear-fd")
    case default
        error stop "Unknown problem; see the benchmark README"
    end select
    numerical_jacobian = trim(problem) == "stiff-fd" .or. trim(problem) == "strong-fd" .or. &
        trim(problem) == "linear-fd"
    coupling_frequency = 1.0d0
    if (trim(problem) == "strong" .or. trim(problem) == "strong-fd") coupling_frequency = 8.0d0
    if (trim(problem) == "transient") then
        times = transient_times
    else
        times = regular_times
    end if
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=stat) n
        if (stat /= 0) error stop "Invalid state count"
    end if
    if (n < 4 .or. n > 512) error stop "State count must be between 4 and 512"
    if (command_argument_count() >= 4) then
        call get_command_argument(4, arg)
        read(arg, *, iostat=stat) repetitions
        if (stat /= 0) error stop "Invalid repetition count"
    end if
    if (repetitions < 1) error stop "Repetition count must be positive"
    if (command_argument_count() >= 5) then
        if (trim(solver_name) /= "bdf-full" .and. trim(solver_name) /= "bdf-modified" .and. &
            trim(solver_name) /= "bdf-quasi") error stop "Reuse settings require a BDF solver"
        call get_command_argument(5, arg)
        read(arg, *, iostat=stat) max_reuse
        if (stat /= 0) error stop "Invalid reuse limit"
        if (max_reuse < 0) error stop "Reuse limit must be nonnegative"
    end if
    if (command_argument_count() >= 6) then
        call get_command_argument(6, arg)
        read(arg, *, iostat=stat) reuse_band
        if (stat /= 0) error stop "Invalid step-size band"
        if (.not.ieee_is_finite(reuse_band)) error stop "Step-size band must be finite"
        if (reuse_band < 0.0d0) error stop "Step-size band must be nonnegative"
    end if

    select case (trim(solver_name))
    case ("adams")
        allocate(adams :: solver)
    case ("bdf-full", "bdf-modified", "bdf-quasi")
        allocate(bdf :: solver)
        select type (solver)
        type is (bdf)
            select case (trim(solver_name))
            case ("bdf-full")
                call solver%set_linear_solver_scheme(DIFFEQ_FULL_NEWTON_SOLVE)
            case ("bdf-modified")
                call solver%set_linear_solver_scheme(DIFFEQ_MODIFIED_NEWTON_SOLVE)
            case ("bdf-quasi")
                call solver%set_linear_solver_scheme(DIFFEQ_QUASI_NEWTON_SOLVE)
            end select
            if (max_reuse >= 0) call solver%set_jacobian_max_reuse(max_reuse)
            if (reuse_band >= 0.0d0) call solver%set_jacobian_step_band(reuse_band)
            max_reuse = solver%get_jacobian_max_reuse()
            reuse_band = solver%get_jacobian_step_band()
        end select
    case ("rk23")
        allocate(runge_kutta_23 :: solver)
    case ("rk45")
        allocate(runge_kutta_45 :: solver)
    case ("rk853")
        allocate(runge_kutta_853 :: solver)
    case ("tsit54")
        allocate(tsitouras_54 :: solver)
    case ("rosenbrock")
        allocate(rosenbrock :: solver)
    case ("kc4", "kc4-midpoint")
        allocate(kennedy_carpenter_4 :: solver)
        select type (solver)
        type is (kennedy_carpenter_4)
            call solver%set_midpoint_dense_output(trim(solver_name) == "kc4-midpoint")
        end select
    case ("kc5", "kc5-midpoint")
        allocate(kennedy_carpenter_5 :: solver)
        select type (solver)
        type is (kennedy_carpenter_5)
            call solver%set_midpoint_dense_output(trim(solver_name) == "kc5-midpoint")
        end select
    case default
        error stop "Unknown solver; see the benchmark README"
    end select

    allocate(weights(n,n), amplitudes(n), rates(n), initial(n))
    allocate(jac(n,n), state(n), perturbed(n), f0(n), f1(n))
    do j = 1, n
        amplitudes(j) = 0.5d0 + 0.5d0*sin(pi*real(j,real64)/real(n+1,real64))
        if (trim(problem) /= "nonstiff") then
            rates(j) = 5.0d0 + 95.0d0*real(j-1,real64)/real(n-1,real64)
        else
            rates(j) = 0.5d0 + 3.5d0*real(j-1,real64)/real(n-1,real64)
        end if
        do i = 1, n
            weights(i,j) = 2.0d0*sin(real(i*j,real64)/real(n+1,real64))/real(n,real64)
        end do
    end do
    initial = target(0.0d0)
    model%fcn => coupled_rhs
    if (.not.numerical_jacobian) model%jacobian => coupled_jacobian
    call solver%set_absolute_tolerance(tolerance)
    call solver%set_relative_tolerance(tolerance)

    ! Check the analytical Jacobian away from the manufactured trajectory.
    state = amplitudes * 0.7d0
    call coupled_rhs(0.37d0, state, f0)
    call coupled_jacobian(0.37d0, state, jac)
    if (.not.all(ieee_is_finite(jac)) .or. .not.all(ieee_is_finite(f0))) &
        error stop "Non-finite Jacobian check"
    jac_error = 0.0d0
    h = 1.0d-6
    do j = 1, n
        perturbed = state
        perturbed(j) = perturbed(j) + h
        call coupled_rhs(0.37d0, perturbed, f1)
        if (.not.all(ieee_is_finite(f1))) error stop "Non-finite Jacobian check"
        jac_error = max(jac_error, maxval(abs((f1-f0)/h - jac(:,j))))
    end do
    if (.not.ieee_is_finite(jac_error) .or. jac_error > 1.0d-5) error stop "Jacobian check failed"

    call system_clock(count_rate=clock_rate)
    if (clock_rate <= 0) error stop "Wall clock is unavailable"
    seconds = 0.0d0
    max_error = 0.0d0
    error_time = 0.0d0
    ! The first solve warms up the runtime and solver workspaces; it is not timed.
    do run = 0, repetitions
        call solver%clear_buffer()
        if (run > 0) call system_clock(started)
        call solver%solve(model, times, initial)
        if (run > 0) then
            call system_clock(finished)
            seconds = seconds + real(finished-started,real64)/real(clock_rate,real64)
        end if
        if (.not.solver%get_integration_successful()) error stop "Integration failed"
        solution = solver%get_solution()
        results = solver%get_ode_results()
        if (size(solution,1) /= size(times) .or. size(solution,2) /= n+1) &
            error stop "Unexpected solution shape"
        if (.not.all(ieee_is_finite(solution))) error stop "Non-finite solution"
        do output = 1, size(times)
            if (abs(solution(output,1) - times(output)) > 1.0d-12) error stop "Unexpected output time"
            output_error = maxval(abs(solution(output,2:) - target(times(output))))
            if (output_error > max_error) then
                max_error = output_error
                error_time = times(output)
            end if
        end do
        if (max_error > error_limit) then
            print "(A,ES12.4,A,F0.5)", "Maximum solution error: ", max_error, " at t = ", error_time
            error stop "Integration accuracy check failed"
        end if
    end do

    print "(A,A,A,A)", "Solver: ", trim(solver_name), "; problem: ", trim(problem)
    print "(A,I0,A,I0)", "States: ", n, "; timed solves: ", repetitions
    print "(A,ES12.4)", "Absolute and relative tolerances: ", tolerance
    if (max_reuse >= 0) print "(A,I0,A,F0.3)", &
        "Maximum matrix reuses: ", max_reuse, "; step-size band: ", reuse_band
    print "(A,F0.6,A)", "Total solve wall time: ", seconds, " s"
    print "(A,F0.6,A)", "Mean solve wall time: ", seconds/real(repetitions,real64), " s"
    print "(A)", "Statistics for final solve:"
    print "(A,I0,A,I0)", "Successful steps: ", results%statistics%successful_steps, &
        "; failed steps: ", results%statistics%failed_steps
    print "(A,I0,A,I0)", "RHS evaluations: ", results%statistics%function_evaluations, &
        "; Jacobian evaluations: ", results%statistics%jacobian_evaluations
    print "(A,I0)", "Matrix factorizations: ", results%statistics%matrix_factorizations
    print "(A,ES12.4)", "Maximum Jacobian check error: ", jac_error
    print "(A,ES12.4)", "Maximum solution error: ", max_error

contains
    function target(t) result(y)
        real(real64), intent(in) :: t
        real(real64) :: y(n)
        y = amplitudes * (cos(2.0d0*t) + 0.25d0*sin(3.0d0*t))
        if (trim(problem) == "transient") y = y + 0.25d0*amplitudes*exp(-rates*t)
    end function

    subroutine coupled_rhs(t, y, dydt, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args
        real(real64) :: exact(n), exact_derivative(n)
        exact = target(t)
        exact_derivative = amplitudes*(-2.0d0*sin(2.0d0*t) + 0.75d0*cos(3.0d0*t))
        if (trim(problem) == "transient") &
            exact_derivative = exact_derivative - 0.25d0*amplitudes*rates*exp(-rates*t)
        if (trim(problem) == "linear" .or. trim(problem) == "linear-fd") then
            dydt = exact_derivative - rates*(y-exact) + matmul(weights, y-exact)
        else
            dydt = exact_derivative - rates*(y-exact) + &
                matmul(weights, sin(coupling_frequency*y)-sin(coupling_frequency*exact))
        end if
    end subroutine

    subroutine coupled_jacobian(t, y, matrix, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: matrix(:,:)
        class(*), intent(in), optional :: args
        integer :: column
        do column = 1, n
            if (trim(problem) == "linear" .or. trim(problem) == "linear-fd") then
                matrix(:,column) = weights(:,column)
            else
                matrix(:,column) = coupling_frequency*weights(:,column)*cos(coupling_frequency*y(column))
            end if
            matrix(column,column) = matrix(column,column) - rates(column)
        end do
    end subroutine
end program dense_solver_benchmark
