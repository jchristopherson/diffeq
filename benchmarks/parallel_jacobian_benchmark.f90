program parallel_jacobian_benchmark
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_num_threads, omp_get_thread_num, omp_get_dynamic, omp_get_thread_limit
    use benchmark_clock, only : benchmark_time
    use diffeq, only : bdf, ode_container, ode_results
    use autodiff, only : dual, operator(+), operator(-), operator(*), sin, exp
    implicit none

    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: times(3) = [0.0d0, 0.05d0, 0.1d0]
    integer :: n, threads, repetitions, stat, i, j, run, active_threads, team_size, output, expected_calls
    real(real64) :: started, finished
    integer, allocatable :: calls_by_thread(:)
    real(real64) :: t, jac_error, solution_error, jac_seconds, solve_seconds
    real(real64), allocatable :: weights(:,:), amplitudes(:), rates(:), state(:), jac(:,:), solution(:,:)
    character(len=80) :: arg, mode
    logical :: observe
    type(ode_container) :: model
    type(bdf) :: integrator
    type(ode_results) :: results

    n = 256
    threads = 1
    repetitions = 10
    mode = "fd"
    if (command_argument_count() > 4) &
        error stop "Usage: parallel_jacobian_benchmark [states [threads [repetitions [fd|ad]]]]"
    if (command_argument_count() >= 1) then
        call get_command_argument(1, arg)
        read(arg, *, iostat=stat) n
        if (stat /= 0) error stop "Invalid state count"
    end if
    if (n < 4 .or. n > 1024) error stop "State count must be between 4 and 1024"
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg)
        read(arg, *, iostat=stat) threads
        if (stat /= 0) error stop "Invalid thread count"
    end if
    if (threads < 1 .or. threads > n) error stop "Thread count must be between 1 and the state count"
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg)
        read(arg, *, iostat=stat) repetitions
        if (stat /= 0) error stop "Invalid repetition count"
    end if
    if (repetitions < 1) error stop "Repetition count must be positive"
    if (command_argument_count() >= 4) call get_command_argument(4, mode)
    if (trim(mode) /= "fd" .and. trim(mode) /= "ad") error stop "Jacobian mode must be fd or ad"

    allocate(weights(n,n), amplitudes(n), rates(n), state(n), jac(n,n), calls_by_thread(threads))
    do j = 1, n
        amplitudes(j) = sin(pi * real(j,real64) / real(n+1,real64))
        rates(j) = 10.0d0 + 90.0d0 * real(j-1,real64) / real(n-1,real64)
        do i = 1, n
            weights(i,j) = 0.1d0 * sin(real(i*j,real64) / real(n+1,real64)) / real(n,real64)
        end do
    end do
    t = 0.37d0
    state = amplitudes * exp(-t) + 0.1d0 * amplitudes
    if (trim(mode) == "ad") then
        model%fcn_ad => coupled_ad_rhs
        expected_calls = n
    else
        model%fcn => coupled_rhs
        expected_calls = n+1
    end if
    call model%set_thread_count(threads)
    call model%set_finite_difference_step(1.0d-6)
    call integrator%set_absolute_tolerance(1.0d-7)
    call integrator%set_relative_tolerance(1.0d-7)

    calls_by_thread = 0
    team_size = 1
    observe = .true.
    call model%compute_jacobian(t, state, jac)
    observe = .false.
    active_threads = count(calls_by_thread > 0)
    if (model%get_jacobian_function_evaluations() /= expected_calls) error stop "Unexpected Jacobian callback count"
    if (.not.all(ieee_is_finite(jac))) error stop "Non-finite Jacobian"
    jac_error = 0.0d0
    do j = 1, n
        do i = 1, n
            if (i == j) then
                jac_error = max(jac_error, abs(jac(i,j) - &
                    (weights(i,j)*cos(state(j)-amplitudes(j)*exp(-t)) - rates(i))))
            else
                jac_error = max(jac_error, abs(jac(i,j) - &
                    weights(i,j)*cos(state(j)-amplitudes(j)*exp(-t))))
            end if
        end do
    end do
    if (jac_error > 1.0d-5) error stop "Jacobian accuracy check failed"

    started = benchmark_time()
    do run = 1, repetitions
        call model%compute_jacobian(t, state, jac)
    end do
    finished = benchmark_time()
    if (.not.ieee_is_finite(finished-started) .or. finished < started) error stop "Invalid wall clock"
    jac_seconds = (finished-started) / real(repetitions,real64)

    state = amplitudes
    started = benchmark_time()
    call integrator%solve(model, times, state)
    finished = benchmark_time()
    if (.not.ieee_is_finite(finished-started) .or. finished < started) error stop "Invalid wall clock"
    solve_seconds = finished-started
    if (.not.integrator%get_integration_successful()) error stop "Integration failed"
    solution = integrator%get_solution()
    results = integrator%get_ode_results()
    if (size(solution,1) /= size(times) .or. size(solution,2) /= n+1) error stop "Unexpected solution shape"
    if (.not.all(ieee_is_finite(solution))) error stop "Non-finite solution"
    if (results%statistics%jacobian_evaluations < 1) error stop "No numerical Jacobians evaluated"
    solution_error = 0.0d0
    do output = 1, size(times)
        if (abs(solution(output,1) - times(output)) > 1.0d-12) error stop "Unexpected output time"
        solution_error = max(solution_error, &
            maxval(abs(solution(output,2:n+1) - amplitudes*exp(-times(output)))))
    end do
    if (solution_error > 1.0d-4) error stop "Integration accuracy check failed"

    print "(A,I0,A,I0)", "States: ", n, "; Jacobian repetitions: ", repetitions
    print "(A,A)", "Jacobian mode: ", trim(mode)
    print "(A,I0,A,I0,A,I0)", "Requested threads: ", threads, "; observed team: ", team_size, &
        "; threads with RHS work: ", active_threads
    print "(A,L1,A,I0)", "OpenMP dynamic teams: ", omp_get_dynamic(), "; thread limit: ", omp_get_thread_limit()
    call print_environment("OMP_NUM_THREADS")
    call print_environment("OMP_DYNAMIC")
    call print_environment("OMP_THREAD_LIMIT")
    call print_environment("OMP_MAX_ACTIVE_LEVELS")
    call print_environment("OMP_WAIT_POLICY")
    call print_environment("MKL_NUM_THREADS")
    call print_environment("MKL_DYNAMIC")
    call print_environment("OPENBLAS_NUM_THREADS")
    print "(A,F0.6,A)", "Mean Jacobian wall time: ", jac_seconds, " s"
    print "(A,F0.6,A)", "BDF solve wall time: ", solve_seconds, " s"
    print "(A,I0,A,I0)", "Successful steps: ", results%statistics%successful_steps, &
        "; failed steps: ", results%statistics%failed_steps
    print "(A,I0,A,I0)", "Jacobian evaluations: ", results%statistics%jacobian_evaluations, &
        "; RHS evaluations: ", results%statistics%function_evaluations
    print "(A,ES12.4)", "Maximum Jacobian error: ", jac_error
    print "(A,ES12.4)", "Maximum solution error: ", solution_error

contains
    subroutine coupled_rhs(time, values, derivative, args)
        real(real64), intent(in) :: time, values(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        real(real64) :: target(size(values)), delta(size(values))
        if (observe) call observe_thread()
        target = amplitudes * exp(-time)
        delta = values - target
        derivative = -target - rates*delta + matmul(weights, sin(delta))
    end subroutine

    subroutine coupled_ad_rhs(time, values, derivative, args)
        type(dual), intent(in) :: time, values(:)
        type(dual), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        type(dual) :: target(size(values)), delta(size(values)), nonlinear(size(values))
        integer :: row, column

        if (observe) call observe_thread()
        target = amplitudes * exp(-time)
        delta = values - target
        nonlinear = sin(delta)
        derivative = -target - rates*delta
        do column = 1, size(values)
            do row = 1, size(values)
                derivative(row) = derivative(row) + weights(row,column)*nonlinear(column)
            end do
        end do
    end subroutine

    subroutine observe_thread()
        integer :: tid
        tid = omp_get_thread_num() + 1
        calls_by_thread(tid) = calls_by_thread(tid) + 1
        if (tid == 1) team_size = max(team_size, omp_get_num_threads())
    end subroutine

    subroutine print_environment(name)
        character(len=*), intent(in) :: name
        character(len=80) :: value
        integer :: length, status

        call get_environment_variable(name, value, length, status)
        if (status == 0 .and. length > 0) then
            print "(A,A,A,A)", "Environment ", name, ": ", trim(value)
        else
            print "(A,A,A)", "Environment ", name, ": (unset)"
        end if
    end subroutine
end program parallel_jacobian_benchmark
