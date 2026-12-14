module controlled_multistep_tests
    use diffeq
    implicit none
    type, extends(adams) :: controlled_adams
        integer :: test_case = 0, correct_calls = 0
    contains
        procedure :: correct => controlled_correct
    end type
contains
    subroutine controlled_correct(this, sys, h, x, ypred, ynew, converged, args, err)
        class(controlled_adams), intent(inout) :: this
        class(ode_container), intent(inout) :: sys
        real(real64), intent(in) :: h, x, ypred(:)
        real(real64), intent(out) :: ynew(:)
        logical, intent(out) :: converged
        class(*), intent(in), optional, target :: args
        type(ode_callback_error), intent(out) :: err

        this%correct_calls = this%correct_calls + 1
        err = ode_callback_error()
        converged = this%test_case /= 1
        ynew = ypred
        if (this%test_case == 2) ynew = ypred + 1.0d0
    end subroutine
end module

program diffeq_callback_status_tests
    !! Status propagation through callback wrappers, integration, and GGL.
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use diffeq
    use diffeq_errors, only : DIFFEQ_ARRAY_SIZE_ERROR, DIFFEQ_MATRIX_SIZE_ERROR, &
        DIFFEQ_INVALID_OPERATION_ERROR, DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR, &
        DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR, DIFFEQ_SINGULAR_MATRIX_ERROR, &
        DIFFEQ_INVALID_INPUT_ERROR
    use controlled_multistep_tests, only : controlled_adams
    use linalg, only : csr_matrix, diag_to_csr
    use autodiff, only : dual
    implicit none
    class(ode_integrator), allocatable :: solver
    type(ode_container) :: model
    type(ggl_container) :: ggl, ggl2
    type(controlled_adams) :: controlled
    type(ode_container) :: controlled_model
    type(ode_callback_error) :: status
    type(ode_results) :: results
    type(csr_matrix) :: sparse
    real(real64) :: matrix(1,1), augmented_mass(4,4), augmented_jac(4,4), state(4), saved(4), rhs(4)
    real(real64) :: time_derivative(1), next_step, previous_error
    real(real64) :: state2(6), saved2(6)
    real(real64), allocatable :: solution(:,:)
    integer :: method, mode, failure, threads, rhs_calls = 0
    logical :: valid
    character(16) :: command

    call get_command_argument(1, command)
    model%fcn_aware => aware_rhs
    model%jacobian_aware => aware_jacobian
    if (trim(command) == "omitted") then
        allocate(runge_kutta_45 :: solver)
        mode = 1
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], args=mode)
        stop 0
    end if

    do method = 1, 9
        call make_solver(method, solver)
        mode = 0
        if (method <= 7) then
            call solver%set_minimum_step_size(1.0d0)
            previous_error = 1.0d0
            next_step = solver%estimate_next_step_size(2.0d0, previous_error, 0.1d0, 0.0d0, err=status)
            call require(status%error_flag == DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR .and. .not.status%recoverable_error, &
                "direct step estimate reports minimum step")
            call solver%set_minimum_step_size(1.0d-14)
            next_step = solver%estimate_next_step_size(0.0d0, previous_error, 0.1d0, 0.0d0, err=status)
            call require(status%error_flag == 0 .and. next_step > 0.0d0, "direct step estimate resets status")
        end if
        call solver%set_step_limit(0)
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
        call require(status%error_flag == DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR .and. &
            .not.status%recoverable_error .and. .not.solver%get_integration_successful(), "step limit status")
        call solver%clear_buffer()
        call solver%set_step_limit(1)
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
        call require(status%error_flag == DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR .and. &
            .not.status%recoverable_error .and. .not.solver%get_integration_successful(), &
            "step limit after attempted step")
        call solver%set_step_limit(1000000)
        call solver%set_minimum_step_size(1.0d0)
        call solver%clear_buffer()
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
        call require(status%error_flag == DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR .and. &
            .not.status%recoverable_error .and. .not.solver%get_integration_successful(), "minimum step status")
        call solver%set_minimum_step_size(1.0d-14)
        call solver%clear_buffer()
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
        call require(status%error_flag == 0 .and. solver%get_integration_successful(), &
            "solver can be reused after step-size failure")
        deallocate(solver)
    end do

    controlled_model%fcn => zero_rhs
    call controlled%set_minimum_step_size(0.1d0)
    call controlled%set_maximum_step_size(0.05d0)
    do mode = 1, 3
        controlled%test_case = mode
        controlled%correct_calls = 0
        call controlled%clear_buffer()
        call controlled%solve(controlled_model, [0.0d0, 1.0d0], [0.0d0], err=status)
        call require(status%error_flag == DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR .and. &
            .not.status%recoverable_error .and. .not.controlled%get_integration_successful(), &
            "multistep minimum step branch status")
        call require(controlled%correct_calls == 1, "multistep minimum step stops immediately")
        solution = controlled%get_solution()
        if (mode == 3) then
            call require(size(solution,1) == 2, "accepted point retained on minimum step failure")
        else
            call require(size(solution,1) == 1, "rejected step not retained on minimum step failure")
        end if
    end do

    do method = 1, 9
        call make_solver(method, solver)
        call require(.not.solver%get_integration_successful(), "new solver has no successful integration")
        do mode = 1, 2
            call solver%clear_buffer()
            rhs_calls = 0
            call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
            call check_status(status, 101, "RHS failure through solver")
            call require(.not.solver%get_integration_successful(), "RHS failure marks integration unsuccessful")
            solution = solver%get_solution()
            results = solver%get_ode_results()
            call require(results%statistics%function_evaluations == rhs_calls, "failed RHS evaluation count")
            if (mode == 1) then
                call require(rhs_calls == 1 .and. size(solution,1) == 0, "initial failure stops immediately")
            else
                call require(size(solution,1) == 1, "failed step is not stored")
            end if
        end do
        mode = 9
        call model%compute_rhs(0.0d0, [1.0d0], rhs(1:1), err=status, args=mode)
        call require(status%error_flag == 109 .and. .not.status%recoverable_error, "unrecoverable RHS status")

        nullify(model%fcn_aware)
        model%fcn_ad_aware => aware_ad_rhs
        mode = 16
        call model%compute_time_derivative(0.0d0, [1.0d0], [1.0d0], time_derivative, args=mode, err=status)
        call check_status(status, 116, "AD time derivative failure")
        mode = 0
        call model%compute_time_derivative(0.0d0, [1.0d0], [1.0d0], time_derivative, args=mode, err=status)
        call require(status%error_flag == 0 .and. time_derivative(1) == 1.0d0, "AD time derivative success")
        nullify(model%fcn_ad_aware)
        model%fcn_aware => aware_rhs
        mode = 0
        call solver%clear_buffer()
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
        call require(status%error_flag == 0, "solver status reset")
        call require(solver%get_integration_successful(), "completed integration is successful")
        solution = solver%get_solution()
        call require(size(solution,1) > 0, "solution after callback failure")

        do failure = 1, 3
            mode = failure
            if (failure == 3) mode = 9
            call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
            if (mode == 9) then
                call require(status%error_flag == 109 .and. .not.status%recoverable_error, &
                    "unrecoverable RHS failure after success")
            else
                call check_status(status, 101, "RHS failure after success")
            end if
            call require(.not.solver%get_integration_successful(), "new failure clears prior success")
            mode = 0
            call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
            call require(status%error_flag == 0 .and. solver%get_integration_successful(), &
                "new success replaces prior failure")
        end do
        call solver%clear_buffer()
        call require(.not.solver%get_integration_successful(), "clearing buffer resets integration success")
        deallocate(solver)
    end do

    do method = 5, 9
        call make_solver(method, solver)
        model%mass_matrix_aware => aware_mass
        mode = 3
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
        call check_status(status, 103, "dense mass failure through solver")
        call require(.not.solver%get_integration_successful(), "dense mass failure marks integration unsuccessful")
        call model%set_is_mass_matrix_dependent(.true.)
        mode = 7
        call solver%clear_buffer()
        call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
        call check_status(status, 107, "variable mass failure through solver")
        call require(.not.solver%get_integration_successful(), "variable mass failure marks integration unsuccessful")
        call model%set_is_mass_matrix_dependent(.false.)
        nullify(model%mass_matrix_aware)
        if (method /= 9) then
            mode = 4
            call solver%clear_buffer()
            call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
            call check_status(status, 104, "dense Jacobian failure through solver")
            call require(.not.solver%get_integration_successful(), "Jacobian failure marks integration unsuccessful")
        end if
        deallocate(solver)
    end do

    call make_solver(3, solver)
    call solver%set_dense_output_enabled(.true.)
    mode = 8
    rhs_calls = 0
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
    call check_status(status, 108, "RK853 dense-output callback failure")
    call require(.not.solver%get_integration_successful(), "dense-output failure marks integration unsuccessful")
    call require(rhs_calls == 14, "RK853 stops during dense-output setup")
    results = solver%get_ode_results()
    call require(results%statistics%function_evaluations == rhs_calls, "failed dense-output evaluation count")
    solution = solver%get_solution()
    call require(size(solution,1) == 1, "failed dense-output step is not stored")
    deallocate(solver)

    allocate(bdf :: solver)
    model%sparse_jacobian_aware => aware_sparse_jacobian
    mode = 5
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
    call check_status(status, 105, "sparse Jacobian failure through solver")
    call require(.not.solver%get_integration_successful(), "sparse Jacobian failure marks integration unsuccessful")
    model%sparse_mass_matrix_aware => aware_sparse_mass
    mode = 6
    call solver%clear_buffer()
    call solver%solve(model, [0.0d0, 0.1d0], [1.0d0], err=status, args=mode)
    call check_status(status, 106, "sparse mass failure through solver")
    call require(.not.solver%get_integration_successful(), "sparse mass failure marks integration unsuccessful")
    call model%compute_sparse_mass_matrix(0.0d0, [1.0d0], sparse, args=mode, err=status)
    call check_status(status, 106, "direct sparse mass failure")
    deallocate(solver)
    nullify(model%sparse_jacobian_aware, model%sparse_mass_matrix_aware)

    model%mass_matrix_aware => aware_mass
    mode = 3
    call model%compute_mass_matrix(0.0d0, [1.0d0], matrix, args=mode, err=status)
    call check_status(status, 103, "direct dense mass failure")
    model%mass_matrix => legacy_mass
    call model%compute_mass_matrix(0.0d0, [1.0d0], matrix, args=mode, err=status)
    call require(status%error_flag == DIFFEQ_INVALID_OPERATION_ERROR, "conflicting mass callbacks")
    nullify(model%mass_matrix)

    call ggl%initialize(1, 1)
    ggl%fcn_aware => aware_force
    ggl%constraints_aware => aware_constraints
    ggl%constraint_jacobian_aware => aware_gradient
    ggl%constraint_curvature_aware => aware_curvature
    ggl%mass_matrix_aware => aware_mass
    state = [1.0d0, 0.0d0, 0.0d0, 0.0d0]
    call ggl%compute_rhs(0.0d0, state(1:3), rhs, err=status)
    call require(status%error_flag == DIFFEQ_ARRAY_SIZE_ERROR, "GGL state size status")
    call ggl%compute_mass_matrix(0.0d0, state, matrix, err=status)
    call require(status%error_flag == DIFFEQ_MATRIX_SIZE_ERROR, "GGL mass size status")
    do mode = 11, 15
        call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
        call check_status(status, 100 + mode, "GGL callback failure")
    end do
    mode = 17
    do threads = 1, 2
        call ggl%set_thread_count(threads)
        call ggl%compute_jacobian(0.0d0, state, augmented_jac, err=status, args=mode)
        call check_status(status, 117, "GGL finite-difference callback failure")
    end do
    call ggl%set_thread_count(1)
    mode = 11
    valid = ggl%validate_initial_conditions(0.0d0, state, 1.0d0, args=mode, err=status)
    call check_status(status, 111, "GGL validation failure")
    call require(.not.valid, "GGL validation failure result")
    mode = 13
    saved = state
    call ggl%initialize_multipliers(0.0d0, state, args=mode, err=status)
    call check_status(status, 113, "GGL multiplier initialization failure")
    call require(all(state == saved), "GGL initialization preserves state on failure")
    do method = 5, 8
        call make_solver(method, solver)
        do mode = 11, 15
            call solver%clear_buffer()
            call solver%solve(ggl, [0.0d0, 0.1d0], state, err=status, args=mode)
            call check_status(status, 100 + mode, "GGL callback failure through solver")
        end do
        deallocate(solver)
    end do
    nullify(ggl%mass_matrix_aware)
    ggl%sparse_mass_matrix_aware => aware_sparse_mass
    mode = 6
    call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
    call check_status(status, 106, "GGL sparse physical mass failure")
    call ggl%compute_mass_matrix(0.0d0, state, augmented_mass, args=mode, err=status)
    call check_status(status, 106, "GGL sparse-to-dense mass failure")
    call ggl%compute_sparse_mass_matrix(0.0d0, state, sparse, args=mode, err=status)
    call check_status(status, 106, "GGL sparse augmented mass failure")

    nullify(ggl%sparse_mass_matrix_aware)
    ggl%mass_matrix_aware => aware_mass
    mode = 18
    call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
    call require(status%error_flag == DIFFEQ_SINGULAR_MATRIX_ERROR .and. &
        .not.status%recoverable_error, "GGL dense singular mass status")
    saved = state
    call ggl%initialize_multipliers(0.0d0, state, args=mode, err=status)
    call require(status%error_flag == DIFFEQ_SINGULAR_MATRIX_ERROR .and. &
        all(state == saved), "GGL dense singular initialization status")
    allocate(bdf :: solver)
    call solver%solve(ggl, [0.0d0, 0.1d0], state, err=status, args=mode)
    call require(status%error_flag == DIFFEQ_SINGULAR_MATRIX_ERROR .and. &
        .not.solver%get_integration_successful(), "GGL BDF singular mass")
    deallocate(solver)
    mode = 24
    call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
    call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, &
        "GGL nonfinite dense RHS mass")
    call ggl%compute_mass_matrix(0.0d0, state, augmented_mass, &
        args=mode, err=status)
    call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, &
        "GGL nonfinite dense mass")
    call ggl%compute_sparse_mass_matrix(0.0d0, state, sparse, &
        args=mode, err=status)
    call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, &
        "GGL nonfinite dense-to-sparse mass")
    mode = 0
    call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
    call require(status%error_flag == 0, "GGL dense workspace after failure")

    mode = 21
    saved = state
    call ggl%initialize_multipliers(0.0d0, state, args=mode, err=status)
    call require(status%error_flag == DIFFEQ_SINGULAR_MATRIX_ERROR .and. &
        all(state == saved), "GGL singular constraint Gram matrix")
    call ggl2%initialize(2, 1)
    ggl2%fcn_aware => aware_force
    ggl2%constraints_aware => aware_constraints
    ggl2%constraint_jacobian_aware => aware_gradient
    ggl2%constraint_curvature_aware => aware_curvature
    ggl2%mass_matrix_aware => aware_mass
    state2 = [1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]
    saved2 = state2
    mode = 22
    call ggl2%initialize_multipliers(0.0d0, state2, args=mode, err=status)
    call require(status%error_flag == DIFFEQ_SINGULAR_MATRIX_ERROR .and. &
        all(state2 == saved2), "GGL singular mass-weighted constraint matrix")

    nullify(ggl%mass_matrix_aware)
    ggl%sparse_mass_matrix_aware => aware_sparse_mass
    mode = 20
    call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
    call require(status%error_flag == DIFFEQ_SINGULAR_MATRIX_ERROR, &
        "GGL sparse singular mass status")
    saved = state
    call ggl%initialize_multipliers(0.0d0, state, args=mode, err=status)
    call require(status%error_flag == DIFFEQ_SINGULAR_MATRIX_ERROR .and. &
        all(state == saved), "GGL sparse singular initialization status")
    do mode = 19, 23, 4
        call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
        if (mode == 19) then
            failure = DIFFEQ_MATRIX_SIZE_ERROR
        else
            failure = DIFFEQ_INVALID_INPUT_ERROR
        end if
        call require(status%error_flag == failure, "GGL bad sparse RHS mass")
        call ggl%compute_mass_matrix(0.0d0, state, augmented_mass, &
            args=mode, err=status)
        call require(status%error_flag == failure, "GGL bad sparse dense mass")
        call ggl%compute_sparse_mass_matrix(0.0d0, state, sparse, &
            args=mode, err=status)
        call require(status%error_flag == failure, "GGL bad sparse mass")
    end do
    mode = 0
    valid = ggl%validate_initial_conditions(0.0d0, state, -1.0d0, &
        args=mode, err=status)
    call require(.not.valid .and. status%error_flag == &
        DIFFEQ_INVALID_INPUT_ERROR, "GGL invalid consistency tolerance")
    call ggl%compute_rhs(0.0d0, state, rhs, err=status, args=mode)
    call require(status%error_flag == 0, "GGL status resets after failures")
    print *, "Callback status tests passed."

contains
    subroutine zero_rhs(x, y, f, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = 0.0d0
    end subroutine

    subroutine require(condition, label)
        logical, intent(in) :: condition
        character(*), intent(in) :: label
        if (.not.condition) then
            print *, "FAIL: ", label
            error stop 1
        end if
    end subroutine

    subroutine check_status(error, code, label)
        type(ode_callback_error), intent(in) :: error
        integer, intent(in) :: code
        character(*), intent(in) :: label
        if (error%error_flag /= code .or. .not.error%recoverable_error) then
            print *, "FAIL: ", label, " status=", error%error_flag, error%recoverable_error
            error stop 1
        end if
    end subroutine

    subroutine make_solver(index, integrator)
        integer, intent(in) :: index
        class(ode_integrator), allocatable, intent(out) :: integrator
        select case(index)
        case(1)
            allocate(runge_kutta_23 :: integrator)
        case(2)
            allocate(runge_kutta_45 :: integrator)
        case(3)
            allocate(runge_kutta_853 :: integrator)
        case(4)
            allocate(tsitouras_54 :: integrator)
        case(5)
            allocate(rosenbrock :: integrator)
        case(6)
            allocate(kennedy_carpenter_4 :: integrator)
        case(7)
            allocate(kennedy_carpenter_5 :: integrator)
        case(8)
            allocate(bdf :: integrator)
        case(9)
            allocate(adams :: integrator)
        end select
        call integrator%set_maximum_step_size(0.01d0)
    end subroutine

    integer function selected(args) result(value)
        class(*), intent(in), optional :: args
        value = 0
        if (present(args)) then
            select type(args)
            type is(integer)
                value = args
            end select
        end if
    end function

    subroutine aware_rhs(x, y, f, err, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        rhs_calls = rhs_calls + 1
        if (selected(args) == 8 .and. rhs_calls == 14) then
            err = ode_callback_error(108, .true.)
            return
        end if
        if (selected(args) == 9) then
            err = ode_callback_error(109)
            return
        end if
        if (selected(args) == 1 .or. (selected(args) == 2 .and. x > 0.0d0)) then
            err = ode_callback_error(101, .true.)
            return
        end if
        f = -y
    end subroutine

    subroutine aware_ad_rhs(x, y, f, err, args)
        type(dual), intent(in) :: x, y(:)
        type(dual), intent(out) :: f(:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 16) then
            err = ode_callback_error(116, .true.)
            return
        end if
        f%x = x%x * y%x
        f%dx = x%dx * y%x + x%x * y%dx
    end subroutine

    subroutine aware_jacobian(x, y, jac, err, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: jac(:,:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 4) then
            err = ode_callback_error(104, .true.)
            return
        end if
        jac = -1.0d0
    end subroutine

    subroutine aware_mass(x, y, mass, err, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: mass(:,:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 3 .or. selected(args) == 15 .or. &
            (selected(args) == 7 .and. x > 0.0d0)) then
            err = ode_callback_error(100 + selected(args), .true.)
            return
        end if
        mass = 1.0d0
        if (selected(args) == 18) mass = 0.0d0
        if (selected(args) == 22) then
            mass = 0.0d0
            mass(1,1) = 1.0d0
            mass(2,2) = -1.0d0
        end if
        if (selected(args) == 24) mass = ieee_value(0.0d0, ieee_quiet_nan)
    end subroutine

    subroutine legacy_mass(x, y, mass, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: mass(:,:)
        class(*), intent(in), optional :: args
        mass = 1.0d0
    end subroutine

    subroutine aware_sparse_jacobian(x, y, jac, err, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: jac
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 5) then
            err = ode_callback_error(105, .true.)
            return
        end if
        jac = diag_to_csr([-1.0d0])
    end subroutine

    subroutine aware_sparse_mass(x, y, mass, err, args)
        real(real64), intent(in) :: x, y(:)
        type(csr_matrix), intent(out) :: mass
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 6) then
            err = ode_callback_error(106, .true.)
            return
        end if
        mass = diag_to_csr([1.0d0])
        if (selected(args) == 19) mass = diag_to_csr([1.0d0, 1.0d0])
        if (selected(args) == 20) mass = diag_to_csr([0.0d0])
        if (selected(args) == 23) mass%row_indices(1) = 2
    end subroutine

    subroutine aware_force(x, y, f, err, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: f(:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 14) then
            err = ode_callback_error(114, .true.)
            return
        end if
        f = 0.0d0
    end subroutine

    subroutine aware_constraints(x, q, g, err, args)
        real(real64), intent(in) :: x, q(:)
        real(real64), intent(out) :: g(:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 11) then
            err = ode_callback_error(111, .true.)
            return
        end if
        if (selected(args) == 17 .and. q(1) > 1.0d0) then
            err = ode_callback_error(117, .true.)
            return
        end if
        g = q(1)
    end subroutine

    subroutine aware_gradient(x, q, gradient, err, args)
        real(real64), intent(in) :: x, q(:)
        real(real64), intent(out) :: gradient(:,:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 12) then
            err = ode_callback_error(112, .true.)
            return
        end if
        gradient = 1.0d0
        if (selected(args) == 21) gradient = 0.0d0
    end subroutine

    subroutine aware_curvature(x, q, direction, v, curvature, err, args)
        real(real64), intent(in) :: x, q(:), direction(:), v(:)
        real(real64), intent(out) :: curvature(:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        if (selected(args) == 13) then
            err = ode_callback_error(113, .true.)
            return
        end if
        curvature = 0.0d0
    end subroutine
end program
