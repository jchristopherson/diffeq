program diffeq_dense_output_tests
    use diffeq
    use diffeq_errors, only : DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf
    implicit none

    class(ode_integrator), allocatable :: solver
    type(ode_container) :: model
    type(ode_results) :: before, after
    character(len=32) :: mode
    integer :: method, direction, output_mode, calls, saved_calls, i, problem
    integer :: rhs_calls
    logical :: fail_midpoint_rhs = .false.
    integer :: midpoint_rhs_calls = 0, midpoint_fail_on = 0
    real(real64) :: x_start, x_end, x_query, y(2), repeated(2), wrong_size(1)
    real(real64), allocatable :: solution(:,:)

    model%fcn => rhs
    call get_command_argument(1, mode)
    if (len_trim(mode) > 0) then
        call error_case(trim(mode))
        stop
    end if

    do method = 1, 9
        select case (method)
        case (1)
            allocate(runge_kutta_23 :: solver)
        case (2)
            allocate(runge_kutta_45 :: solver)
        case (3)
            allocate(runge_kutta_853 :: solver)
        case (4)
            allocate(tsitouras_54 :: solver)
        case (5)
            allocate(rosenbrock :: solver)
        case (6)
            allocate(kennedy_carpenter_4 :: solver)
        case (7)
            allocate(kennedy_carpenter_5 :: solver)
        case (8)
            allocate(bdf :: solver)
        case (9)
            allocate(adams :: solver)
        end select

        call check(.not.solver%get_dense_output_enabled(), "default setting")
        call check(.not.solver%has_dense_output(), "initial availability")
        call solver%set_absolute_tolerance(1.0d-9)
        call solver%set_relative_tolerance(1.0d-9)
        call solver%set_maximum_step_size(0.05d0)
        do direction = -1, 1, 2
            do output_mode = 1, 2
                call solver%clear_buffer()
                call solver%set_dense_output_enabled(output_mode == 1)
                calls = 0
                rhs_calls = 0
                if (output_mode == 1) then
                    call solver%solve(model, [0.0d0, direction * 0.4d0], &
                        [1.0d0, 1.0d0], args=calls)
                else
                    call solver%solve(model, [0.0d0, direction * 0.2d0, direction * 0.4d0], &
                        [1.0d0, 1.0d0], args=calls)
                end if
                call check(solver%has_dense_output(), "accepted-step availability")
                call solver%get_dense_interval(x_start, x_end)
                call check(direction * (x_end - x_start) > 0.0d0, "interval direction")
                call check(abs(x_end - x_start) <= 0.0500000001d0, "interval is one step")
                before = solver%get_ode_results()
                saved_calls = rhs_calls
                do i = 0, 4
                    x_query = x_start + (x_end - x_start) * (i / 4.0d0)
                    if (i == 4) x_query = x_end
                    call solver%evaluate_dense(x_query, y)
                    call check(maxval(abs(y - exact(x_query))) < 3.0d-6, "dense accuracy")
                end do
                call solver%evaluate_dense(x_start, y)
                call solver%evaluate_dense(x_end, repeated)
                solution = solver%get_solution()
                call solver%evaluate_dense(solution(size(solution,1),1), y)
                call check(maxval(abs(y - solution(size(solution,1),2:3))) < 1.0d-12, &
                    "reported endpoint agrees")
                call solver%evaluate_dense(x_end, y)
                call check(all(y == repeated), "repeatability")
                after = solver%get_ode_results()
                call check(rhs_calls == saved_calls, "evaluation does not call RHS")
                call check(before%statistics%function_evaluations == &
                    after%statistics%function_evaluations, "evaluation preserves statistics")
                call check(before%count() == after%count(), "evaluation preserves buffer")

                select type (solver)
                class is (multistep_integrator)
                    call solver%interpolate(x_end, repeated)
                    call check(maxval(abs(y - repeated)) < 1.0d-12, "legacy interpolation")
                    call solver%reset_history()
                    call check(.not.solver%has_dense_output(), "history reset invalidates")
                end select
                call solver%clear_buffer()
                call check(.not.solver%has_dense_output(), "buffer reset invalidates")
            end do
        end do

        ! A new solve without preparation must not expose the preceding interpolant.
        call solver%set_dense_output_enabled(.true.)
        call solver%solve(model, [0.0d0, 0.4d0], [1.0d0, 1.0d0], args=calls)
        call check(solver%has_dense_output(), "explicit preparation")
        call solver%set_dense_output_enabled(.false.)
        call check(.not.solver%has_dense_output(), "setting invalidates")
        call solver%clear_buffer()
        call solver%set_maximum_step_size(0.05d0)
        call solver%solve(model, [0.0d0, 0.4d0], [1.0d0, 1.0d0], args=calls)
        if (solver%has_dense_output()) then
            call solver%get_dense_interval(x_start, x_end)
            call check(x_end > 0.4d0, "disabled mode prepares only for overshoot")
        end if
        if (method == 3) then
            before = solver%get_ode_results()
            saved_calls = merge(1, 0, solver%has_dense_output())
            call solver%clear_buffer()
            call solver%set_dense_output_enabled(.true.)
            call solver%solve(model, [0.0d0, 0.4d0], [1.0d0, 1.0d0], args=calls)
            after = solver%get_ode_results()
            call check(before%statistics%successful_steps == after%statistics%successful_steps, &
                "dense preparation preserves step selection")
            call check(after%statistics%function_evaluations - before%statistics%function_evaluations == &
                3 * (after%statistics%successful_steps - saved_calls), "RK853 opt-in cost")
        end if

        if (method >= 5) then
            do problem = 1, 2
                if (problem == 2 .and. method == 9) cycle
                call solver%clear_buffer()
                call solver%set_dense_output_enabled(.true.)
                if (problem == 1) then
                    model%fcn => mass_rhs
                    model%mass_matrix => mass_matrix
                else
                    model%fcn => dae_rhs
                    model%mass_matrix => singular_mass
                end if
                call solver%solve(model, [0.0d0, 0.4d0], [1.0d0, 1.0d0], args=calls)
                call solver%get_dense_interval(x_start, x_end)
                do i = 0, 4
                    x_query = x_start + (x_end - x_start) * (i / 4.0d0)
                    if (i == 4) x_query = x_end
                    call solver%evaluate_dense(x_query, y)
                    call check(maxval(abs(y - exact(x_query))) < 3.0d-6, "mass-matrix dense accuracy")
                end do
            end do
            nullify(model%mass_matrix)
            model%fcn => rhs
        end if

        call solver%clear_buffer()
        call solver%set_dense_output_enabled(.true.)
        call solver%solve(model, [0.0d0, 0.4d0], [1.0d0], args=calls)
        call solver%get_dense_interval(x_start, x_end)
        call solver%evaluate_dense(0.5d0 * (x_start + x_end), wrong_size)
        call check(abs(wrong_size(1) - exp(0.5d0 * (x_start + x_end))) < 3.0d-6, &
            "state-count change")
        deallocate(solver)
    end do
    call check_rk45_coefficients()
    call check_kc_midpoint_accuracy()
    call check_kc_singular_interpolation()
    call check_kc_midpoint_solve()
    call check_kc_midpoint_failure()

contains
    subroutine check_kc_midpoint_accuracy()
        type(kennedy_carpenter_5) :: kc
        type(ode_container) :: polynomial_model
        type(ode_callback_error) :: status
        real(real64) :: y0(2), f0(2), yn(2), fn(2), yerr(2), value(2), baseline(3)
        real(real64) :: stages(2,8), h, point, error, quarter_error(2)
        integer :: sign_h, index, scale_index

        polynomial_model%fcn => polynomial_rhs
        y0 = 0.0d0
        f0 = 0.0d0
        call kc%set_absolute_tolerance(1.0d-9)
        call kc%set_relative_tolerance(1.0d-9)
        do sign_h = -1, 1, 2
            do scale_index = 1, 2
                h = sign_h * 0.8d0 / 2**(scale_index-1)
                call kc%set_midpoint_dense_output(.false.)
                call kc%attempt_step(polynomial_model, h, 0.0d0, y0, f0, yn, fn, yerr, stages, err=status)
                call check(status%error_flag == 0, "KC polynomial step")
                call kc%post_step_action(polynomial_model, .true., 0.0d0, h, y0, yn, f0, fn, stages, err=status)
                do index = 1, 3
                    point = h * index / 4.0d0
                    call kc%interpolate(point, 0.0d0, y0, f0, h, yn, fn, value)
                    baseline(index) = maxval(abs(value - [point**4, 2.0d0 * point**4]))
                end do
                call kc%set_midpoint_dense_output(.true.)
                call kc%post_step_action(polynomial_model, .true., 0.0d0, h, y0, yn, f0, fn, stages, err=status)
                call check(status%error_flag == 0, "KC midpoint preparation")
                do index = 1, 3
                    point = h * index / 4.0d0
                    call kc%interpolate(point, 0.0d0, y0, f0, h, yn, fn, value)
                    error = maxval(abs(value - [point**4, 2.0d0 * point**4]))
                    call check(error < 0.125d0 * baseline(index), "KC midpoint improves interior accuracy")
                    if (index == 1) quarter_error(scale_index) = error
                end do
            end do
            call check(abs(quarter_error(1) / quarter_error(2) - 16.0d0) < 1.0d-6, &
                "KC midpoint interpolation convergence")
        end do
    end subroutine

    subroutine check_kc_singular_interpolation()
        type(kennedy_carpenter_5) :: kc
        type(ode_container) :: system
        type(ode_callback_error) :: status
        real(real64) :: y0(2), f0(2), yn(2), fn(2), yerr(2), stages(2,8), value(2), point
        integer :: sign_h, index

        system%fcn => polynomial_dae_rhs
        system%mass_matrix => singular_mass
        y0 = 0.0d0
        f0 = 0.0d0
        call kc%set_absolute_tolerance(1.0d-9)
        call kc%set_relative_tolerance(1.0d-9)
        call kc%set_midpoint_dense_output(.true.)
        do sign_h = -1, 1, 2
            call kc%attempt_step(system, sign_h * 0.8d0, 0.0d0, y0, f0, yn, fn, yerr, stages, err=status)
            call check(status%error_flag == 0, "KC polynomial DAE step")
            call kc%post_step_action(system, .true., 0.0d0, sign_h * 0.8d0, &
                y0, yn, f0, fn, stages, err=status)
            call check(status%error_flag == 0, "KC polynomial DAE preparation")
            do index = 1, 7
                point = sign_h * 0.1d0 * index
                call kc%interpolate(point, 0.0d0, y0, f0, sign_h * 0.8d0, yn, fn, value)
                call check(maxval(abs(value - point**4)) < 1.0d-8, "KC polynomial DAE interpolation")
            end do
        end do
    end subroutine

    subroutine polynomial_dae_rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        derivative = [4.0d0 * x**3, state(2) - state(1)]
    end subroutine

    subroutine check_kc_midpoint_solve()
        class(kennedy_carpenter), allocatable :: kc
        type(ode_container) :: system
        type(ode_callback_error) :: status
        real(real64) :: start, finish, point, value(2)
        integer :: kind, sign_h, mass_kind, index, callback_args

        do kind = 4, 5
            if (kind == 4) then
                allocate(kennedy_carpenter_4 :: kc)
            else
                allocate(kennedy_carpenter_5 :: kc)
            end if
            call check(.not.kc%get_midpoint_dense_output(), "KC midpoint default")
            call kc%set_midpoint_dense_output(.true.)
            call kc%set_dense_output_enabled(.true.)
            call kc%set_absolute_tolerance(1.0d-9)
            call kc%set_relative_tolerance(1.0d-9)
            call kc%set_maximum_step_size(0.05d0)
            do mass_kind = 0, 5
                nullify(system%mass_matrix)
                call system%set_is_mass_matrix_dependent(.false.)
                select case (mass_kind)
                case (0)
                    system%fcn => rhs
                case (1)
                    system%fcn => mass_rhs
                    system%mass_matrix => mass_matrix
                case (2)
                    system%fcn => dae_rhs
                    system%mass_matrix => singular_mass
                case (3)
                    system%fcn => dependent_mass_rhs
                    system%mass_matrix => dependent_mass
                    call system%set_is_mass_matrix_dependent(.true.)
                case (4)
                    system%fcn => dependent_dae_rhs
                    system%mass_matrix => dependent_singular_mass
                    call system%set_is_mass_matrix_dependent(.true.)
                case (5)
                    system%fcn => nonlinear_dae_rhs
                    system%mass_matrix => dependent_singular_mass
                    call system%set_is_mass_matrix_dependent(.true.)
                end select
                do sign_h = -1, 1, 2
                    callback_args = 0
                    call kc%clear_buffer()
                    call kc%solve(system, [0.0d0, sign_h * 0.4d0], [1.0d0, 1.0d0], &
                        args=callback_args, err=status)
                    call check(status%error_flag == 0, "KC midpoint solve")
                    call kc%get_dense_interval(start, finish)
                    do index = 0, 4
                        point = start + (finish - start) * index / 4.0d0
                        if (index == 4) point = finish
                        call kc%evaluate_dense(point, value)
                        if (mass_kind == 4) then
                            call check(maxval(abs(value - exp(-point))) < 3.0d-6, "KC midpoint dependent DAE")
                        else
                            call check(maxval(abs(value - exact(point))) < 3.0d-6, "KC midpoint mass accuracy")
                        end if
                    end do
                end do
            end do
            call kc%set_midpoint_dense_output(.false.)
            call check(.not.kc%has_dense_output(), "KC setting invalidates dense output")
            deallocate(kc)
        end do
    end subroutine

    subroutine check_kc_midpoint_failure()
        type(kennedy_carpenter_5) :: kc
        type(ode_container) :: system
        type(ode_callback_error) :: status
        real(real64) :: y0(1), f0(1), yn(1), fn(1), yerr(1), stages(1,8), value(1)

        system%fcn_aware => midpoint_aware_rhs
        y0 = 0.0d0
        f0 = 0.0d0
        call kc%set_absolute_tolerance(1.0d-9)
        call kc%set_relative_tolerance(1.0d-9)
        call kc%set_midpoint_dense_output(.true.)
        call kc%attempt_step(system, 1.0d0, 0.0d0, y0, f0, yn, fn, yerr, stages, err=status)
        call check(status%error_flag == 0, "KC midpoint failure setup")

        fail_midpoint_rhs = .true.
        call kc%post_step_action(system, .true., 0.0d0, 1.0d0, y0, yn, f0, fn, stages, err=status)
        call check(status%error_flag == 501, "KC midpoint callback failure")
        fail_midpoint_rhs = .false.

        call kc%set_step_limit(1)
        call kc%post_step_action(system, .true., 0.0d0, 1.0d0, y0, yn, f0, fn, stages, err=status)
        call check(status%error_flag == DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR, "KC midpoint retry limit")
        call kc%set_step_limit(10000)
        call kc%post_step_action(system, .true., 0.0d0, 1.0d0, y0, yn, f0, fn, stages, err=status)
        call check(status%error_flag == 0, "KC midpoint retry succeeds")
        call kc%interpolate(0.5d0, 0.0d0, y0, f0, 1.0d0, yn, fn, value)
        call check(abs(value(1) - 0.5d0**5) < 1.0d-8, "KC midpoint retry accuracy")

        call kc%set_dense_output_enabled(.true.)
        call kc%set_midpoint_dense_output(.false.)
        call kc%set_absolute_tolerance(1.0d-2)
        call kc%set_relative_tolerance(1.0d-2)
        call kc%set_step_limit(1)
        midpoint_rhs_calls = 0
        call kc%solve(system, [0.0d0, 1.0d0], y0, err=status)
        call check(status%error_flag == DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR, "KC main step setup")
        midpoint_fail_on = midpoint_rhs_calls + 1
        midpoint_rhs_calls = 0
        call kc%clear_buffer()
        call kc%set_midpoint_dense_output(.true.)
        call kc%solve(system, [0.0d0, 1.0d0], y0, err=status)
        call check(status%error_flag == 501, "KC midpoint solve callback status")
        call check(.not.kc%get_integration_successful() .and. .not.kc%has_dense_output(), &
            "KC midpoint failure invalidates output")
        midpoint_fail_on = 0
    end subroutine

    subroutine midpoint_aware_rhs(x, state, derivative, err, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        type(ode_callback_error), intent(out) :: err
        class(*), intent(in), optional :: args
        err = ode_callback_error()
        midpoint_rhs_calls = midpoint_rhs_calls + 1
        if (fail_midpoint_rhs .or. midpoint_rhs_calls == midpoint_fail_on) then
            err = ode_callback_error(501, .false.)
            return
        end if
        derivative = 5.0d0 * x**4
    end subroutine

    subroutine dependent_mass_rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        call rhs(x, state, derivative, args)
        derivative(1) = (1.0d0 + state(1)**2) * derivative(1)
        derivative(2) = (2.0d0 + state(2)**2) * derivative(2)
    end subroutine

    subroutine dependent_mass(x, state, mass, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: mass(:,:)
        class(*), intent(in), optional :: args
        mass = 0.0d0
        mass(1,1) = 1.0d0 + state(1)**2
        mass(2,2) = 2.0d0 + state(2)**2
    end subroutine

    subroutine dependent_dae_rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        derivative = [-state(1), -state(1)**2 + state(2) - state(1)]
    end subroutine

    subroutine nonlinear_dae_rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        derivative = [state(1), state(1)**2 + state(2) - state(1)**(-2)]
    end subroutine

    subroutine dependent_singular_mass(x, state, mass, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: mass(:,:)
        class(*), intent(in), optional :: args
        mass = 0.0d0
        mass(1,1) = 1.0d0
        mass(2,1) = state(1)
    end subroutine

    subroutine check_rk45_coefficients()
        type(runge_kutta_45) :: rk45
        type(ode_container) :: polynomial_model
        type(ode_callback_error) :: status
        real(real64) :: y0(2), f0(2), yn(2), fn(2), yerr(2), interpolated(2)
        real(real64), allocatable :: stages(:,:)
        polynomial_model%fcn => polynomial_rhs
        y0 = 0.0d0
        f0 = 0.0d0
        allocate(stages(2, rk45%get_stage_count()))
        call rk45%attempt_step(polynomial_model, 1.0d0, 0.0d0, y0, f0, yn, fn, yerr, stages, err=status)
        call check(status%error_flag == 0, "RK45 step status")
        call rk45%post_step_action(polynomial_model, .true., 0.0d0, 1.0d0, y0, yn, f0, fn, stages, err=status)
        call check(status%error_flag == 0, "RK45 interpolation status")
        call rk45%interpolate(0.5d0, 0.0d0, y0, f0, 1.0d0, yn, fn, interpolated)
        call check(maxval(abs(interpolated - [0.0625d0, 0.125d0])) < 1.0d-12, &
            "RK45 component-specific coefficients")
    end subroutine

    subroutine polynomial_rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        derivative = [4.0d0 * x**3, 8.0d0 * x**3]
    end subroutine

    subroutine check(condition, label)
        logical, intent(in) :: condition
        character(len=*), intent(in) :: label
        if (.not.condition) then
            print *, "Dense output test failed: ", label, " method ", method
            error stop 1
        end if
    end subroutine

    function exact(x) result(value)
        real(real64), intent(in) :: x
        real(real64) :: value(2)
        value = [exp(x), exp(-2.0d0 * x)]
    end function

    subroutine rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        if (.not.present(args)) error stop "Missing dense-output user arguments"
        select type (args)
        type is (integer)
            rhs_calls = rhs_calls + 1
        class default
            error stop "Unexpected user arguments"
        end select
        derivative(1) = state(1)
        if (size(state) > 1) derivative(2) = -2.0d0 * state(2)
    end subroutine

    subroutine mass_rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        call rhs(x, state, derivative, args)
        derivative = derivative * [2.0d0, 3.0d0]
    end subroutine

    subroutine mass_matrix(x, state, mass, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: mass(:,:)
        class(*), intent(in), optional :: args
        mass = 0.0d0
        mass(1,1) = 2.0d0
        mass(2,2) = 3.0d0
    end subroutine

    subroutine dae_rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        call rhs(x, state, derivative, args)
        derivative(2) = state(2) - exp(-2.0d0 * x)
    end subroutine

    subroutine singular_mass(x, state, mass, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: mass(:,:)
        class(*), intent(in), optional :: args
        mass = 0.0d0
        mass(1,1) = 1.0d0
    end subroutine

    subroutine error_case(name)
        character(len=*), intent(in) :: name
        if (index(name, "multistep") > 0) then
            allocate(bdf :: solver)
        else
            allocate(runge_kutta_853 :: solver)
        end if
        if (index(name, "unavailable") > 0) then
            call solver%evaluate_dense(0.0d0, y)
        else if (index(name, "interval") > 0) then
            call solver%get_dense_interval(x_start, x_end)
        else
            calls = 0
            call solver%set_dense_output_enabled(.true.)
            call solver%solve(model, [0.0d0, -0.4d0], [1.0d0, 1.0d0], args=calls)
            call solver%get_dense_interval(x_start, x_end)
            if (index(name, "size") > 0) then
                call solver%evaluate_dense(x_end, wrong_size)
            else if (index(name, "nan") > 0) then
                call solver%evaluate_dense(ieee_value(0.0d0, ieee_quiet_nan), y)
            else if (index(name, "infinite") > 0) then
                call solver%evaluate_dense(ieee_value(0.0d0, ieee_positive_inf), y)
            else if (index(name, "before") > 0) then
                call solver%evaluate_dense(max(x_start, x_end) + 1.0d0, y)
            else if (index(name, "after") > 0) then
                call solver%evaluate_dense(min(x_start, x_end) - 1.0d0, y)
            else
                error stop "Unknown dense-output error case"
            end if
        end if
    end subroutine
end program
