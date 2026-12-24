module ggl_motion_test_model
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf
    use diffeq
    use linalg, only : csr_matrix, create_csr_matrix
    implicit none

    type :: motion_parameters
        real(real64) :: speed = 3.0d0, acceleration = 2.0d0
        integer :: bad = 0
    end type
contains
    subroutine force(t, y, f, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: f(:)
        class(*), intent(in), optional :: args
        f = 1.0d0
    end subroutine

    subroutine dense_mass(t, q, mass, args)
        real(real64), intent(in) :: t, q(:)
        real(real64), intent(out) :: mass(:,:)
        class(*), intent(in), optional :: args
        mass = 2.0d0
    end subroutine

    subroutine sparse_mass(t, q, mass, args)
        real(real64), intent(in) :: t, q(:)
        type(csr_matrix), intent(out) :: mass
        class(*), intent(in), optional :: args
        mass = create_csr_matrix(1, 1, [1], [1], [2.0d0])
    end subroutine

    subroutine constraint(t, q, g, args)
        real(real64), intent(in) :: t, q(:)
        real(real64), intent(out) :: g(:)
        class(*), intent(in), optional :: args
        select type (args)
        type is (motion_parameters)
            g = q(1)**2 - 4.0d0 - args%speed*t - 0.5d0*args%acceleration*t**2
        class default
            error stop "Missing motion parameters"
        end select
    end subroutine

    subroutine gradient(t, q, g, args)
        real(real64), intent(in) :: t, q(:)
        real(real64), intent(out) :: g(:,:)
        class(*), intent(in), optional :: args
        g(1,1) = 2.0d0*q(1)
    end subroutine

    subroutine curvature(t, q, direction, v, c, args)
        real(real64), intent(in) :: t, q(:), direction(:), v(:)
        real(real64), intent(out) :: c(:)
        class(*), intent(in), optional :: args
        c = 2.0d0*direction(1)*v(1)
    end subroutine

    subroutine time_derivatives(t, q, gt, gtt, args)
        real(real64), intent(in) :: t, q(:)
        real(real64), intent(out) :: gt(:), gtt(:)
        class(*), intent(in), optional :: args
        select type (args)
        type is (motion_parameters)
            gt = -args%speed - args%acceleration*t
            gtt = -args%acceleration
            if (args%bad == 1) gt = ieee_value(0.0d0, ieee_quiet_nan)
            if (args%bad == 2) gtt = ieee_value(0.0d0, ieee_positive_inf)
        class default
            error stop "Missing motion parameters"
        end select
    end subroutine

    subroutine configure(model)
        type(ggl_container), intent(out) :: model
        call model%initialize(1, 1, alpha=2.0d0, beta=3.0d0)
        model%fcn => force
        model%constraints => constraint
        model%constraint_jacobian => gradient
        model%constraint_curvature => curvature
        model%constraint_time_derivatives => time_derivatives
    end subroutine

    subroutine require(condition, message)
        logical, intent(in) :: condition
        character(*), intent(in) :: message
        if (.not.condition) then
            print *, "FAILED: ", message
            error stop 1
        end if
    end subroutine

    subroutine integration_test(solver, initial_offset)
        class(ode_integrator), intent(inout) :: solver
        logical, intent(in) :: initial_offset
        type(ggl_container) :: model
        type(motion_parameters) :: params
        type(ode_callback_error) :: status
        real(real64) :: state(4), times(5), initial_g, initial_v, t, g, velocity
        real(real64), allocatable :: solution(:,:)
        integer :: i

        call configure(model)
        times = [0.0d0, 0.1d0, 0.2d0, 0.3d0, 0.4d0]
        state = [2.0d0, 0.75d0, 0.0d0, 0.0d0]
        if (initial_offset) state(1:2) = state(1:2) + [0.02d0, -0.03d0]
        initial_g = state(1)**2 - 4.0d0
        initial_v = 2.0d0*state(1)*state(2) - params%speed
        call model%initialize_multipliers(0.0d0, state, args=params, err=status)
        call require(status%error_flag == 0, "integration initialization")
        call solver%set_absolute_tolerance(1.0d-9)
        call solver%set_relative_tolerance(1.0d-9)
        call solver%set_maximum_step_size(0.01d0)
        call solver%clear_buffer()
        call solver%solve(model, times, state, args=params, err=status)
        call require(status%error_flag == 0 .and. solver%get_integration_successful(), "integration status")
        solution = solver%get_solution()
        call require(size(solution,1) == size(times), "integration output size")
        do i = 1, size(solution,1)
            t = solution(i,1)
            g = solution(i,2)**2 - 4.0d0 - params%speed*t - 0.5d0*params%acceleration*t*t
            velocity = 2.0d0*solution(i,2)*solution(i,3) - params%speed - params%acceleration*t
            call require(abs(g - initial_g*exp(-2.0d0*t)) < 2.0d-6, "position decay")
            call require(abs(velocity - initial_v*exp(-3.0d0*t)) < 2.0d-6, "velocity decay")
            if (.not.initial_offset) then
                call require(abs(solution(i,2) - sqrt(4.0d0 + 3.0d0*t + t*t)) < 2.0d-6, &
                    "accelerated position")
                call require(abs(solution(i,3) - (3.0d0+2.0d0*t)/(2.0d0*solution(i,2))) < 2.0d-6, &
                    "accelerated velocity")
            end if
        end do
    end subroutine
end module

program diffeq_ggl_motion_tests
    use ggl_motion_test_model
    use diffeq_errors, only : DIFFEQ_INVALID_INPUT_ERROR
    implicit none
    type(ggl_container) :: model
    type(motion_parameters) :: params
    type(ode_callback_error) :: status
    type(bdf) :: bdf_solver
    type(kennedy_carpenter_4) :: kc_solver
    real(real64) :: state(4), saved(4), rhs(4), t, qdot, g, velocity
    real(real64) :: dense_state(4), dense_rhs(4)
    logical :: valid
    integer :: bad
    character(32) :: command

    call configure(model)
    call get_command_argument(1, command)
    if (command == "omitted") then
        params%bad = 1
        state = [2.0d0, 0.75d0, 0.0d0, 0.0d0]
        call model%initialize_multipliers(0.0d0, state, args=params)
        stop 0
    end if
    t = 0.5d0
    state = [1.8d0, 0.7d0, 0.4d0, 0.2d0]
    qdot = state(2) + 2.0d0*state(1)*state(4)
    g = state(1)**2 - 4.0d0 - params%speed*t - 0.5d0*params%acceleration*t*t
    velocity = 2.0d0*state(1)*state(2) - params%speed - params%acceleration*t
    call model%compute_rhs(t, state, rhs, err=status, args=params)
    call require(status%error_flag == 0, "RHS status")
    call require(abs(rhs(1) - qdot) < 1.0d-12, "kinematic row")
    call require(abs(rhs(2) - (1.0d0 - 2.0d0*state(1)*state(3))) < 1.0d-12, "force row")
    call require(abs(rhs(3) - (2.0d0*state(1)*qdot - 4.0d0 + 2.0d0*g)) < 1.0d-12, "position row")
    call require(abs(rhs(4) - (2.0d0*qdot*state(2) + 2.0d0*state(1)*rhs(2) - &
        2.0d0 + 3.0d0*velocity)) < 1.0d-12, "velocity row")
    saved = state
    call model%initialize_multipliers(t, state, args=params, err=status)
    call require(status%error_flag == 0 .and. all(state(1:2) == saved(1:2)), "initialization")
    call model%compute_rhs(t, state, rhs, err=status, args=params)
    call require(status%error_flag == 0 .and. maxval(abs(rhs(3:4))) < 1.0d-12, "initialized rows")

    model%mass_matrix => dense_mass
    state = saved
    call model%initialize_multipliers(t, state, args=params, err=status)
    call require(status%error_flag == 0, "dense mass initialization")
    call model%compute_rhs(t, state, rhs, err=status, args=params)
    call require(status%error_flag == 0 .and. maxval(abs(rhs(3:4))) < 1.0d-12, "dense mass rows")
    dense_state = state
    dense_rhs = rhs
    nullify(model%mass_matrix)
    model%sparse_mass_matrix => sparse_mass
    state = saved
    call model%initialize_multipliers(t, state, args=params, err=status)
    call require(status%error_flag == 0 .and. maxval(abs(state-dense_state)) < 1.0d-10, &
        "sparse mass initialization")
    call model%compute_rhs(t, state, rhs, err=status, args=params)
    call require(status%error_flag == 0 .and. maxval(abs(rhs-dense_rhs)) < 1.0d-10, "sparse mass rows")
    nullify(model%sparse_mass_matrix)

    state = [sqrt(5.75d0), 4.0d0/(2.0d0*sqrt(5.75d0)), 0.0d0, 0.0d0]
    valid = model%validate_initial_conditions(t, state, 1.0d-12, args=params, err=status)
    call require(status%error_flag == 0 .and. valid, "moving consistency")
    state(2) = 0.0d0
    valid = model%validate_initial_conditions(t, state, 1.0d-12, args=params, err=status)
    call require(status%error_flag == 0 .and. .not.valid, "moving velocity inconsistency")

    do bad = 1, 2
        params%bad = bad
        saved = state
        call model%compute_rhs(t, state, rhs, err=status, args=params)
        call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, "nonfinite RHS")
        valid = model%validate_initial_conditions(t, state, 1.0d-12, args=params, err=status)
        call require(.not.valid .and. status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, "nonfinite validation")
        call model%initialize_multipliers(t, state, args=params, err=status)
        call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR .and. all(state == saved), &
            "nonfinite initialization preserves state")
    end do
    call bdf_solver%solve(model, [0.0d0, 0.1d0], state, args=params, err=status)
    call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, "nonfinite solver propagation")
    params%bad = 0
    t = ieee_value(0.0d0, ieee_quiet_nan)
    call model%compute_rhs(t, state, rhs, err=status, args=params)
    call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, "nonfinite time")
    valid = model%validate_initial_conditions(t, state, 1.0d-12, args=params, err=status)
    call require(.not.valid .and. status%error_flag == DIFFEQ_INVALID_INPUT_ERROR, "nonfinite validation time")
    saved = state
    call model%initialize_multipliers(t, state, args=params, err=status)
    call require(status%error_flag == DIFFEQ_INVALID_INPUT_ERROR .and. all(state == saved), &
        "nonfinite initialization time")
    t = 0.5d0
    nullify(model%constraint_time_derivatives)
    call model%compute_rhs(t, state, rhs, err=status, args=params)
    call require(status%error_flag == 0, "autonomous default status")
    call require(abs(rhs(3) - (2.0d0*state(1)*state(2) + 2.0d0* &
        (state(1)**2 - 5.75d0))) < 1.0d-12, "autonomous default position row")
    call integration_test(bdf_solver, .false.)
    call integration_test(bdf_solver, .true.)
    call integration_test(kc_solver, .false.)
    call integration_test(kc_solver, .true.)
end program
