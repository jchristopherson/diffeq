program rosenbrock_order_benchmark
    use diffeq
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none

    type(rosenbrock), allocatable :: solver
    type(ode_container) :: model
    type(ode_callback_error) :: status
    real(real64) :: h, t, y(1), f(1), yn(1), fn(1), yerr(1), stages(1,6)
    real(real64) :: error, previous_error, observed_order
    integer :: refinement, i, steps

    ! y' = y^2, y(0) = 1 has y(0.5) = 2.
    model%fcn => rhs
    model%jacobian => jacobian
    print "(A)", "Steps   Final error       Observed order"
    previous_error = 0.0d0
    do refinement = 0, 2
        allocate(solver)
        steps = 20 * 2**refinement
        h = 0.5d0 / steps
        t = 0.0d0
        y = 1.0d0
        f = 1.0d0
        do i = 1, steps
            call solver%pre_step_action(.true., model, h, t, y, f, err=status)
            if (status%error_flag /= 0) error stop "Matrix preparation failed"
            call solver%attempt_step(model, h, t, y, f, yn, fn, yerr, stages, err=status)
            if (status%error_flag /= 0) error stop "Step failed"
            t = t + h
            y = yn
            f = fn
        end do
        error = abs(y(1) - 2.0d0)
        if (.not.ieee_is_finite(error) .or. error <= 0.0d0) error stop "Invalid convergence error"
        if (refinement == 0) then
            print "(I5,ES16.7)", steps, error
        else
            observed_order = log(previous_error / error) / log(2.0d0)
            print "(I5,ES16.7,F10.4)", steps, error, observed_order
            if (observed_order < 3.3d0) error stop "Observed order is too low"
        end if
        previous_error = error
        deallocate(solver)
    end do

contains
    subroutine rhs(x, state, derivative, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: derivative(:)
        class(*), intent(in), optional :: args
        derivative = state**2
    end subroutine

    subroutine jacobian(x, state, matrix, args)
        real(real64), intent(in) :: x, state(:)
        real(real64), intent(out) :: matrix(:,:)
        class(*), intent(in), optional :: args
        matrix(1,1) = 2.0d0 * state(1)
    end subroutine
end program
