! This file is part of diffeq.
! 
! diffeq is free software: you can redistribute it and/or modify
! it under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! diffeq is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with diffeq. If not, see <https://www.gnu.org/licenses/>.

module diffeq_test_bdf
    use iso_fortran_env
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use diffeq
    use fortran_test_helper
    use diffeq_models
    use linalg, only : csr_matrix, create_csr_matrix, diag_to_csr
    use linalg_errors, only : LA_NO_ERROR, LA_INVALID_INPUT_ERROR, LA_SINGULAR_MATRIX_ERROR, LA_MATRIX_FORMAT_ERROR, &
        LA_NOT_INITIALIZED_ERROR, LA_CONVERGENCE_ERROR
    use diffeq_sparse_workspace, only : sparse_solver_workspace
    implicit none

    type, extends(bdf) :: newton_test_integrator
        integer :: builds = 0, starts = 0, residuals = 0
        logical :: nonlinear = .false.
        logical :: first_singular = .false.
        logical :: spectrum = .false.
        logical :: rank_deficient = .false., record_history = .false.
        real(real64) :: start = 1.0d0
        real(real64) :: slope = 1.0d0
        real(real64) :: spectrum_decades = 8.0d0
        real(real64) :: history(20) = 0.0d0
        integer :: history_count = 0
    contains
        procedure :: build_linear_system => test_build_dense
        procedure :: build_sparse_linear_system => test_build_sparse
        procedure :: evaluate_corrector_rhs => test_corrector_rhs
    end type

contains
function test_multistep_newton_schemes() result(rst)
    logical :: rst, converged
    type(newton_test_integrator) :: integrator
    type(ode_container) :: model
    type(ode_callback_error) :: status
    real(real64) :: y(1), y2(2)
    integer :: scheme, storage

    rst = integrator%get_linear_solver_scheme() == DIFFEQ_MODIFIED_NEWTON_SOLVE
    do storage = 1, 2
        if (storage == 2) model%sparse_jacobian => bdf_stiff_sparse_jacobian
        do scheme = DIFFEQ_FULL_NEWTON_SOLVE, DIFFEQ_MODIFIED_NEWTON_SOLVE
            call integrator%set_linear_solver_scheme(scheme)
            rst = rst .and. integrator%get_linear_solver_scheme() == scheme
            integrator%nonlinear = .false.
            integrator%first_singular = .false.
            integrator%builds = 0
            integrator%residuals = 0
            call integrator%set_newton_step_limit(12)
            call integrator%set_newton_tolerance(1.0d-8)
            call integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y, converged, err=status)
            if (status%error_flag /= 0) error stop status%error_flag
            rst = rst .and. converged .and. abs(y(1) - 2.0d0) < 1.0d-12
            if (scheme == DIFFEQ_FULL_NEWTON_SOLVE) then
                rst = rst .and. integrator%builds == 2
            else
                rst = rst .and. integrator%builds == 1 .and. integrator%residuals > 0
            end if
        end do
        ! A growing residual triggers a fresh matrix in modified Newton.
        integrator%nonlinear = .true.
        integrator%start = 0.5d0
        integrator%builds = 0
        call integrator%set_linear_solver_scheme(DIFFEQ_MODIFIED_NEWTON_SOLVE)
        call integrator%set_newton_step_limit(20)
        call integrator%correct(model, 1.0d0, 0.0d0, [0.5d0], y, converged, err=status)
        if (status%error_flag /= 0) error stop status%error_flag
        rst = rst .and. converged .and. abs(y(1) - sqrt(2.0d0)) < 1.0d-7
        rst = rst .and. integrator%builds > 1
        ! Modified Newton exhausts five iterations; full Newton restarts at 1.
        integrator%start = 1.0d0
        integrator%builds = 0
        integrator%starts = 0
        call integrator%reset_newton_matrix()
        call integrator%set_newton_step_limit(5)
        call integrator%set_newton_tolerance(1.0d-6)
        call integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y, converged, err=status)
        if (status%error_flag /= 0) error stop status%error_flag
        rst = rst .and. converged .and. abs(y(1) - sqrt(2.0d0)) < 1.0d-7
        rst = rst .and. integrator%starts == 2
    end do

    model%sparse_jacobian => bdf_stiff_sparse_jacobian
    integrator%nonlinear = .false.
    integrator%first_singular = .false.
    integrator%slope = 1.0d0
    integrator%builds = 0
    call integrator%set_linear_solver_scheme(DIFFEQ_MODIFIED_NEWTON_SOLVE)
    call integrator%reset_newton_matrix()
    call integrator%set_newton_step_limit(12)
    call integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. integrator%builds == 1
    call integrator%correct(model, 1.0d0, 1.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. integrator%builds == 1
    call integrator%set_sparse_parallel_work(0)
    rst = rst .and. integrator%get_sparse_parallel_work() == 0
    call integrator%correct(model, 1.0d0, 2.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - 2.0d0) < 1.0d-12 .and. integrator%builds == 2
    call integrator%set_sparse_parallel_work(0)
    call integrator%correct(model, 1.0d0, 3.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. integrator%builds == 2
    call integrator%set_sparse_ilu_drop_tolerance(0.02d0)
    call integrator%set_sparse_gmres_tolerance(1.0d-4)
    rst = rst .and. integrator%get_sparse_ilu_drop_tolerance() == 0.02d0
    rst = rst .and. integrator%get_sparse_gmres_tolerance() == 1.0d-4
    call integrator%correct(model, 1.0d0, 4.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - 2.0d0) < 1.0d-12 .and. integrator%builds == 3
    call integrator%set_sparse_gmres_tolerance(1.0d-3)
    call integrator%correct(model, 1.0d0, 5.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. integrator%builds == 3

    ! A singular initial QR forces dense Broyden to restart with modified Newton.
    nullify(model%sparse_jacobian)
    integrator%nonlinear = .false.
    integrator%first_singular = .true.
    integrator%builds = 0
    integrator%starts = 0
    call integrator%set_linear_solver_scheme(DIFFEQ_QUASI_NEWTON_SOLVE)
    call integrator%set_newton_step_limit(12)
    call integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - 2.0d0) < 1.0d-12 .and. integrator%starts == 2
    integrator%nonlinear = .true.
    integrator%builds = 0
    integrator%starts = 0
    call integrator%set_newton_step_limit(5)
    call integrator%set_newton_tolerance(1.0d-6)
    call integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - sqrt(2.0d0)) < 1.0d-7 .and. integrator%starts == 3
    integrator%first_singular = .false.
    integrator%nonlinear = .true.
    integrator%builds = 0
    call integrator%set_newton_step_limit(12)
    call integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - sqrt(2.0d0)) < 1.0d-7 .and. integrator%builds == 1
    integrator%builds = 0
    call integrator%correct(model, 1.0d0, 1.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - sqrt(2.0d0)) < 1.0d-7 .and. integrator%builds == 0
    call integrator%reset_newton_matrix()
    call integrator%correct(model, 1.0d0, 2.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. integrator%builds == 1

    ! A stale, very large matrix must not make a tiny step look converged.
    call integrator%reset_newton_matrix()
    integrator%nonlinear = .false.
    integrator%slope = 1.0d12
    integrator%builds = 0
    call integrator%set_newton_tolerance(1.0d-8)
    call integrator%correct(model, 1.0d0, 0.0d0, [0.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. integrator%builds == 1
    integrator%slope = 1.0d0
    call integrator%correct(model, 1.0d0, 1.0d0, [0.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - 2.0d0) < 1.0d-8 .and. integrator%builds == 2
    integrator%nonlinear = .true.
    integrator%builds = 0
    call integrator%correct(model, 1.0d0, 2.0d0, [1.0d0, 1.2d0], y2, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. maxval(abs(y2 - sqrt(2.0d0))) < 1.0d-7 .and. integrator%builds == 1
    call integrator%correct(model, 1.0d0, 3.0d0, [1.0d0], y, converged, err=status)
    if (status%error_flag /= 0) error stop status%error_flag
    rst = rst .and. converged .and. abs(y(1) - sqrt(2.0d0)) < 1.0d-7 .and. integrator%builds == 2
    call integrator%set_linear_solver_scheme(-1)
    rst = rst .and. integrator%get_linear_solver_scheme() == DIFFEQ_MODIFIED_NEWTON_SOLVE
    if (.not.rst) print *, "TEST FAILED: test_multistep_newton_schemes"
end function

function test_bdf_dense_optimizations() result(rst)
    logical :: rst, converged
    type(newton_test_integrator) :: integrator
    type(ode_container) :: model
    type(ode_callback_error) :: status
    real(real64) :: y(1), y2(2), third, fourth
    integer :: scheme, step
    real(real64), parameter :: steps(3) = [1.0d0, 1.25d0, 1.5d0]
    integer, parameter :: expected_builds(3) = [1, 1, 2]

    rst = .true.
    call integrator%set_linear_solver_scheme(DIFFEQ_MODIFIED_NEWTON_SOLVE)
    do step = 1, size(steps)
        call integrator%correct(model, steps(step), real(step,real64), [1.0d0], y, converged, err=status)
        rst = rst .and. status%error_flag == 0 .and. converged
        rst = rst .and. abs(y(1) - 2.0d0) < 1.0d-12 .and. integrator%builds == expected_builds(step)
    end do

    do scheme = DIFFEQ_FULL_NEWTON_SOLVE, DIFFEQ_MODIFIED_NEWTON_SOLVE, 2
        call integrator%set_linear_solver_scheme(scheme)
        call integrator%reset_newton_matrix()
        integrator%spectrum = .true.
        integrator%spectrum_decades = 12.0d0
        call integrator%correct(model, 1.0d0, 0.0d0, [0.0d0, 0.0d0], y2, converged, err=status)
        rst = rst .and. status%error_flag == 0 .and. converged .and. maxval(abs(y2 - 2.0d0)) < 1.0d-7

        call integrator%reset_newton_matrix()
        integrator%spectrum_decades = 20.0d0
        call integrator%correct(model, 1.0d0, 0.0d0, [2.0d0, 0.0d0], y2, converged, err=status)
        rst = rst .and. status%error_flag == 0 .and. converged .and. maxval(abs(y2 - 2.0d0)) < 1.0d-7

        call integrator%reset_newton_matrix()
        integrator%spectrum = .false.
        integrator%rank_deficient = .true.
        call integrator%correct(model, 1.0d0, 0.0d0, [0.0d0, 5.0d0], y2, converged, err=status)
        rst = rst .and. status%error_flag == 0 .and. converged
        rst = rst .and. maxval(abs(y2 - [2.0d0, 5.0d0])) < 1.0d-12
        integrator%rank_deficient = .false.
    end do

    call integrator%set_linear_solver_scheme(DIFFEQ_QUASI_NEWTON_SOLVE)
    call integrator%reset_newton_matrix()
    integrator%nonlinear = .true.
    integrator%record_history = .true.
    call integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y, converged, err=status)
    third = 1.4d0 + (2.0d0 - 1.4d0**2) / 2.9d0
    fourth = third + (2.0d0 - third**2) / 2.9d0
    rst = rst .and. status%error_flag == 0 .and. converged .and. abs(y(1) - sqrt(2.0d0)) < 1.0d-7
    rst = rst .and. integrator%history_count >= 5
    rst = rst .and. abs(integrator%history(4) - third) < 1.0d-12
    rst = rst .and. abs(integrator%history(5) - fourth) < 1.0d-12

    if (.not.rst) print *, "TEST FAILED: test_bdf_dense_optimizations"
end function

function test_bdf_newton_integrations() result(rst)
    logical :: rst
    type(bdf) :: integrator
    type(ode_container) :: model
    real(real64), allocatable :: solution(:,:)
    integer :: scheme, storage

    rst = .true.
    rst = rst .and. integrator%get_sparse_solver() == DIFFEQ_SPARSE_GMRES_ILUT
    rst = rst .and. integrator%get_sparse_ilu_drop_tolerance() == 0.01d0
    rst = rst .and. integrator%get_sparse_gmres_tolerance() == 1.0d-8
    model%fcn => newton_test_decay
    model%jacobian => newton_test_decay_jacobian
    call integrator%set_absolute_tolerance(1.0d-9)
    call integrator%set_relative_tolerance(1.0d-9)
    do storage = 1, 2
        if (storage == 2) then
            model%sparse_jacobian => newton_test_decay_sparse_jacobian
        end if
        do scheme = DIFFEQ_FULL_NEWTON_SOLVE, DIFFEQ_MODIFIED_NEWTON_SOLVE
            call integrator%set_linear_solver_scheme(scheme)
            call integrator%clear_buffer()
            call integrator%solve(model, [0.0d0, 0.25d0, 0.5d0, 1.0d0], [1.0d0])
            rst = rst .and. integrator%get_integration_successful()
            solution = integrator%get_solution()
            if (size(solution,1) /= 4 .or. size(solution,2) /= 2) then
                rst = .false.
            else
                rst = rst .and. maxval(abs(solution(:,2) - exp(-2.0d0*solution(:,1)))) < 2.0d-6
            end if
        end do
    end do
    ! A state-dependent mass must be reevaluated even when factors are reused.
    model%fcn => newton_test_mass_rhs
    model%jacobian => newton_test_mass_jacobian
    model%mass_matrix => newton_test_mass
    nullify(model%sparse_jacobian)
    call model%set_is_mass_matrix_dependent(.true.)
    do storage = 1, 2
        if (storage == 2) then
            model%sparse_jacobian => newton_test_mass_sparse_jacobian
            model%sparse_mass_matrix => newton_test_sparse_mass
        end if
        do scheme = DIFFEQ_FULL_NEWTON_SOLVE, DIFFEQ_MODIFIED_NEWTON_SOLVE
            call integrator%set_linear_solver_scheme(scheme)
            call integrator%clear_buffer()
            call integrator%solve(model, [0.0d0, 0.25d0, 0.5d0, 1.0d0], [1.0d0])
            rst = rst .and. integrator%get_integration_successful()
            solution = integrator%get_solution()
            if (size(solution,1) /= 4 .or. size(solution,2) /= 2) then
                rst = .false.
            else if (any(solution(:,2) <= 0.0d0)) then
                rst = .false.
            else
                rst = rst .and. maxval(abs(solution(:,2) + log(solution(:,2)) + solution(:,1) - 1.0d0)) < 2.0d-6
            end if
        end do
    end do
    call integrator%set_sparse_preconditioner_reuse(.true.)
    call integrator%set_sparse_adaptive_gmres(.true.)
    call integrator%set_sparse_solver(DIFFEQ_SPARSE_GMRES_AMG)
    call integrator%set_linear_solver_scheme(DIFFEQ_MODIFIED_NEWTON_SOLVE)
    call integrator%clear_buffer()
    call integrator%solve(model, [0.0d0, 0.25d0, 0.5d0, 1.0d0], [1.0d0])
    solution = integrator%get_solution()
    if (size(solution,1) /= 4 .or. size(solution,2) /= 2) then
        rst = .false.
    else if (any(solution(:,2) <= 0.0d0)) then
        rst = .false.
    else
        rst = rst .and. integrator%get_integration_successful()
        rst = rst .and. maxval(abs(solution(:,2) + log(solution(:,2)) + solution(:,1) - 1.0d0)) < 2.0d-6
    end if
    call integrator%set_sparse_solver(DIFFEQ_SPARSE_DIRECT)
    call integrator%clear_buffer()
    call integrator%solve(model, [0.0d0, 0.25d0, 0.5d0, 1.0d0], [1.0d0])
    solution = integrator%get_solution()
    rst = rst .and. integrator%get_integration_successful()
    rst = rst .and. size(solution,1) == 4
    if (size(solution,1) == 4) &
        rst = rst .and. maxval(abs(solution(:,2) + log(solution(:,2)) + solution(:,1) - 1.0d0)) < 2.0d-6
    if (.not.rst) print *, "TEST FAILED: test_bdf_newton_integrations"
end function

subroutine newton_test_decay(x, y, dydx, args)
    real(real64), intent(in) :: x, y(:)
    real(real64), intent(out) :: dydx(:)
    class(*), intent(in), optional :: args
    dydx = -2.0d0*y
end subroutine

subroutine newton_test_decay_jacobian(x, y, jac, args)
    real(real64), intent(in) :: x, y(:)
    real(real64), intent(out) :: jac(:,:)
    class(*), intent(in), optional :: args
    jac = -2.0d0
end subroutine

subroutine newton_test_decay_sparse_jacobian(x, y, jac, args)
    real(real64), intent(in) :: x, y(:)
    type(csr_matrix), intent(out) :: jac
    class(*), intent(in), optional :: args
    jac = diag_to_csr([-2.0d0])
end subroutine

subroutine newton_test_mass_rhs(x, y, dydx, args)
    real(real64), intent(in) :: x, y(:)
    real(real64), intent(out) :: dydx(:)
    class(*), intent(in), optional :: args
    dydx = -y
end subroutine

subroutine newton_test_mass_jacobian(x, y, jac, args)
    real(real64), intent(in) :: x, y(:)
    real(real64), intent(out) :: jac(:,:)
    class(*), intent(in), optional :: args
    jac = -1.0d0
end subroutine

subroutine newton_test_mass_sparse_jacobian(x, y, jac, args)
    real(real64), intent(in) :: x, y(:)
    type(csr_matrix), intent(out) :: jac
    class(*), intent(in), optional :: args
    jac = diag_to_csr([-1.0d0])
end subroutine

subroutine newton_test_mass(x, y, mass, args)
    real(real64), intent(in) :: x, y(:)
    real(real64), intent(out) :: mass(:,:)
    class(*), intent(in), optional :: args
    mass(1,1) = 1.0d0 + y(1)
end subroutine

subroutine newton_test_sparse_mass(x, y, mass, args)
    real(real64), intent(in) :: x, y(:)
    type(csr_matrix), intent(out) :: mass
    class(*), intent(in), optional :: args
    mass = diag_to_csr([1.0d0 + y(1)])
end subroutine

subroutine test_corrector_rhs(this, sys, h, x, y, b, args, err)
    class(newton_test_integrator), intent(inout) :: this
    class(ode_container), intent(inout) :: sys
    real(real64), intent(in) :: h, x, y(:)
    real(real64), intent(out) :: b(:)
    class(*), intent(in), optional, target :: args
    type(ode_callback_error), intent(out) :: err
    this%residuals = this%residuals + 1
    if (this%record_history .and. this%history_count < size(this%history)) then
        this%history_count = this%history_count + 1
        this%history(this%history_count) = y(1)
    end if
    if (this%rank_deficient) then
        b = 0.0d0
        b(1) = 2.0d0 - y(1)
    else if (this%spectrum) then
        block
            integer :: i
            do i = 1, size(y)
                b(i) = 10.0d0**(this%spectrum_decades * real(i-1,real64) / &
                    real(max(1,size(y)-1),real64)) * (2.0d0-y(i))
            end do
        end block
    else if (this%nonlinear) then
        b = 2.0d0 - y*y
    else
        b = 2.0d0 - this%slope*y
    end if
end subroutine

subroutine test_build_dense(this, sys, h, x, y, A, b, args, err)
    class(newton_test_integrator), intent(inout) :: this
    class(ode_container), intent(inout) :: sys
    real(real64), intent(in) :: h, x, y(:)
    real(real64), intent(out) :: A(:,:), b(:)
    class(*), intent(in), optional, target :: args
    type(ode_callback_error), intent(out) :: err
    this%builds = this%builds + 1
    if (y(1) == this%start) this%starts = this%starts + 1
    A = 0.0d0
    block
        integer :: i
        do i = 1, size(y)
            if (this%rank_deficient) then
                if (i == 1) A(i,i) = 1.0d0
            else if (this%spectrum) then
                A(i,i) = 10.0d0**(this%spectrum_decades * real(i-1,real64) / real(max(1,size(y)-1),real64))
            else if (this%nonlinear) then
                A(i,i) = 2.0d0*y(i)
            else
                A(i,i) = this%slope
            end if
        end do
    end block
    if (this%first_singular .and. this%builds == 1) A(1,1) = 0.0d0
    call this%evaluate_corrector_rhs(sys, h, x, y, b, args = args, err = err)
end subroutine

subroutine test_build_sparse(this, sys, h, x, y, A, b, args, err)
    class(newton_test_integrator), intent(inout) :: this
    class(ode_container), intent(inout) :: sys
    real(real64), intent(in) :: h, x, y(:)
    type(csr_matrix), intent(out) :: A
    real(real64), intent(out) :: b(:)
    class(*), intent(in), optional, target :: args
    type(ode_callback_error), intent(out) :: err
    real(real64) :: dense(size(y),size(y))
    integer :: i
    call test_build_dense(this, sys, h, x, y, dense, b, args = args, err = err)
    if (err%error_flag /= 0) return
    A = diag_to_csr([(dense(i,i), i = 1, size(y))])
end subroutine

function test_sparse_solver_workspace() result(rst)
    logical :: rst
    type(sparse_solver_workspace) :: work
    type(csr_matrix) :: matrix
    real(real64) :: rhs3(3), x3(3), rhs2(2), x2(2), rhs6(6), x6(6), concurrent_x(3,8), large_values(5)
    integer :: flag, i, concurrent_flags(8), concurrent_work(8), loose_work, tight_work

    rst = .true.
    call check(work%get_solver() == DIFFEQ_SPARSE_GMRES_ILUT, "default ILUT solver")
    matrix = create_csr_matrix(2, 2, [1,2], [2,1], [1.0d0, 1.0d0])
    call work%factor(matrix, flag)
    call check(flag == LA_SINGULAR_MATRIX_ERROR, "ILUT reports zero pivot on nonsingular matrix")
    call work%set_solver(DIFFEQ_SPARSE_DIRECT)
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "direct pivots on zero diagonal")
    call work%solve_prepared([3.0d0, 2.0d0], x2, flag)
    call check(flag == LA_NO_ERROR .and. maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "pivoted direct solve")
    matrix = create_csr_matrix(2, 2, [1,1,2], [1,2,2], [4.0d0, 1.0d0, 2.0d0])
    rhs2 = [11.0d0, 6.0d0]
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "direct factor")
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag == LA_NO_ERROR .and. maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "direct solve")
    matrix%values(1) = 8.0d0
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag /= LA_NO_ERROR, "direct rejects changed matrix")
    call work%factor(matrix, flag)
    rhs2 = [19.0d0, 6.0d0]
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NO_ERROR .and. maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "direct refactor")
    matrix = diag_to_csr([1.0d0, 0.0d0])
    call work%factor(matrix, flag)
    call check(flag == LA_SINGULAR_MATRIX_ERROR, "direct singular factor")
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NOT_INITIALIZED_ERROR, "failed direct factor invalidates solve")
    call work%set_solver(DIFFEQ_SPARSE_GMRES_AMG)
    matrix = diag_to_csr([2.0d0, 4.0d0])
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "AMG factor")
    call work%solve_prepared([4.0d0, 12.0d0], x2, flag)
    call check(flag == LA_NO_ERROR .and. maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "AMG solve")
    matrix = diag_to_csr([2.0d0, -4.0d0])
    call work%factor(matrix, flag)
    call check(flag /= LA_NO_ERROR, "AMG rejects invalid diagonal")
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NOT_INITIALIZED_ERROR, "failed AMG setup invalidates solve")
    call work%set_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    matrix = create_csr_matrix(3, 3, [1,1,2,2,2,3,3], [1,2,1,2,3,2,3], &
        [4.0d0, 1.0d0, 1.0d0, 5.0d0, 1.0d0, 1.0d0, 6.0d0])
    rhs3 = [6.0d0, 14.0d0, 20.0d0]
    do i = 1, 3
        call work%factor(matrix, flag)
        call check(flag == LA_NO_ERROR, "repeated factor")
        call work%solve(matrix, rhs3, x3, flag)
        call check(flag == LA_NO_ERROR, "repeated solve status")
        call check(maxval(abs(x3 - [1.0d0, 2.0d0, 3.0d0])) < 1.0d-10, "repeated solve solution")
    end do
    !$omp parallel do default(shared) private(i) num_threads(4)
    do i = 1, 8
        call work%solve_prepared(real(i,real64)*rhs3, concurrent_x(:,i), concurrent_flags(i), concurrent_work(i))
    end do
    !$omp end parallel do
    do i = 1, 8
        call check(concurrent_flags(i) == LA_NO_ERROR, "concurrent solve status")
        call check(concurrent_work(i) > 0, "concurrent solve work")
        call check(maxval(abs(concurrent_x(:,i) - real(i,real64)*[1.0d0,2.0d0,3.0d0])) < 1.0d-9, &
            "concurrent solve solution")
    end do
    matrix = diag_to_csr([1.0d0, 1.0d0, 1.0d0])
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "tolerance test factor")
    matrix = diag_to_csr([1.0d0, 2.0d0, 3.0d0])
    call work%prepare_matrix(matrix, flag)
    call check(flag == LA_NO_ERROR, "tolerance test prepare")
    rhs3 = 1.0d0
    call work%solve_prepared(rhs3, x3, flag, loose_work, 0.5d0)
    call check(flag == LA_NO_ERROR .and. loose_work > 0, "loose tolerance status and work")
    call check(norm2(rhs3 - [1.0d0, 2.0d0, 3.0d0]*x3) <= 0.5d0*norm2(rhs3), "loose tolerance residual")
    call work%solve_prepared(rhs3, x3, flag, tight_work)
    call check(flag == LA_NO_ERROR .and. tight_work > loose_work, "tight tolerance status and work")
    call work%solve_prepared(rhs3, x3, flag, loose_work, 0.0d0)
    call check(flag == LA_INVALID_INPUT_ERROR .and. loose_work == 0, "zero tolerance")
    call work%solve_prepared(rhs3, x3, flag, loose_work, ieee_value(0.0d0, ieee_quiet_nan))
    call check(flag == LA_INVALID_INPUT_ERROR .and. loose_work == 0, "NaN tolerance")
    rhs3 = 0.0d0
    call work%solve(matrix, rhs3, x3, flag)
    call check(flag == LA_NO_ERROR .and. all(x3 == 0.0d0), "zero right-hand side")
    matrix = diag_to_csr([2.0d0, 4.0d0])
    rhs2 = [4.0d0, 12.0d0]
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "resized factor")
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "resized solve status")
    call check(maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "resized solve solution")
    matrix = diag_to_csr([4.0d0, 8.0d0])
    rhs2 = [8.0d0, 24.0d0]
    call work%prepare_matrix(matrix, flag)
    call check(flag == LA_NO_ERROR, "updated matrix prepare")
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "updated prepared solve status")
    call check(maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "updated prepared solve solution")
    matrix = diag_to_csr([8.0d0, 2.0d0])
    rhs2 = [16.0d0, 6.0d0]
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "changed matrix solve status")
    call check(maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "changed matrix solve solution")
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "cached matrix solve status")
    call check(maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "cached matrix solve solution")
    matrix%values = [4.0d0, 2.0d0]
    rhs2 = [8.0d0, 6.0d0]
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "mutated values solve status")
    call check(maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "mutated values solve solution")
    matrix = create_csr_matrix(2, 2, [1,1,2], [1,2,2], [4.0d0, 1.0d0, 2.0d0])
    rhs2 = [11.0d0, 6.0d0]
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "changed sparsity solve status")
    call check(maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "changed sparsity solve solution")
    matrix%column_indices(1) = 3
    call work%solve(matrix, rhs2, x2, flag)
    call check(flag == LA_MATRIX_FORMAT_ERROR, "invalid column")
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NOT_INITIALIZED_ERROR, "invalid column invalidates operator")
    matrix = diag_to_csr([0.0d0, 2.0d0])
    call work%prepare_matrix(matrix, flag)
    call check(flag == LA_NO_ERROR, "singular operator prepare")
    rhs2 = [1.0d0, 2.0d0]
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_CONVERGENCE_ERROR, "singular operator solve")
    matrix = diag_to_csr([4.0d0, 2.0d0])
    call work%prepare_matrix(matrix, flag)
    call check(flag == LA_NO_ERROR, "recovery prepare")
    rhs2 = [8.0d0, 6.0d0]
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "recovery solve status")
    call check(maxval(abs(x2 - [2.0d0, 3.0d0])) < 1.0d-10, "recovery solve solution")
    matrix = create_csr_matrix(6, 6, &
        [1,1,1,2,2,2,3,3,3,4,4,4,5,5,5,6,6,6], &
        [1,2,6,1,2,3,2,3,4,3,4,5,4,5,6,1,5,6], &
        [4.0d0,-1.0d0,-1.0d0,-1.0d0,4.0d0,-1.0d0, &
         -1.0d0,4.0d0,-1.0d0,-1.0d0,4.0d0,-1.0d0, &
         -1.0d0,4.0d0,-1.0d0,-1.0d0,-1.0d0,4.0d0])
    rhs6 = [-4.0d0, 4.0d0, 6.0d0, 8.0d0, 10.0d0, 18.0d0]
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "six-row factor")
    call work%solve(matrix, rhs6, x6, flag)
    call check(flag == LA_NO_ERROR, "six-row solve status")
    call check(maxval(abs(x6 - [1.0d0,2.0d0,3.0d0,4.0d0,5.0d0,6.0d0])) < 1.0d-7, "six-row solution")
    matrix = diag_to_csr([1.0d0, 0.0d0])
    call work%factor(matrix, flag)
    call check(flag == LA_SINGULAR_MATRIX_ERROR, "singular factor")
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NOT_INITIALIZED_ERROR, "singular factor invalidates operator")
    matrix = diag_to_csr([1.0d0, 1.0d0])
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "large right-hand side factor")
    large_values = [0.99d0 * sqrt(huge(1.0d0) / 2.0d0), 1.01d0 * sqrt(huge(1.0d0) / 2.0d0), &
        scale(1.0d0, 1021), 0.75d0 * huge(1.0d0), huge(1.0d0)]
    do i = 1, size(large_values)
        rhs2 = [large_values(i), -0.5d0 * large_values(i)]
        call work%solve_prepared(rhs2, x2, flag)
        call check(flag == LA_NO_ERROR .and. all(ieee_is_finite(x2)), "scaled right-hand side status")
        call check(all(abs(0.5d0 * x2 - 0.5d0 * rhs2) <= &
            (0.5d0 * large_values(i)) * work%get_gmres_tolerance()), "scaled right-hand side solution")
    end do
    rhs2 = huge(1.0d0)
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NO_ERROR, "large right-hand side status")
    call check(all(ieee_is_finite(x2)), "large right-hand side output is finite")
    call check(all(abs(0.5d0 * x2 - 0.5d0 * rhs2) <= &
        (0.5d0 * huge(1.0d0)) * work%get_gmres_tolerance()), &
        "large right-hand side solution")
    rhs2 = [huge(1.0d0), -0.5d0 * huge(1.0d0)]
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_NO_ERROR .and. all(ieee_is_finite(x2)), "mixed large right-hand side status")
    call check(all(abs(0.5d0 * x2 - 0.5d0 * rhs2) <= &
        (0.5d0 * huge(1.0d0)) * work%get_gmres_tolerance()), &
        "mixed large right-hand side solution")
    matrix = diag_to_csr([0.5d0, 0.5d0])
    call work%factor(matrix, flag)
    call check(flag == LA_NO_ERROR, "overflowing solution factor")
    call work%solve_prepared(rhs2, x2, flag)
    call check(flag == LA_CONVERGENCE_ERROR, "overflowing solution status")
    matrix = create_csr_matrix(2, 2, [1,1,2], [1,2,2], [1.0d0, 1.0d0, 1.0d0])
    matrix%column_indices(2) = matrix%column_indices(1)
    call work%factor(matrix, flag)
    call check(flag == LA_MATRIX_FORMAT_ERROR, "duplicate column")
    if (.not.rst) print *, "TEST FAILED: test_sparse_solver_workspace"
contains
    subroutine check(condition, description)
        logical, intent(in) :: condition
        character(*), intent(in) :: description
        if (.not.condition) then
            print *, "test_sparse_solver_workspace: ", description
            rst = .false.
        end if
    end subroutine
end function

function test_sparse_newton_reuse() result(rst)
    logical :: rst, converged
    type(newton_test_integrator) :: integrator, adaptive_integrator, health_integrator
    type(ode_container) :: model
    type(ode_callback_error) :: status
    type(ode_results) :: results
    type(sparse_solver_workspace) :: workspace
    type(csr_matrix) :: matrix
    real(real64) :: y(80), y1(1), diagonal(80), direction(80)
    integer :: i, flag, applications

    rst = .not.integrator%get_sparse_preconditioner_reuse() .and. .not.integrator%get_sparse_adaptive_gmres()
    call workspace%set_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    call integrator%set_sparse_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    call health_integrator%set_sparse_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    call adaptive_integrator%set_sparse_solver(DIFFEQ_SPARSE_GMRES_ILUT)
    model%sparse_jacobian => bdf_stiff_sparse_jacobian
    diagonal = [(10.0d0**(8.0d0*real(i-1,real64)/79.0d0), i=1,80)]
    matrix = diag_to_csr(spread(1.0d0, 1, 80))
    call workspace%factor(matrix, flag)
    rst = rst .and. flag == LA_NO_ERROR
    matrix = diag_to_csr(diagonal)
    call workspace%prepare_matrix(matrix, flag)
    rst = rst .and. flag == LA_NO_ERROR
    call workspace%solve_prepared(2.0d0*diagonal, direction, flag)
    rst = rst .and. flag == LA_CONVERGENCE_ERROR
    call integrator%set_sparse_preconditioner_reuse(.true.)
    call integrator%set_jacobian_max_reuse(0)
    call integrator%correct(model, 1.0d0, 0.0d0, spread(0.0d0, 1, 80), y, converged, err=status)
    results = integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. maxval(abs(y - 2.0d0)) < 1.0d-8 .and. results%statistics%matrix_factorizations == 1

    call integrator%set_sparse_preconditioner_reuse(.true.)
    integrator%slope = 2.0d0
    call integrator%correct(model, 1.0d0, 1.0d0, spread(0.0d0, 1, 80), y, converged, err=status)
    results = integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. maxval(abs(y - 1.0d0)) < 1.0d-8 .and. results%statistics%matrix_factorizations == 1

    integrator%spectrum = .true.
    call integrator%correct(model, 1.0d0, 2.0d0, spread(0.0d0, 1, 80), y, converged, err=status)
    results = integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. maxval(abs(y - 2.0d0)) < 1.0d-7 .and. results%statistics%matrix_factorizations == 2

    integrator%spectrum = .false.
    integrator%slope = 1.0d0
    call integrator%correct(model, 1.0d0, 3.0d0, [0.0d0], y1, converged, err=status)
    results = integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. abs(y1(1) - 2.0d0) < 1.0d-8 .and. results%statistics%matrix_factorizations == 3
    call integrator%set_sparse_ilu_drop_tolerance(0.02d0)
    call integrator%correct(model, 1.0d0, 4.0d0, [0.0d0], y1, converged, err=status)
    results = integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. results%statistics%matrix_factorizations == 4
    call integrator%reset_newton_matrix()
    call integrator%correct(model, 1.0d0, 5.0d0, [0.0d0], y1, converged, err=status)
    results = integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. results%statistics%matrix_factorizations == 5
    call integrator%set_sparse_preconditioner_reuse(.false.)
    call integrator%correct(model, 1.0d0, 6.0d0, [0.0d0], y1, converged, err=status)
    results = integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. results%statistics%matrix_factorizations == 6

    diagonal = [(10.0d0**(3.0d0*real(i-1,real64)/79.0d0), i=1,80)]
    matrix = diag_to_csr(spread(1.0d0, 1, 80))
    call workspace%factor(matrix, flag)
    rst = rst .and. flag == LA_NO_ERROR
    matrix = diag_to_csr(diagonal)
    call workspace%prepare_matrix(matrix, flag)
    rst = rst .and. flag == LA_NO_ERROR
    call workspace%solve_prepared(2.0d0*diagonal, direction, flag, applications)
    rst = rst .and. flag == LA_NO_ERROR .and. applications > 12
    call health_integrator%set_sparse_preconditioner_reuse(.true.)
    call health_integrator%set_jacobian_max_reuse(0)
    call health_integrator%correct(model, 1.0d0, 0.0d0, spread(0.0d0, 1, 80), y, converged, err=status)
    rst = rst .and. status%error_flag == 0 .and. converged
    health_integrator%spectrum = .true.
    health_integrator%spectrum_decades = 3.0d0
    call health_integrator%correct(model, 1.0d0, 1.0d0, spread(0.0d0, 1, 80), y, converged, err=status)
    results = health_integrator%get_ode_results()
    rst = rst .and. status%error_flag == 0 .and. converged
    rst = rst .and. maxval(abs(y - 2.0d0)) < 1.0d-7 .and. results%statistics%matrix_factorizations == 2

    adaptive_integrator%nonlinear = .true.
    adaptive_integrator%start = 1.0d0
    call adaptive_integrator%set_sparse_adaptive_gmres(.true.)
    call adaptive_integrator%set_newton_step_limit(5)
    call adaptive_integrator%set_newton_tolerance(1.0d-6)
    call adaptive_integrator%correct(model, 1.0d0, 0.0d0, [1.0d0], y1, converged, err=status)
    rst = rst .and. adaptive_integrator%get_sparse_adaptive_gmres()
    rst = rst .and. status%error_flag == 0 .and. converged .and. adaptive_integrator%starts == 2
    rst = rst .and. abs(y1(1) - sqrt(2.0d0)) < 1.0d-7
    if (.not.rst) print *, "TEST FAILED: test_sparse_newton_reuse"
end function

function test_bdf_nonlinear_reaction() result(rst)
    logical :: rst
    type(bdf) :: integrator
    type(ode_container) :: model
    integer, parameter :: point_count = 301
    real(real64), dimension(point_count) :: grid, expected
    real(real64), allocatable, dimension(:,:) :: solution
    integer :: index

    rst = .true.
    model%fcn => nonlinear_reaction_ode
    do index = 1, point_count
        grid(index) = (real(index - 1, real64) / real(point_count - 1, real64))**2
    end do
    call integrator%set_absolute_tolerance([1.0d-10, 1.0d-12, 1.0d-10])
    call integrator%set_relative_tolerance(1.0d-9)
    call integrator%set_step_limit(100000)
    call integrator%solve(model, grid, [1.0d-3, 9.99d-1, 1.0d0])
    solution = integrator%get_solution()
    if (.not.all(shape(solution) == [point_count, 4])) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_nonlinear_reaction shape"
        return
    end if
    expected = 1.0d0 / (1.0d0 + 999.0d0 * exp(-1000.0d0 * grid))
    if (.not.all(ieee_is_finite(solution)) .or. &
        .not.assert(grid, solution(:,1), 1.0d-12) .or. &
        .not.assert(expected, solution(:,2), 5.0d-7) .or. &
        .not.assert(1.0d0 - expected, solution(:,3), 5.0d-7) .or. &
        .not.assert(exp(-grid), solution(:,4), 5.0d-7) .or. &
        maxval(abs(solution(:,2) + solution(:,3) - 1.0d0)) > 1.0d-8 .or. &
        any(solution(:,2:) < -1.0d-8)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_nonlinear_reaction accuracy or invariants"
    end if
end function

subroutine nonlinear_reaction_ode(x, y, dydx, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:) :: dydx
    class(*), intent(in), optional :: args

    dydx(1) = 1000.0d0 * y(1) * y(2)
    dydx(2) = -dydx(1)
    dydx(3) = -y(3)
end subroutine

function test_bdf_robustness() result(rst)
    logical :: rst
    type(bdf) :: integrator

    rst = check_multistep_robustness(integrator, "BDF")
end function

function check_multistep_robustness(integrator, name) result(rst)
    class(ode_integrator), intent(inout) :: integrator
    character(len=*), intent(in) :: name
    logical :: rst
    type(ode_container) :: model
    integer, parameter :: point_count = 2501
    real(real64), dimension(point_count) :: grid, expected_position, expected_velocity
    real(real64), dimension(2) :: initial
    real(real64), allocatable, dimension(:,:) :: solution
    real(real64) :: start, finish
    integer :: index, direction, count

    rst = .true.
    model%fcn => test_2dof_1
    call integrator%set_absolute_tolerance(1.0d-10)
    call integrator%set_relative_tolerance(1.0d-10)
    call integrator%set_step_limit(100000)
    do direction = 1, 2
        start = 0.0d0
        finish = 20.0d0
        if (direction == 2) then
            start = 20.0d0
            finish = 0.0d0
        end if
        do index = 1, point_count
            grid(index) = start + (finish - start) * &
                (real(index - 1, real64) / real(point_count - 1, real64))**2
        end do
        call test_2dof_state_solution_1(start, initial)
        call integrator%clear_buffer()
        call integrator%set_allow_overshoot(direction == 1)
        call integrator%solve(model, grid, initial)
        solution = integrator%get_solution()
        if (.not.all(shape(solution) == [point_count, 3])) then
            rst = .false.
            print "(A)", "TEST FAILED: " // name // " long-run shape"
            return
        end if
        expected_position = test_2dof_solution_1(grid)
        expected_velocity = 0.5d0 * cos(20.0d0 * grid) - 20.0d0 * sin(20.0d0 * grid)
        if (.not.all(ieee_is_finite(solution)) .or. &
            .not.assert(grid, solution(:,1), 1.0d-12) .or. &
            .not.assert(expected_position, solution(:,2), 2.0d-6) .or. &
            .not.assert(expected_velocity, solution(:,3), 4.0d-5)) then
            rst = .false.
            print "(A,I0)", "TEST FAILED: " // name // " long-run direction ", direction
        end if
    end do

    call integrator%clear_buffer()
    model%fcn => robustness_decay_ode
    call integrator%set_absolute_tolerance([1.0d-2, 1.0d-18])
    call integrator%set_relative_tolerance(1.0d-9)
    call integrator%solve(model, [0.0d0, 0.1d0, 0.3d0, 1.0d0, 2.0d0], [1.0d8, 1.0d-8])
    solution = integrator%get_solution()
    if (.not.all(shape(solution) == [5, 3])) then
        rst = .false.
        print "(A)", "TEST FAILED: " // name // " mixed-scale shape"
        return
    end if
    if (.not.all(ieee_is_finite(solution)) .or. &
        .not.assert(exp(-solution(:,1)), solution(:,2) / 1.0d8, 2.0d-7) .or. &
        .not.assert(exp(-solution(:,1)), solution(:,3) / 1.0d-8, 2.0d-7)) then
        rst = .false.
        print "(A)", "TEST FAILED: " // name // " mixed-scale accuracy"
    end if

    call integrator%clear_buffer()
    call integrator%set_absolute_tolerance(1.0d-9)
    call integrator%set_relative_tolerance(1.0d-9)
    call integrator%solve(model, [0.0d0, 0.1d0, 1.0d0], [0.0d0, 0.0d0, 0.0d0])
    solution = integrator%get_solution()
    if (.not.all(shape(solution) == [3, 4])) then
        rst = .false.
        print "(A)", "TEST FAILED: " // name // " equilibrium shape"
        return
    end if
    if (.not.all(ieee_is_finite(solution)) .or. any(solution(:,2:) /= 0.0d0)) then
        rst = .false.
        print "(A)", "TEST FAILED: " // name // " equilibrium"
    end if

    call integrator%clear_buffer()
    call integrator%set_maximum_step_size(5.0d-4)
    call integrator%solve(model, [0.0d0, 1.0d0], [1.0d0])
    solution = integrator%get_solution()
    count = size(solution, 1)
    if (count <= 1000 .or. size(solution, 2) /= 2) then
        rst = .false.
        print "(A)", "TEST FAILED: " // name // " accepted-step buffer growth"
        return
    end if
    if (.not.all(ieee_is_finite(solution)) .or. &
        any(solution(2:,1) <= solution(:count - 1,1)) .or. &
        maxval(solution(2:,1) - solution(:count - 1,1)) > 5.0d-4 * (1.0d0 + 1.0d-10) .or. &
        abs(solution(1,1)) > 1.0d-12 .or. abs(solution(count,1) - 1.0d0) > 1.0d-12 .or. &
        .not.assert(exp(-solution(:,1)), solution(:,2), 2.0d-7)) then
        rst = .false.
        print "(A)", "TEST FAILED: " // name // " accepted-step accuracy or limits"
    end if
end function

subroutine robustness_decay_ode(x, y, dydx, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:) :: dydx
    class(*), intent(in), optional :: args
    dydx = -y
end subroutine

function test_bdf_stiff_relaxation() result(rst)
    logical :: rst
    type(bdf) :: integrator
    type(ode_container) :: model
    integer, parameter :: point_count = 251
    real(real64), dimension(point_count) :: grid, expected
    real(real64), dimension(3) :: rates
    real(real64), allocatable, dimension(:,:) :: solution
    real(real64) :: rate
    integer :: index, trial

    rst = .true.
    model%fcn => stiff_relaxation_ode
    rates = [1.0d1, 1.0d3, 1.0d5]
    do index = 1, point_count
        grid(index) = (real(index - 1, real64) / real(point_count - 1, real64))**2
    end do
    call integrator%set_absolute_tolerance(1.0d-9)
    call integrator%set_relative_tolerance(1.0d-9)
    call integrator%set_step_limit(100000)
    do trial = 1, size(rates)
        rate = rates(trial)
        call integrator%clear_buffer()
        call integrator%solve(model, grid, [2.0d0], args=rate)
        solution = integrator%get_solution()
        if (.not.all(shape(solution) == [point_count, 2])) then
            rst = .false.
            print "(A)", "TEST FAILED: test_bdf_stiff_relaxation shape"
            return
        end if
        expected = cos(grid) + exp(-rate * grid)
        if (.not.all(ieee_is_finite(solution)) .or. &
            .not.assert(grid, solution(:,1), 1.0d-12) .or. &
            .not.assert(expected, solution(:,2), 5.0d-7)) then
            rst = .false.
            print "(A,ES12.4)", "TEST FAILED: test_bdf_stiff_relaxation rate ", rate
        end if
    end do
end function

subroutine stiff_relaxation_ode(x, y, dydx, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:) :: dydx
    class(*), intent(in), optional :: args

    select type (args)
    type is (real(real64))
        dydx(1) = -args * (y(1) - cos(x)) - sin(x)
    class default
        error stop "Missing relaxation rate"
    end select
end subroutine

! ------------------------------------------------------------------------------
function test_bdf_reverse() result(rst)
    logical :: rst
    type(bdf) :: integrator
    type(ode_container) :: mdl
    real(real64), allocatable :: sol(:,:)

    mdl%fcn => test_1dof_1
    call integrator%set_absolute_tolerance(1.0d-10)
    call integrator%set_relative_tolerance(1.0d-10)
    call integrator%solve(mdl, [1.0d0, 0.0d0], &
        [test_1dof_solution_1(1.0d0)])
    sol = integrator%get_solution()
    rst = abs(sol(size(sol,1),1)) < 1.0d-12 .and. &
        abs(sol(size(sol,1),2) - 2.0d0) < 1.0d-7
end function

! ------------------------------------------------------------------------------
function test_bdf_state_tolerances() result(rst)
    logical :: rst
    type(bdf) :: integrator
    type(ode_container) :: mdl
    real(real64) :: err
    real(real64), allocatable :: sol(:,:), ans(:)

    call integrator%set_absolute_tolerance([1.0d0, 2.0d0])
    call integrator%set_relative_tolerance([1.0d-1, 2.0d-1])
    err = integrator%compute_error_norm([1.0d1, 2.0d1], &
        [1.0d1, 2.0d1], [2.0d0, 6.0d0])
    rst = abs(err - 1.0d0) < epsilon(1.0d0)

    mdl%fcn => test_2dof_1
    call integrator%set_absolute_tolerance([1.0d-10, 1.0d-11])
    call integrator%set_relative_tolerance([1.0d-11, 1.0d-10])
    call integrator%solve(mdl, [0.0d0, 1.0d0], [1.0d0, 0.5d0])
    sol = integrator%get_solution()
    ans = test_2dof_solution_1(sol(:,1))
    rst = rst .and. assert(ans, sol(:,2), 1.0d-5)
end function

! ------------------------------------------------------------------------------
function test_bdf_1() result(rst)
    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-5

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    real(real64), allocatable :: sol(:,:), ans(:)

    ! Initialization
    rst = .true.
    mdl%fcn => test_1dof_1
    call integrator%set_absolute_tolerance(1.0d-10)
    call integrator%set_relative_tolerance(1.0d-10)

    ! Perform the integration
    call integrator%solve(mdl, [0.0d0, 1.0d0], [2.0d0])
    sol = integrator%get_solution()

    ! Compute the actual solution
    ans = test_1dof_solution_1(sol(:,1))

    ! Test
    if (.not.assert(ans, sol(:,2), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_1 -1"
    end if
end function

! ------------------------------------------------------------------------------
function test_bdf_2() result(rst)
    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-5

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    real(real64), allocatable :: sol(:,:), ans(:)

    ! Initialization
    rst = .true.
    mdl%fcn => test_2dof_1
    call integrator%set_absolute_tolerance(1.0d-10)
    call integrator%set_relative_tolerance(1.0d-10)

    ! Perform the integration
    call integrator%solve(mdl, [0.0d0, 1.0d0], [1.0d0, 0.5d0])
    sol = integrator%get_solution()

    ! Compute the actual solution
    ans = test_2dof_solution_1(sol(:,1))

    ! Test
    if (.not.assert(ans, sol(:,2), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_2 -1"
    end if
end function

! ------------------------------------------------------------------------------
function test_bdf_dense() result(rst)
    ! Tests the dense output capability by requesting the solution at a set of
    ! points that bear no relationship to the steps the solver actually takes.

    ! Arguments
    logical :: rst

    ! Parameters
    integer, parameter :: npts = 1000
    real(real64), parameter :: h = 1.0d-3
    real(real64), parameter :: tol = 1.0d-5

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    integer :: i
    real(real64) :: x(npts)
    real(real64), allocatable :: sol(:,:), ans(:)

    ! Initialization
    rst = .true.
    mdl%fcn => test_2dof_1
    call integrator%set_absolute_tolerance(1.0d-10)
    call integrator%set_relative_tolerance(1.0d-10)
    x = (/ (i * h, i = 0, npts - 1) /)

    ! Compute the solution
    call integrator%solve(mdl, x, [1.0d0, 0.5d0])
    sol = integrator%get_solution()

    ! The solution must be returned at precisely the requested points
    if (size(sol, 1) /= npts) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_dense -1"
        return
    end if
    if (.not.assert(x, sol(:,1), 1.0d-12)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_dense -2"
    end if

    ! Compute the actual solution
    ans = test_2dof_solution_1(sol(:,1))

    ! Test
    if (.not.assert(ans, sol(:,2), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_dense -3"
    end if
end function

! ------------------------------------------------------------------------------
function test_bdf_all_steps() result(rst)
    ! Tests that supplying only the end points of the integration range causes
    ! every successful step to be returned.

    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-5

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    integer :: i, n
    real(real64), allocatable :: sol(:,:), ans(:)

    ! Initialization
    rst = .true.
    mdl%fcn => test_1dof_1
    call integrator%set_absolute_tolerance(1.0d-8)
    call integrator%set_relative_tolerance(1.0d-8)

    ! Perform the integration
    call integrator%solve(mdl, [0.0d0, 1.0d0], [2.0d0])
    sol = integrator%get_solution()
    n = size(sol, 1)

    ! More than just the end points must be reported
    if (n <= 2) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_all_steps -1"
        return
    end if

    ! The steps must advance monotonically and span the requested range
    do i = 2, n
        if (sol(i,1) <= sol(i-1,1)) then
            rst = .false.
            print "(A)", "TEST FAILED: test_bdf_all_steps -2"
            return
        end if
    end do
    if (abs(sol(1,1)) > 1.0d-12 .or. abs(sol(n,1) - 1.0d0) > 1.0d-12) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_all_steps -3"
    end if

    ! Every reported step must be accurate
    ans = test_1dof_solution_1(sol(:,1))
    if (.not.assert(ans, sol(:,2), tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_all_steps -4"
    end if
end function

! ------------------------------------------------------------------------------
function test_bdf_mass_matrix() result(rst)
    ! Tests a system carrying a nonsingular mass matrix against the equivalent
    ! system written in explicit form.

    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-6

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    real(real64), allocatable :: sol(:,:)
    integer :: n

    ! Initialization
    rst = .true.
    mdl%fcn => bdf_mass_ode
    mdl%mass_matrix => bdf_mass_matrix
    call mdl%set_is_mass_matrix_dependent(.false.)
    call integrator%set_absolute_tolerance(1.0d-10)
    call integrator%set_relative_tolerance(1.0d-10)

    ! Compute the solution
    call integrator%solve(mdl, [0.0d0, 1.0d0], [1.0d0, 1.0d0])
    sol = integrator%get_solution()
    n = size(sol, 1)

    ! M * y' = g(y) with M = diag(2,3) reduces to y' = [-y1, -2*y2]
    if (abs(sol(n,2) - exp(-1.0d0)) > tol .or. &
        abs(sol(n,3) - exp(-2.0d0)) > tol) &
    then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_mass_matrix -1"
    end if
end function

! ------------------------------------------------------------------------------
subroutine bdf_mass_matrix(x, y, m, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:,:) :: m
    class(*), intent(in), optional :: args

    m(1,1) = 2.0d0
    m(1,2) = 0.0d0
    m(2,1) = 0.0d0
    m(2,2) = 3.0d0
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_mass_ode(x, y, dydx, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:) :: dydx
    class(*), intent(in), optional :: args

    ! M * y' = g(y), with M = diag(2,3) and g(y) = [-2*y1, -6*y2]
    dydx(1) = -2.0d0 * y(1)
    dydx(2) = -6.0d0 * y(2)
end subroutine

! ------------------------------------------------------------------------------
function test_bdf_sparse_matches_dense() result(rst)
    ! Tests the sparse Newton path against the dense path on a stiff linear
    ! system.  Both integrations share the same tolerances, so their final
    ! states must agree to within the tolerance.

    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-6

    ! Local Variables
    type(bdf) :: dense_integrator, sparse_integrator
    type(ode_container) :: dense_mdl, sparse_mdl
    real(real64), allocatable :: dense_sol(:,:), sparse_sol(:,:)
    integer :: n

    ! Initialization
    rst = .true.
    dense_mdl%fcn => bdf_stiff_linear
    dense_mdl%jacobian => bdf_stiff_jacobian
    sparse_mdl%fcn => bdf_stiff_linear
    sparse_mdl%sparse_jacobian => bdf_stiff_sparse_jacobian
    call dense_integrator%set_absolute_tolerance(1.0d-10)
    call dense_integrator%set_relative_tolerance(1.0d-10)
    call sparse_integrator%set_absolute_tolerance(1.0d-10)
    call sparse_integrator%set_relative_tolerance(1.0d-10)

    ! Compute the solutions
    call dense_integrator%solve(dense_mdl, [0.0d0, 1.0d0], &
        [1.0d0, 1.0d0, 1.0d0])
    call sparse_integrator%solve(sparse_mdl, [0.0d0, 1.0d0], &
        [1.0d0, 1.0d0, 1.0d0])
    dense_sol = dense_integrator%get_solution()
    sparse_sol = sparse_integrator%get_solution()
    n = size(sparse_sol, 1)

    ! The sparse and dense final states must agree
    if (any(abs(sparse_sol(n,2:4) - dense_sol(size(dense_sol,1),2:4)) > tol)) &
    then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_sparse_matches_dense -1"
    end if
    ! Reuse one solver while switching the Newton representation in both directions.
    call dense_integrator%solve(sparse_mdl, [0.0d0, 1.0d0], [1.0d0, 1.0d0, 1.0d0])
    sparse_sol = dense_integrator%get_solution()
    if (any(abs(sparse_sol(size(sparse_sol,1),2:4) - dense_sol(size(dense_sol,1),2:4)) > tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_sparse_matches_dense - dense to sparse reuse"
    end if
    call dense_integrator%solve(dense_mdl, [0.0d0, 1.0d0], [1.0d0, 1.0d0, 1.0d0])
    sparse_sol = dense_integrator%get_solution()
    if (any(abs(sparse_sol(size(sparse_sol,1),2:4) - dense_sol(size(dense_sol,1),2:4)) > tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_sparse_matches_dense - sparse to dense reuse"
    end if
end function

! ------------------------------------------------------------------------------
subroutine bdf_stiff_linear(x, y, dydx, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:) :: dydx
    class(*), intent(in), optional :: args

    dydx(1) = -1000.0d0 * y(1) + y(2)
    dydx(2) = y(1) - 2.0d0 * y(2) + y(3)
    dydx(3) = y(2) - 3.0d0 * y(3)
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_stiff_jacobian(x, y, jac, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    real(real64), intent(out), dimension(:,:) :: jac
    class(*), intent(in), optional :: args

    jac = 0.0d0
    jac(1,1) = -1000.0d0
    jac(1,2) = 1.0d0
    jac(2,1) = 1.0d0
    jac(2,2) = -2.0d0
    jac(2,3) = 1.0d0
    jac(3,2) = 1.0d0
    jac(3,3) = -3.0d0
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_stiff_sparse_jacobian(x, y, jac, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    type(csr_matrix), intent(out) :: jac
    class(*), intent(in), optional :: args

    jac = create_csr_matrix(3, 3, [1, 1, 2, 2, 2, 3, 3], &
        [1, 2, 1, 2, 3, 2, 3], &
        [-1000.0d0, 1.0d0, 1.0d0, -2.0d0, 1.0d0, 1.0d0, -3.0d0])
end subroutine

! ------------------------------------------------------------------------------
function test_bdf_sparse_mass_matrix() result(rst)
    ! Tests a sparse mass matrix, supplied together with a sparse Jacobian, on
    ! the same problem as test_bdf_mass_matrix.

    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-6

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    real(real64), allocatable :: sol(:,:)
    integer :: n

    ! Initialization
    rst = .true.
    mdl%fcn => bdf_mass_ode
    mdl%sparse_mass_matrix => bdf_sparse_mass_matrix
    mdl%sparse_jacobian => bdf_sparse_mass_jacobian
    call mdl%set_is_mass_matrix_dependent(.false.)
    call integrator%set_absolute_tolerance(1.0d-10)
    call integrator%set_relative_tolerance(1.0d-10)

    ! Compute the solution
    call integrator%solve(mdl, [0.0d0, 1.0d0], [1.0d0, 1.0d0])
    sol = integrator%get_solution()
    n = size(sol, 1)

    ! M * y' = g(y) with M = diag(2,3) reduces to y' = [-y1, -2*y2]
    if (abs(sol(n,2) - exp(-1.0d0)) > tol .or. &
        abs(sol(n,3) - exp(-2.0d0)) > tol) &
    then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_sparse_mass_matrix -1"
    end if
end function

! ------------------------------------------------------------------------------
subroutine bdf_sparse_mass_matrix(x, y, m, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    type(csr_matrix), intent(out) :: m
    class(*), intent(in), optional :: args

    m = diag_to_csr([2.0d0, 3.0d0])
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_sparse_mass_jacobian(x, y, jac, args)
    real(real64), intent(in) :: x
    real(real64), intent(in), dimension(:) :: y
    type(csr_matrix), intent(out) :: jac
    class(*), intent(in), optional :: args

    jac = diag_to_csr([-2.0d0, -6.0d0])
end subroutine

! ------------------------------------------------------------------------------
function test_bdf_singular_mass_matrix() result(rst)
    ! Tests an index-1 DAE.  The Cartesian pendulum carries a mass matrix whose
    ! final row is identically zero, so the corresponding equation enforces
    ! the twice-differentiated radius constraint.  A correct solution keeps
    ! the bob on the circle of radius L.

    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: length = 1.5d0
    real(real64), parameter :: tol = 1.0d-6

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    type(cartesian_pendulum_properties) :: args
    real(real64), allocatable :: sol(:,:)
    integer :: i, n, scheme
    real(real64) :: r, scheme_tol, max_constraint

    ! Initialization
    rst = .true.
    args%length = length
    args%mass = 2.0d0
    mdl%fcn => cartesian_pendulum
    mdl%mass_matrix => cartesian_pendulum_mass_matrix
    call mdl%set_is_mass_matrix_dependent(.false.)
    call integrator%set_absolute_tolerance(1.0d-9)
    call integrator%set_relative_tolerance(1.0d-9)
    ! Keep nonlinear error below the integration error to limit constraint drift.
    call integrator%set_newton_tolerance(1.0d-12)

    do scheme = DIFFEQ_FULL_NEWTON_SOLVE, DIFFEQ_MODIFIED_NEWTON_SOLVE
        call integrator%set_linear_solver_scheme(scheme)
        scheme_tol = tol
        ! The pre-optimization quasi-Newton path also accumulates larger DAE constraint error.
        if (scheme == DIFFEQ_QUASI_NEWTON_SOLVE) scheme_tol = 2.0d-5
        call integrator%clear_buffer()
        call integrator%solve(mdl, [0.0d0, 1.0d0], &
            [length, 0.0d0, 0.0d0, 0.0d0, 0.0d0], args=args)
        sol = integrator%get_solution()
        n = size(sol, 1)
        if (.not.integrator%get_integration_successful() .or. n < 2 .or. .not.all(ieee_is_finite(sol))) then
            rst = .false.
            print "(A,I0,A,I0)", "TEST FAILED: test_bdf_singular_mass_matrix -1, scheme ", scheme, ", points ", n
            return
        end if

        max_constraint = 0.0d0
        do i = 1, n
            r = sol(i,2)**2 + sol(i,4)**2 - length**2
            max_constraint = max(max_constraint, abs(r))
        end do
        if (max_constraint > scheme_tol) then
            rst = .false.
            print "(A,I0,A,ES12.4)", "TEST FAILED: test_bdf_singular_mass_matrix, scheme ", scheme, &
                ", constraint ", max_constraint
        end if
        if (abs(sol(n,4)) < 1.0d-3) then
            rst = .false.
            print "(A)", "TEST FAILED: test_bdf_singular_mass_matrix -2"
        end if
    end do
end function

! ------------------------------------------------------------------------------
function test_bdf_singular_mass_matrix_dense() result(rst)
    ! Tests dense output for an index-1 DAE.  Interpolated points must satisfy
    ! the algebraic constraint just as the accepted steps do.

    ! Arguments
    logical :: rst

    ! Parameters
    integer, parameter :: npts = 200
    real(real64), parameter :: length = 1.5d0
    real(real64), parameter :: tol = 1.0d-5

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    type(cartesian_pendulum_properties) :: args
    real(real64), allocatable :: sol(:,:)
    integer :: i
    real(real64) :: dt, t(npts), r

    ! Initialization
    rst = .true.
    args%length = length
    args%mass = 2.0d0
    mdl%fcn => cartesian_pendulum
    mdl%mass_matrix => cartesian_pendulum_mass_matrix
    call mdl%set_is_mass_matrix_dependent(.false.)
    call integrator%set_absolute_tolerance(1.0d-9)
    call integrator%set_relative_tolerance(1.0d-9)
    dt = 1.0d0 / (npts - 1.0d0)
    t = (/ (i * dt, i = 0, npts - 1) /)

    ! Compute the solution
    call integrator%solve(mdl, t, &
        [length, 0.0d0, 0.0d0, 0.0d0, 0.0d0], args=args)
    sol = integrator%get_solution()

    ! The solution must be returned at the requested points
    if (size(sol, 1) /= npts) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_singular_mass_matrix_dense -1"
        return
    end if

    ! The constraint must hold at every interpolated point
    do i = 1, npts
        r = sol(i,2)**2 + sol(i,4)**2 - length**2
        if (abs(r) > tol) then
            rst = .false.
            print "(A)", "TEST FAILED: test_bdf_singular_mass_matrix_dense -2"
            return
        end if
    end do
end function

! ------------------------------------------------------------------------------
function test_bdf_with_args() result(rst)
    ! Tests that user-defined arguments reach the model.

    ! Arguments
    logical :: rst

    ! Parameters
    real(real64), parameter :: tol = 1.0d-6

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl, refmdl
    real(real64) :: mu
    real(real64), allocatable :: sol(:,:), ref(:,:)
    integer :: i
    real(real64) :: x(100)

    ! Initialization
    rst = .true.
    mu = 5.0d0
    x = (/ (i * 1.0d-1, i = 0, 99) /)
    mdl%fcn => vanderpol_args
    refmdl%fcn => vanderpol
    call integrator%set_absolute_tolerance(1.0d-8)
    call integrator%set_relative_tolerance(1.0d-8)

    ! Solve with the parameter supplied through args
    call integrator%solve(mdl, x, [2.0d0, 0.0d0], args=mu)
    sol = integrator%get_solution()

    ! Solve the equivalent model carrying the parameter internally
    call integrator%clear_buffer()
    call integrator%solve(refmdl, x, [2.0d0, 0.0d0])
    ref = integrator%get_solution()

    ! Test
    if (.not.assert(sol, ref, tol)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_with_args -1"
    end if
end function

! ------------------------------------------------------------------------------
function test_bdf_order_range() result(rst)
    ! Tests that the order remains within the range the method supports and
    ! that the order limit may be constrained by the caller.

    ! Arguments
    logical :: rst

    ! Local Variables
    type(bdf) :: integrator
    type(ode_container) :: mdl
    real(real64), allocatable :: sol(:,:), ans(:)

    ! Initialization
    rst = .true.
    mdl%fcn => test_1dof_1

    ! The method must report its documented order limit
    if (integrator%get_maximum_supported_order() /= 5) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_order_range -1"
    end if

    ! A request beyond that limit must be clamped
    call integrator%set_maximum_order(9)
    if (integrator%get_maximum_order() /= 5) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_order_range -2"
    end if

    ! Restricting the order must still produce a usable solution
    call integrator%set_maximum_order(2)
    call integrator%set_absolute_tolerance(1.0d-8)
    call integrator%set_relative_tolerance(1.0d-8)
    call integrator%solve(mdl, [0.0d0, 1.0d0], [2.0d0])
    sol = integrator%get_solution()

    if (integrator%get_order() > 2) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_order_range -3"
    end if

    ans = test_1dof_solution_1(sol(:,1))
    if (.not.assert(ans, sol(:,2), 1.0d-4)) then
        rst = .false.
        print "(A)", "TEST FAILED: test_bdf_order_range -4"
    end if
end function

! ------------------------------------------------------------------------------
end module
