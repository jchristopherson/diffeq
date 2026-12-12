! This file is part of diffeq.
!
! Copyright (c) 2023-2026 Jason Christopherson
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.

module diffeq_bdf
    !! Implicit BDF solvers.
    !!
    !! Backward differentiation formulae replace the derivative in
    !! \[
    !! M(x,y) y' = f(x,y)
    !! \]
    !! with the derivative, evaluated at \(x_{n+1}\), of the polynomial that
    !! interpolates the new solution point together with the \(k\) points
    !! preceding it.  The resulting formula
    !! \[
    !! M(x_{n+1},y_{n+1}) \sum_{j=0}^{k} c_j y_{n+1-j} = f(x_{n+1},y_{n+1})
    !! \]
    !! is implicit in \(y_{n+1}\) and is solved by Newton iteration.  Because
    !! the coefficients are derived from the actual spacing of the stored
    !! points, a change of step size is handled exactly rather than by
    !! interpolating the history onto a uniform grid.
    use iso_fortran_env
    use diffeq_base
    use diffeq_errors
    use diffeq_multistep
    use linalg
    implicit none
    private
    public :: bdf

    integer, parameter :: bdf_order_limit = 5
        ! BDF formulae are only zero-stable through order six, and the sixth
        ! order formula has so small a region of stability as to be of little
        ! practical use.  The order is therefore capped at five.

    type, extends(newton_multistep_integrator) :: bdf
        !! A variable step-size, variable order (1-5) BDF integrator for stiff
        !! systems and index-1 differential-algebraic equations.
        !!
        !! The iteration matrix formed for the Newton corrector is
        !! \[
        !! A = \frac{\alpha_0}{h_n} M - J, \qquad
        !! J = \frac{\partial f}{\partial y},
        !! \]
        !! which is assembled and factored rather than requiring \(M\) to be
        !! inverted.  A singular mass matrix is therefore permitted: rows of
        !! \(M\) that are identically zero impose algebraic constraints, and
        !! the problem becomes a differential-algebraic equation.  So long as
        !! that system is of index one, \(A\) remains nonsingular and the
        !! solver proceeds normally.
        !!
        !! The method restarts at first order, so it does not require a
        !! consistent initial derivative.  Initial conditions that satisfy the
        !! algebraic constraints are still recommended, as the first step must
        !! otherwise absorb the inconsistency.
        real(real64), private :: m_c0 = 0.0d0
            ! The leading BDF coefficient, alpha_0 / h, for the current step.
        real(real64), private, allocatable, dimension(:) :: m_histTerm
            ! The contribution of the stored solution history to the formula.
        real(real64), private, allocatable, dimension(:,:) :: m_denseJac
            ! The dense Jacobian matrix.  The sparse Jacobian is held by the
            ! parent type.
        real(real64), private, allocatable, dimension(:,:) :: m_mass
            ! The mass matrix.
        real(real64), private, allocatable, dimension(:) :: m_ydot
            ! The BDF approximation of the derivative at x + h.
        logical, private :: m_massComputed = .false.
            ! True if the mass matrix has been computed for this step.
        type(csr_matrix), private :: m_smass
            ! The sparse mass matrix.
        real(real64), private :: m_nodes(bdf_order_limit+1), m_coefficients(bdf_order_limit+1)
            !! Step nodes and BDF coefficients, bounded by the maximum order.
        real(real64), private :: m_historyNodes(bdf_order_limit+1)
            !! Independent-variable nodes for the predictor polynomial.
        real(real64), private, allocatable, dimension(:,:) :: m_historyValues
        real(real64), private, allocatable, dimension(:,:) :: m_historyDifferences
            !! Predictor history and divided-difference scratch, resized with the system.
        real(real64), private, allocatable, dimension(:) :: m_bdfRhs
            !! Storage for the right-hand-side vector.
    contains
        procedure, public :: predictor => bdf_predictor
            !! Evaluates the predictor and forms the coefficients of the step.
        procedure, public :: build_linear_system => bdf_build_linear_system
            !! Builds the linearized system for the implicit corrector.
        procedure, public :: build_sparse_linear_system => bdf_build_sparse_linear_system
            !! Builds the sparse linearized system for the implicit corrector.
        procedure, public :: evaluate_corrector_rhs => bdf_evaluate_corrector_rhs
            !! Evaluates the negative BDF residual without evaluating a Jacobian.
        procedure, public :: prepare_for_solve => bdf_prepare_for_solve
        procedure, public :: get_maximum_supported_order => bdf_max_order
            !! Gets the highest order the method is permitted to use.
        procedure, public :: get_error_constant => bdf_error_constant
            !! Gets the error constant for the requested order.
        procedure, public :: get_truncation_constant => bdf_error_constant
            !! Gets the truncation error constant for the requested order.
        procedure, private :: initialize_workspace => bdf_init_workspace
            !! Allocates the internal workspace arrays.
        procedure, private :: initialize_sparse_workspace => bdf_init_sparse_workspace
            !! Allocates the internal workspace arrays for a sparse solve.
    end type

contains
! ------------------------------------------------------------------------------
pure function bdf_max_order(this) result(rst)
    !! Gets the highest order this integrator is permitted to use.
    class(bdf), intent(in) :: this
        !! The bdf object.
    integer :: rst
        !! The order limit.
    rst = bdf_order_limit
end function

! ------------------------------------------------------------------------------
pure function bdf_error_constant(this, k) result(rst)
    !! Gets the constant relating the difference between the corrected and
    !! predicted solutions to the local truncation error of the formula.
    !!
    !! The predictor of order \(k\) and the corrector of order \(k\) differ by
    !! a quantity proportional to the leading error term of the formula, and
    !! for a BDF method that constant of proportionality is \(1/(k+1)\).
    !!
    !! For a BDF method the predictor is precisely the extrapolation of the
    !! solution history, so that same constant also relates the \((k+1)\)-th
    !! difference of the solution to the truncation error.  One routine
    !! therefore serves as both the error and the truncation constant.
    class(bdf), intent(in) :: this
        !! The bdf object.
    integer, intent(in) :: k
        !! The order of interest.
    real(real64) :: rst
        !! The error constant.
    rst = 1.0d0 / (k + 1.0d0)
end function

! ------------------------------------------------------------------------------
subroutine bdf_init_workspace(this, n)
    !! Allocates the internal workspace arrays.
    class(bdf), intent(inout) :: this
        !! The bdf object.
    integer, intent(in) :: n
        !! The number of equations being integrated.

    ! Process
    call this%initialize_sparse_workspace(n)
    if (allocated(this%m_denseJac)) then
        if (size(this%m_denseJac, 1) == n) return
        deallocate(this%m_denseJac, this%m_mass)
    end if
    allocate( &
        this%m_denseJac(n, n), &
        this%m_mass(n, n) &
    )
    this%m_massComputed = .false.
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_init_sparse_workspace(this, n)
    !! Allocates the internal workspace arrays for a sparse solve.
    class(bdf), intent(inout) :: this
        !! The bdf object.
    integer, intent(in) :: n
        !! The number of equations being integrated.

    ! Process
    if (allocated(this%m_ydot)) then
        if (size(this%m_ydot) /= n) deallocate(this%m_ydot, this%m_histTerm)
    end if
    if (.not.allocated(this%m_ydot)) then
        allocate(this%m_ydot(n), this%m_histTerm(n))
        this%m_massComputed = .false.
    end if
    if (allocated(this%m_bdfRhs)) then
        if (size(this%m_bdfRhs) /= n) deallocate(this%m_bdfRhs)
    end if
    if (.not.allocated(this%m_bdfRhs)) allocate(this%m_bdfRhs(n))
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_prepare_for_solve(this)
    !! Starts an integration with no cached mass matrix or Broyden factors.
    class(bdf), intent(inout) :: this

    this%m_massComputed = .false.
    call this%reset_newton_matrix()
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_predictor(this, sys, h, x, y, f, yn, fn, args, err)
    !! Evaluates the predictor and forms the coefficients for the step.
    !!
    !! The prediction is the extrapolation to \(x + h\) of the polynomial
    !! passing through the stored solution history.  This routine also builds
    !! the BDF coefficients for the step and collapses the history into the
    !! single vector the corrector requires, both of which are fixed for the
    !! duration of the step and so are computed only once here rather than on
    !! every Newton iteration.
    class(bdf), intent(inout) :: this
        !! The bdf object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: y
        !! The current value(s) of the dependent variable(s).
    real(real64), intent(in), dimension(:) :: f
        !! An N-element array containing the values of the derivatives at x.
    real(real64), intent(out), dimension(:) :: yn
        !! An N-element array where this routine will write the next solution
        !! estimate at x + h.
    real(real64), intent(out), dimension(:) :: fn
        !! An N-element array where this routine will write the next
        !! derivative estimate at x + h.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional :: args
        !! An optional argument that can be used to pass information in and out
        !! of the differential equation subroutine.

    ! Local Variables
    integer :: i, k, n, nc, np

    ! Initialization
    n = size(y)
    nc = this%get_stored_step_count()
    k = max(1, min(this%get_order(), nc))
    if (sys%has_sparse_jacobian()) then
        call this%initialize_sparse_workspace(n)
    else
        call this%initialize_workspace(n)
    end if
    if (allocated(this%m_historyValues)) then
        if (size(this%m_historyValues,1) /= n) deallocate(this%m_historyValues, this%m_historyDifferences)
    end if
    if (.not.allocated(this%m_historyValues)) allocate( &
        this%m_historyValues(n,bdf_order_limit+1), this%m_historyDifferences(n,bdf_order_limit+1))

    ! Gather the solution history, most recent point first
    np = min(k + 1, nc)
    do i = 1, np
        this%m_historyNodes(i) = this%get_stored_variable(i)
        call this%copy_stored_solution(i, this%m_historyValues(:,i))
    end do

    ! Extrapolate the history to the end of the step.  On the very first step
    ! only the initial condition is available, so the prediction reduces to
    ! the current solution.
    if (np == 1) then
        yn = this%m_historyValues(:,1)
    else
        call newton_divided_differences(this%m_historyNodes(1:np), this%m_historyValues(:,1:np), &
            this%m_historyDifferences(:,1:np))
        call evaluate_newton_polynomial(this%m_historyNodes(1:np), this%m_historyDifferences(:,1:np), x + h, yn)
    end if
    call sys%compute_rhs(x + h, yn, fn, args = args, err = err)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return

    ! Form the coefficients of the formula from the actual node locations
    this%m_nodes(1) = x + h
    this%m_nodes(2:k+1) = this%m_historyNodes(1:k)
    call bdf_coefficients(this%m_nodes(1:k+1), this%m_coefficients(1:k+1))

    ! Collapse the history into the term the corrector residual requires
    this%m_c0 = this%m_coefficients(1)
    this%m_histTerm = 0.0d0
    do i = 1, k
        this%m_histTerm = this%m_histTerm + this%m_coefficients(i+1) * this%m_historyValues(:,i)
    end do
end subroutine

! ------------------------------------------------------------------------------
pure subroutine bdf_coefficients(t, c)
    !! Computes the coefficients of the BDF formula for the supplied nodes.
    !!
    !! The coefficients are the derivatives, evaluated at the newest node, of
    !! the Lagrange basis polynomials belonging to the supplied nodes, so that
    !! \( P'(t_1) = \sum_j c_j y_j \).  Deriving them from the node locations
    !! in this way accommodates an arbitrary distribution of step sizes.
    real(real64), intent(in), dimension(:) :: t
        !! The interpolation nodes, the first of which is the new point.
    real(real64), intent(out), dimension(:) :: c
        !! An array where the coefficients will be written.

    ! Local Variables
    integer :: j, m, np
    real(real64) :: p

    ! Process
    np = size(t)
    c(1) = 0.0d0
    do m = 2, np
        c(1) = c(1) + 1.0d0 / (t(1) - t(m))
    end do
    do j = 2, np
        p = 1.0d0
        do m = 2, np
            if (m == j) cycle
            p = p * (t(1) - t(m)) / (t(j) - t(m))
        end do
        c(j) = p / (t(j) - t(1))
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_build_linear_system(this, sys, h, x, y, A, b, args, err)
    !! Builds the linearized system used to compute the solution for the
    !! implicit step via Newton iteration.
    !!
    !! The corrector residual is
    !! \[
    !! R = M \left( c_0 y + s \right) - f(x,y),
    !! \]
    !! where \(s\) collects the contribution of the stored history, and its
    !! Jacobian is \( c_0 M - J \).  The mass matrix appears only as a factor
    !! and is never inverted, which is what allows a singular \(M\) to be used.
    class(bdf), intent(inout) :: this
        !! The bdf object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.  The step size is already carried by the
        !! coefficients formed by the predictor, so it is not used here.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: y
        !! The current value(s) of the dependent variable(s).
    real(real64), intent(out), dimension(:,:) :: A
        !! The N-by-N matrix \(A\), where \(A = \frac{\alpha_o}{h_n} M - J\).
    real(real64), intent(out), dimension(:) :: b
        !! The N-element right-hand-side vector for the linear system.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! An optional argument that can be used to pass information in and out
        !! of the differential equation subroutine.

    ! Local Variables
    integer :: i, n

    ! Initialization
    n = size(y)
    call this%initialize_workspace(n)

    ! Input Checking
    if (size(A, 1) /= n .or. size(A, 2) /= n) error stop DIFFEQ_MATRIX_SIZE_ERROR
    if (size(b) /= n) error stop DIFFEQ_ARRAY_SIZE_ERROR

    ! Evaluate the model
    call sys%compute_jacobian(x, y, this%m_denseJac, args = args, err = err)
    call this%log_jacobian_evaluation()
    call this%log_function_evaluation(sys%get_jacobian_function_evaluations())
    if (err%error_flag /= 0) return
    call this%evaluate_corrector_rhs(sys, h, x, y, b, args = args, err = err)
    if (err%error_flag /= 0) return

    ! Form the system.  Only the derivative of f contributes to the iteration
    ! matrix; the dependence of a state-dependent mass matrix upon y is
    ! neglected, which affects the rate of convergence but not the solution
    ! the iteration converges upon.
    if (sys%has_mass_matrix()) then
        A = this%m_c0 * this%m_mass - this%m_denseJac
    else
        A = -this%m_denseJac
        do i = 1, n
            A(i,i) = A(i,i) + this%m_c0
        end do
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_build_sparse_linear_system(this, sys, h, x, y, A, b, args, err)
    !! Builds the linearized system used to compute the solution for the
    !! implicit step via Newton iteration.
    !!
    !! The corrector residual is
    !! \[
    !! R = M \left( c_0 y + s \right) - f(x,y),
    !! \]
    !! where \(s\) collects the contribution of the stored history, and its
    !! Jacobian is \( c_0 M - J \).  The mass matrix appears only as a factor
    !! and is never inverted, which is what allows a singular \(M\) to be used.
    class(bdf), intent(inout) :: this
        !! The bdf object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.  The step size is already carried by the
        !! coefficients formed by the predictor, so it is not used here.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: y
        !! The current value(s) of the dependent variable(s).
    type(csr_matrix), intent(out) :: A
        !! The N-by-N matrix \(A\), where \(A = \frac{\alpha_o}{h_n} M - J\).
    real(real64), intent(out), dimension(:) :: b
        !! The N-element right-hand-side vector for the linear system.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! An optional argument that can be used to pass information in and out
        !! of the differential equation subroutine.

    ! Local Variables
    integer :: i, n
    type(csr_matrix) :: jac

    ! Initialization
    n = size(y)
    call this%initialize_sparse_workspace(n)

    ! Input Checking
    if (size(b) /= n) error stop DIFFEQ_ARRAY_SIZE_ERROR

    ! Evaluate the model
    call sys%compute_sparse_jacobian(x, y, jac, args = args, err = err)
    call this%log_jacobian_evaluation()
    call this%log_function_evaluation(sys%get_jacobian_function_evaluations())
    if (err%error_flag /= 0) return
    if (size(jac, 1) /= n .or. size(jac, 2) /= n) error stop DIFFEQ_MATRIX_SIZE_ERROR
    call this%evaluate_corrector_rhs(sys, h, x, y, b, args = args, err = err)
    if (err%error_flag /= 0) return

    ! Form the system.  Only the derivative of f contributes to the iteration
    ! matrix; the dependence of a state-dependent mass matrix upon y is
    ! neglected, which affects the rate of convergence but not the solution
    ! the iteration converges upon.  A dense mass matrix has no sparse path.
    if (sys%has_sparse_mass_matrix()) then
        A = this%m_c0 * this%m_smass - jac
    else
        if (sys%has_mass_matrix()) error stop DIFFEQ_INVALID_OPERATION_ERROR
        A = diag_to_csr([(this%m_c0, i = 1, n)]) - jac
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine bdf_evaluate_corrector_rhs(this, sys, h, x, y, b, args, err)
    !! Computes the negative BDF corrector residual
    !! \(b = f(x,y) - M(x,y)(c_0 y+s)\) without computing a Jacobian.
    !! A state-dependent mass matrix is refreshed at each iterate even when
    !! modified Newton is reusing its iteration matrix. A constant mass matrix
    !! is cached until the next integration or workspace resize.
    class(bdf), intent(inout) :: this
        !! Integrator containing the current BDF coefficients and history.
    class(ode_container), intent(inout) :: sys
        !! Model being integrated.
    real(real64), intent(in) :: h
        !! Step size, already incorporated in the BDF coefficients.
    real(real64), intent(in) :: x, y(:)
        !! Evaluation point and current iterate.
    real(real64), intent(out) :: b(:)
        !! Negative residual, with one entry per equation.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! Optional model arguments.
    integer :: n

    n = size(y)
    if (size(b) /= n) error stop DIFFEQ_ARRAY_SIZE_ERROR
    if (sys%has_sparse_jacobian()) then
        call this%initialize_sparse_workspace(n)
    else
        call this%initialize_workspace(n)
    end if
    call sys%compute_rhs(x, y, this%m_bdfRhs, args = args, err = err)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return
    this%m_ydot = this%m_c0 * y + this%m_histTerm
    if (sys%has_sparse_jacobian()) then
        if (sys%has_sparse_mass_matrix()) then
            if (.not.this%m_massComputed .or. sys%get_is_mass_matrix_dependent()) then
                call sys%compute_sparse_mass_matrix(x, y, this%m_smass, args = args, err = err)
                if (err%error_flag /= 0) return
                this%m_massComputed = .true.
            end if
            b = this%m_bdfRhs - matmul(this%m_smass, this%m_ydot)
        else
            if (sys%has_mass_matrix()) error stop DIFFEQ_INVALID_OPERATION_ERROR
            b = this%m_bdfRhs - this%m_ydot
        end if
    else if (sys%has_mass_matrix()) then
        if (.not.this%m_massComputed .or. sys%get_is_mass_matrix_dependent()) then
            call sys%compute_mass_matrix(x, y, this%m_mass, args = args, err = err)
            if (err%error_flag /= 0) return
            this%m_massComputed = .true.
        end if
        b = this%m_bdfRhs - matmul(this%m_mass, this%m_ydot)
    else
        b = this%m_bdfRhs - this%m_ydot
    end if
end subroutine

! ------------------------------------------------------------------------------
end module