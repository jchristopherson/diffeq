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

module diffeq_multistep
    !! Provides the base structure for implicit, variable step-size, variable
    !! order, multi-step integrators.
    !!
    !! A multi-step method advances a system written as
    !! \[
    !! M(x,y) y' = f(x,y)
    !! \]
    !! by relating the solution at \(x_{n+1}\) to several previously accepted
    !! solution points rather than to intermediate stage values.  The routines
    !! collected here supply the machinery common to such methods: storage and
    !! management of the solution history, Newton iteration on the implicit
    !! corrector equation, polynomial interpolation of the history for both
    !! prediction and dense output, and the adaptive step-size and order
    !! controller.
    !!
    !! A concrete integrator supplies only the method-specific pieces by
    !! implementing predictor, correct, get_maximum_supported_order,
    !! get_error_constant, and get_truncation_constant.  Methods whose
    !! corrector equation is solved by Newton iteration should extend
    !! newton_multistep_integrator, which supplies that corrector.
    use iso_fortran_env, only : real64
    use ieee_arithmetic, only : ieee_is_finite
    use diffeq_base
    use diffeq_errors
    use linalg, only : csr_matrix, qr_factor, rank1_update, qr_rank1_update, &
        solve_triangular_system
    use linalg_errors, only : LA_NO_ERROR, LA_CONVERGENCE_ERROR
    use diffeq_dense_workspace, only : dense_solver_workspace
    use diffeq_sparse_workspace, only : sparse_solver_workspace, sparse_linear_solver
    implicit none
    private
    public :: multistep_integrator
    public :: newton_multistep_integrator
    public :: build_linearized_system
    public :: build_sparse_linearized_system
    public :: predictor_step
    public :: multistep_corrector
    public :: multistep_integer_inquiry
    public :: multistep_error_constant
    public :: newton_divided_differences
    public :: evaluate_newton_polynomial
    public :: DIFFEQ_FULL_NEWTON_SOLVE
    public :: DIFFEQ_QUASI_NEWTON_SOLVE
    public :: DIFFEQ_MODIFIED_NEWTON_SOLVE

    real(real64), parameter :: min_error = 1.0d-10
        ! A floor applied to scaled error norms so that step size ratios remain
        ! finite when a step is essentially exact.

    integer, parameter :: DIFFEQ_FULL_NEWTON_SOLVE = 100
        !! Rebuild and refactor the Newton matrix at every iteration.
    integer, parameter :: DIFFEQ_QUASI_NEWTON_SOLVE = 101
        !! Dense Broyden iteration, followed by modified and full Newton if needed.
    integer, parameter :: DIFFEQ_MODIFIED_NEWTON_SOLVE = 102
        !! Reuse the Newton matrix until convergence slows; the default.

    type, extends(ode_integrator), abstract :: multistep_integrator
        !! Defines the structure of a multi-step integrator.
        !! Scratch buffers are retained and resized between solves. A single
        !! integrator instance must not be used by concurrent or nested solves.
        integer, private :: m_maxOrder = 0
            ! The user-requested upper limit on the order of the method.  A
            ! value below one deprives the request of meaning and is taken to
            ! mean that the limit of the method itself should govern.
        integer, private :: m_order = 1
            ! The order currently in use.
        integer, private :: m_stepsAtOrder = 0
            ! The number of consecutive successful steps taken at m_order.
        integer, private :: m_nHist = 0
            ! The number of solution points currently stored in the history.
        real(real64), private, allocatable, dimension(:) :: m_xHist
            ! Independent variable history, most recent value first.
        real(real64), private, allocatable, dimension(:,:) :: m_yHist
            ! Solution history, most recent value in column one.
        real(real64), private, allocatable, dimension(:,:) :: m_fHist
            ! Derivative history, most recent value in column one.
        real(real64), private, allocatable, dimension(:) :: m_denseNodes
            !! Nodes retained for the most recent dense-output polynomial.
        real(real64), private, allocatable, dimension(:,:) :: m_denseDifferences
            !! Reusable divided-difference table for dense output.
        integer, private :: m_denseCount = 0
            !! Number of active entries in the reusable dense-output table.
        real(real64), private, allocatable :: m_orderDifferences(:,:), m_orderError(:)
            !! Reusable divided differences and error estimate for order selection.
        real(real64), private, allocatable :: m_solveF(:), m_solveY(:), m_solveYn(:), m_solveFn(:)
        real(real64), private, allocatable :: m_solveFnew(:), m_solveYpred(:), m_solveYerr(:), m_solveYi(:), m_solveYe(:)
            !! Reusable integration, prediction, and event buffers.
    contains
        procedure, public :: compute_dense_output => mi_dense_output
        procedure, private :: cache_dense_output => mi_cache_dense
        procedure(predictor_step), public, pass, deferred :: predictor
            !! Evaluates the predictor.
        procedure(multistep_corrector), public, pass, deferred :: correct
            !! Refines the prediction by applying the implicit formula.
        procedure(multistep_integer_inquiry), public, pass, deferred :: &
            get_maximum_supported_order
            !! Gets the highest order the method is permitted to use.
        procedure(multistep_error_constant), public, pass, deferred :: &
            get_error_constant
            !! Gets the error constant for the requested order.
        procedure(multistep_error_constant), public, pass, deferred :: &
            get_truncation_constant
            !! Gets the truncation error constant for the requested order.
        procedure, public :: evaluate_derivative => mi_evaluate_derivative
            !! Evaluates the derivative stored in the solution history.
        procedure, public :: prepare_for_solve => mi_prepare_for_solve
            !! Prepares internal state for the beginning of an integration.
        procedure, public :: get_order => mi_get_order
            !! Gets the order currently in use.
        procedure, public :: get_maximum_order => mi_get_max_order
            !! Gets the upper limit on the order of the method.
        procedure, public :: set_maximum_order => mi_set_max_order
            !! Sets the upper limit on the order of the method.
        procedure, public :: get_stored_step_count => mi_get_stored_count
            !! Gets the number of solution points held in the history.
        procedure, public :: get_stored_variable => mi_get_stored_x
            !! Gets a stored independent variable value.
        procedure, public :: get_stored_solution => mi_get_stored_y
            !! Gets a stored solution vector.
        procedure, public :: get_stored_derivative => mi_get_stored_f
            !! Gets a stored derivative vector.
        procedure, public :: copy_stored_solution => mi_copy_stored_y
            !! Copies a stored solution into caller-owned storage.
        procedure, public :: copy_stored_derivative => mi_copy_stored_f
            !! Copies a stored derivative into caller-owned storage.
        procedure, public :: reset_history => mi_reset_history
            !! Clears the stored solution history.
        procedure, public :: interpolate => mi_interpolate
            !! Interpolates the solution history to the requested point.
        procedure, public :: solve => mi_ode_solver
            !! Solves the supplied system of ODE's.
        procedure, private :: initialize_history => mi_init_history
            !! Allocates storage for the solution history.
        procedure, private :: push_history => mi_push_history
            !! Stores a newly accepted solution point.
        procedure, private :: effective_max_order => mi_effective_max_order
            !! Gets the order limit honoring both user and method limits.
        procedure, private :: adjust_order_and_step => mi_adjust_order_step
            !! Selects the order and step size for the next step.
    end type

    type, extends(multistep_integrator), abstract :: newton_multistep_integrator
        !! Defines the structure of a multi-step integrator whose corrector
        !! equation is solved by Newton iteration.
        !!
        !! Solving the corrector by Newton iteration requires a Jacobian, but
        !! in return it places no restriction upon the stiffness of the problem
        !! and permits a singular mass matrix, as the mass matrix then appears
        !! only as a factor within the iteration matrix.
        integer, private :: m_newtonIterLimit = 12
            !! The limit on the number of Newton iterations allowed.
        real(real64), private :: m_newtonTolerance = 1.0d-8
            !! Relative tolerance for the Euclidean norm of the Newton update.
        real(real64), private :: m_refactorRatio = 0.9d0
            !! Modified Newton rebuilds the iteration matrix when the residual
            !! norm is no longer below this fraction of the previous residual.
        real(real64), private :: m_jacStepBand = 0.3d0
            !! The relative change in step size within which a retained
            !! modified Newton iteration matrix is reused across steps.
        integer, private :: m_jacMaxReuse = 20
            !! The maximum number of corrector solves that may reuse one
            !! retained modified Newton iteration matrix.
        real(real64), private :: m_jacStep = 0.0d0
            !! The step size used to form the retained iteration matrix.
        integer, private :: m_jacOrder = 0
            !! The order used to form the retained iteration matrix.
        integer, private :: m_jacReuses = 0
            !! The number of corrector solves that have reused the retained matrix.
        logical, private :: m_jacReady = .false.
            !! True while the retained modified Newton matrix can be reused.
        logical, private :: m_reuseSparsePreconditioner = .false.
            !! Whether to reuse a GMRES preconditioner after a sparse matrix rebuild.
        logical, private :: m_adaptiveSparseGmres = .false.
            !! Whether to adapt the sparse Newton linear solve tolerance.
        logical, private :: m_sparsePreconditionerReady = .false.
            !! Whether a retained sparse preconditioner is eligible for reuse.
        logical, private :: m_sparsePreconditionerStale = .false.
            !! Whether the operator was rebuilt after the factors were formed.
        integer, private :: m_sparseReferenceApplications = 0
            !! First nonzero GMRES application count with the current factors.
        type(csr_matrix), private :: m_jac
            !! The sparse Jacobian matrix workspace.
        type(sparse_solver_workspace), private :: m_sparseSolver
            !! Reusable sparse Newton factorization and iteration scratch.
        type(dense_solver_workspace), private :: m_denseSolver
            !! Reusable dense rank-revealing Newton solver.
        real(real64), private, allocatable:: m_denseA(:,:), m_denseRhs(:), &
            m_denseDelta(:)
            !! Dense Newton matrix, residual, and update storage.
        real(real64), private, allocatable, dimension(:) :: m_rhs
            !! The right-hand-side vector for the Newton iteration.
        real(real64), private, allocatable, dimension(:) :: m_dir
            !! The solution direction vector.
        real(real64), private, allocatable, dimension(:) :: m_denseDeltaRhs
            !! Transformed right-hand side for the Broyden QR solve.
        real(real64), private, allocatable, dimension(:) :: m_denseRhsOld
            !! The previous right-hand-side for the Quasi-Newton iteration.
        real(real64), private, allocatable, dimension(:) :: m_s
            !! The Quasi-Newton update vector.
        real(real64), private, allocatable :: m_broydenQ(:,:), m_broydenR(:,:)
            !! QR factors of the retained dense Broyden approximation.
        logical, private :: m_broydenReady = .false.
            !! True while the retained approximation can be reused.
        integer, private :: m_solveType = DIFFEQ_MODIFIED_NEWTON_SOLVE
            !! The Newton iteration scheme.
    contains
        procedure(build_linearized_system), public, pass, deferred :: &
            build_linear_system
            !! Builds the linearized system for the implicit corrector.
        procedure(build_sparse_linearized_system), public, pass, deferred :: &
            build_sparse_linear_system
        procedure, public :: evaluate_corrector_rhs => mi_evaluate_corrector_rhs
            !! Evaluates the negative corrector residual without changing factors.
        procedure, public :: correct => mi_newton_solver
            !! Performs the Newton iteration process.
        procedure, public :: newton_iteration => mi_newton_solver
            !! Performs the Newton iteration process.
        procedure, public :: get_newton_step_limit => mi_get_newton_step_limit
            !! Gets the maximum number of Newton iterations allowed.
        procedure, public :: set_newton_step_limit => mi_set_newton_step_limit
            !! Sets the maximum number of Newton iterations allowed.
        procedure, public :: get_newton_tolerance => mi_get_newton_tolerance
            !! Gets the Newton iteration convergence tolerance.
        procedure, public :: set_newton_tolerance => mi_set_newton_tolerance
            !! Sets the Newton iteration convergence tolerance.
        procedure, public :: get_newton_refactor_ratio => mi_get_newton_refactor_ratio
            !! Gets the residual ratio that triggers a modified Newton refactor.
        procedure, public :: set_newton_refactor_ratio => mi_set_newton_refactor_ratio
            !! Sets the residual ratio that triggers a modified Newton refactor.
        procedure, public :: get_jacobian_step_band => mi_get_jacobian_step_band
            !! Gets the relative step size change within which a matrix is reused.
        procedure, public :: set_jacobian_step_band => mi_set_jacobian_step_band
            !! Sets the relative step size change within which a matrix is reused.
        procedure, public :: get_jacobian_max_reuse => mi_get_jacobian_max_reuse
            !! Gets the maximum number of corrector solves that reuse one matrix.
        procedure, public :: set_jacobian_max_reuse => mi_set_jacobian_max_reuse
            !! Sets the maximum number of corrector solves that reuse one matrix.
        procedure, public :: get_sparse_parallel_work => mi_get_sparse_parallel_work
            !! Gets the ILUT triangular-level parallel work threshold.
        procedure, public :: set_sparse_parallel_work => mi_set_sparse_parallel_work
            !! Sets the ILUT triangular-level parallel work threshold.
        procedure, public :: get_sparse_ilu_drop_tolerance => mi_get_sparse_ilu_drop_tolerance
            !! Gets the ILUT drop tolerance.
        procedure, public :: set_sparse_ilu_drop_tolerance => mi_set_sparse_ilu_drop_tolerance
            !! Sets the ILUT drop tolerance.
        procedure, public :: get_sparse_gmres_tolerance => mi_get_sparse_gmres_tolerance
            !! Gets the relative GMRES residual tolerance.
        procedure, public :: set_sparse_gmres_tolerance => mi_set_sparse_gmres_tolerance
            !! Sets the relative GMRES residual tolerance.
        procedure, public :: get_sparse_solver => mi_get_sparse_solver
            !! Gets the sparse linear solver selection.
        procedure, public :: set_sparse_solver => mi_set_sparse_solver
            !! Selects sparse direct, GMRES/ILUT, GMRES/AMG, or optional PARDISO.
        procedure, public :: set_custom_sparse_solver => mi_set_custom_sparse_solver
            !! Transfers ownership of a custom sparse linear solver.
        procedure, public :: clear_custom_sparse_solver => mi_clear_custom_sparse_solver
            !! Restores the selected built-in sparse solver.
        procedure, public :: has_custom_sparse_solver => mi_has_custom_sparse_solver
            !! Reports whether a custom sparse solver is installed.
        procedure, public :: get_sparse_linear_tolerance => mi_get_sparse_gmres_tolerance
        procedure, public :: set_sparse_linear_tolerance => mi_set_sparse_gmres_tolerance
        procedure, public :: get_sparse_preconditioner_reuse => mi_get_sparse_preconditioner_reuse
            !! Gets whether the GMRES preconditioner may be reused after a matrix rebuild.
        procedure, public :: set_sparse_preconditioner_reuse => mi_set_sparse_preconditioner_reuse
            !! Enables or disables preconditioner reuse after a matrix rebuild.
        procedure, public :: get_sparse_adaptive_gmres => mi_get_sparse_adaptive_gmres
            !! Gets whether sparse Newton adapts the GMRES tolerance.
        procedure, public :: set_sparse_adaptive_gmres => mi_set_sparse_adaptive_gmres
            !! Enables or disables adaptive sparse GMRES tolerances.
        procedure, private :: allocate_sparse_workspace => mi_alloc_sparse_workspace
            !! Allocates workspace for the sparse Newton solution.
        procedure, public :: sparse_correct => mi_sparse_newton_solver
            !! Performs the Newton iteration process for sparse systems.
        procedure, public :: sparse_newton_iteration => mi_sparse_newton_solver
            !! Performs the Newton iteration process for sparse systems.
        procedure, public :: get_linear_solver_scheme => mi_get_linear_solver_scheme
            !! Gets the nonlinear iteration scheme.
        procedure, public :: get_linaer_solver_scheme => mi_get_linear_solver_scheme
            !! Compatibility alias for `get_linear_solver_scheme`.
        procedure, public :: set_linear_solver_scheme => mi_set_linear_solver_scheme
            !! Sets the nonlinear iteration scheme.
        procedure, public :: reset_newton_matrix => mi_reset_newton_matrix
            !! Invalidates the retained Broyden approximation.
    end type

    interface
        subroutine build_linearized_system(this, sys, h, x, y, A, b, args, err)
            !! Builds the linearized system used to compute the solution for the
            !! implicit step via Newton iteration.  This routine forms matrices
            !! \(A\) and \(b\) of the system \(A \delta = b\).
            use iso_fortran_env, only : real64
            import newton_multistep_integrator
            import ode_container
            import ode_callback_error
            class(newton_multistep_integrator), intent(inout) :: this
                !! The newton_multistep_integrator object.
            class(ode_container), intent(inout) :: sys
                !! The ode_container object containing the ODE's to integrate.
            real(real64), intent(in) :: h
                !! The current step size.
            real(real64), intent(in) :: x
                !! The current value of the independent variable.
            real(real64), intent(in), dimension(:) :: y
                !! The current value(s) of the dependent variable(s).
            real(real64), intent(out), dimension(:,:) :: A
                !! The N-by-N matrix \(A\), where, for BDF methods at least,
                !! \(A = \frac{\alpha_o}{h_n} M - J\).
            real(real64), intent(out), dimension(:) :: b
                !! The N-element right-hand-side vector for the linear system.
                !! This vector is the negative of the corrector residual so
                !! that the Newton update is \(y \leftarrow y + \delta\).
            class(*), intent(in), optional, target :: args
                !! An optional argument that can be used to pass information
                !! in and out of the differential equation subroutine.
            type(ode_callback_error), intent(out) :: err
                !! Callback status.
        end subroutine

        subroutine build_sparse_linearized_system(this, sys, h, x, y, A, b, args, err)
            !! Builds the linearized system used to compute the solution for the
            !! implicit step via Newton iteration.  This routine forms matrices
            !! \(A\) and \(b\) of the system \(A \delta = b\).
            use iso_fortran_env, only : real64
            use linalg, only : csr_matrix
            import newton_multistep_integrator
            import ode_container
            import ode_callback_error
            class(newton_multistep_integrator), intent(inout) :: this
                !! The newton_multistep_integrator object.
            class(ode_container), intent(inout) :: sys
                !! The ode_container object containing the ODE's to integrate.
            real(real64), intent(in) :: h
                !! The current step size.
            real(real64), intent(in) :: x
                !! The current value of the independent variable.
            real(real64), intent(in), dimension(:) :: y
                !! The current value(s) of the dependent variable(s).
            type(csr_matrix), intent(out) :: A
                !! The N-by-N matrix \(A\), where, for BDF methods at least,
                !! \(A = \frac{\alpha_o}{h_n} M - J\).
            real(real64), intent(out), dimension(:) :: b
                !! The N-element right-hand-side vector for the linear system.
                !! This vector is the negative of the corrector residual so
                !! that the Newton update is \(y \leftarrow y + \delta\).
            class(*), intent(in), optional, target :: args
                !! An optional argument that can be used to pass information
                !! in and out of the differential equation subroutine.
            type(ode_callback_error), intent(out) :: err
                !! Callback status.
        end subroutine

        subroutine predictor_step(this, sys, h, x, y, f, yn, fn, args, err)
            !! Evaluates the predictor.
            !!
            !! Besides supplying the initial estimate for the Newton iteration,
            !! this routine is the natural place for a concrete integrator to
            !! compute any step-dependent quantities, such as method
            !! coefficients, that the corrector requires.  It is called exactly
            !! once per step attempt.
            use iso_fortran_env, only : real64
            import multistep_integrator
            import ode_container
            import ode_callback_error
            class(multistep_integrator), intent(inout) :: this
                !! The multistep_integrator object.
            class(ode_container), intent(inout) :: sys
                !! The ode_container object containing the ODE's to integrate.
            real(real64), intent(in) :: h
                !! The current step size.
            real(real64), intent(in) :: x
                !! The current value of the independent variable.
            real(real64), intent(in), dimension(:) :: y
                !! The current value(s) of the dependent variable(s).
            real(real64), intent(in), dimension(:) :: f
                !! An N-element array containing the values of the derivatives
                !! at x.  For a system carrying a mass matrix these are the
                !! values of \(y'\) rather than of \(f\).
            real(real64), intent(out), dimension(:) :: yn
                !! An N-element array where this routine will write the next
                !! solution estimate at x + h.
            real(real64), intent(out), dimension(:) :: fn
                !! An N-element array where this routine will write the next
                !! derivative estimate at x + h.
            class(*), intent(in), optional :: args
                !! An optional argument that can be used to pass information
                !! in and out of the differential equation subroutine.
            type(ode_callback_error), intent(out) :: err
                !! Callback status.
        end subroutine

        subroutine multistep_corrector(this, sys, h, x, ypred, ynew, &
            converged, args, err)
            !! Refines the prediction by applying the implicit formula.
            use iso_fortran_env, only : real64
            import multistep_integrator
            import ode_container
            import ode_callback_error
            class(multistep_integrator), intent(inout) :: this
                !! The multistep_integrator object.
            class(ode_container), intent(inout) :: sys
                !! The ode_container object containing the ODE's to integrate.
            real(real64), intent(in) :: h
                !! The current step size.
            real(real64), intent(in) :: x
                !! The current value of the independent variable.
            real(real64), intent(in), dimension(:) :: ypred
                !! The N-element array containing the predicted values at x + h.
            real(real64), intent(out), dimension(:) :: ynew
                !! The new estimate of the dependent variables.
            logical, intent(out) :: converged
                !! True if the corrector succeeded; else, false, in which case
                !! the step is retried on a shorter step size.
            class(*), intent(in), optional, target :: args
                !! An optional argument that can be used to pass information
                !! in and out of the differential equation subroutine.
            type(ode_callback_error), intent(out) :: err
                !! Callback status.
        end subroutine

        pure function multistep_integer_inquiry(this) result(rst)
            !! Returns an integer value from the multistep_integrator object.
            use iso_fortran_env, only : int32
            import multistep_integrator
            class(multistep_integrator), intent(in) :: this
                !! The multistep_integrator object.
            integer :: rst
                !! The requested value.
        end function

        pure function multistep_error_constant(this, k) result(rst)
            !! Returns the constant relating the difference between the
            !! corrected and predicted solutions to the local truncation error
            !! of the method at the requested order.
            use iso_fortran_env, only : int32, real64
            import multistep_integrator
            class(multistep_integrator), intent(in) :: this
                !! The multistep_integrator object.
            integer, intent(in) :: k
                !! The order of interest.
            real(real64) :: rst
                !! The error constant.
        end function
    end interface
contains
! ------------------------------------------------------------------------------
pure function mi_get_newton_step_limit(this) result(rst)
    !! Gets the maximum number of Newton iterations allowed.
    class(newton_multistep_integrator), intent(in) :: this
        !! The newton_multistep_integrator object.
    integer :: rst
        !! The iteration limit.
    rst = this%m_newtonIterLimit
end function

! --------------------
subroutine mi_set_newton_step_limit(this, x)
    !! Sets the maximum number of Newton iterations allowed.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    integer, intent(in) :: x
        !! The iteration limit.
    this%m_newtonIterLimit = x
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_newton_tolerance(this) result(rst)
    !! Gets the convergence tolerance for the Newton update norm.
    !! Convergence requires `norm2(delta) <= tolerance * max(1,norm2(y))`.
    class(newton_multistep_integrator), intent(in) :: this
        !! The newton_multistep_integrator object.
    real(real64) :: rst
        !! The convergence tolerance.
    rst = this%m_newtonTolerance
end function

! --------------------
subroutine mi_set_newton_tolerance(this, x)
    !! Sets the convergence tolerance for the Newton update norm.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    real(real64), intent(in) :: x
        !! The convergence tolerance.
    this%m_newtonTolerance = x
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_newton_refactor_ratio(this) result(rst)
    !! Gets the residual ratio that triggers a modified Newton refactor.
    class(newton_multistep_integrator), intent(in) :: this
        !! The newton_multistep_integrator object.
    real(real64) :: rst
        !! The residual ratio.
    rst = this%m_refactorRatio
end function

! --------------------
subroutine mi_set_newton_refactor_ratio(this, x)
    !! Sets the residual ratio that triggers a modified Newton refactor. A
    !! refactor occurs when the residual norm is not below this fraction of the
    !! previous residual norm. Smaller values refactor more often; values near
    !! 1 keep the iteration matrix longer.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    real(real64), intent(in) :: x
        !! The residual ratio, expected to lie in the interval (0, 1].
    this%m_refactorRatio = x
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_jacobian_step_band(this) result(rst)
    !! Gets the relative step size change within which a retained modified
    !! Newton iteration matrix is reused across steps.
    class(newton_multistep_integrator), intent(in) :: this
        !! The newton_multistep_integrator object.
    real(real64) :: rst
        !! The relative step size band.
    rst = this%m_jacStepBand
end function

! --------------------
subroutine mi_set_jacobian_step_band(this, x)
    !! Sets the relative step size change within which a retained modified
    !! Newton iteration matrix is reused. A matrix is reused when
    !! `abs(h - h_built) <= band * abs(h_built)`. Larger values reuse the
    !! matrix more often at the cost of slower convergence.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    real(real64), intent(in) :: x
        !! The relative step size band, expected to be nonnegative.
    this%m_jacStepBand = x
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_jacobian_max_reuse(this) result(rst)
    !! Gets the maximum number of corrector solves that may reuse one retained
    !! modified Newton iteration matrix.
    class(newton_multistep_integrator), intent(in) :: this
        !! The newton_multistep_integrator object.
    integer :: rst
        !! The maximum number of reuses.
    rst = this%m_jacMaxReuse
end function

! --------------------
subroutine mi_set_jacobian_max_reuse(this, x)
    !! Sets the maximum number of corrector solves that may reuse one retained
    !! modified Newton iteration matrix before it is rebuilt. Zero disables
    !! reuse across steps.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    integer, intent(in) :: x
        !! The maximum number of reuses, expected to be nonnegative.
    this%m_jacMaxReuse = x
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_sparse_parallel_work(this) result(value)
    !! Gets the minimum estimated ILUT triangular-level work for parallel execution.
    class(newton_multistep_integrator), intent(in) :: this
    integer :: value
    value = this%m_sparseSolver%get_min_parallel_work()
end function

pure function mi_get_sparse_solver(this) result(value)
    class(newton_multistep_integrator), intent(in) :: this
    integer :: value
    value = this%m_sparseSolver%get_solver()
end function

subroutine mi_set_sparse_solver(this, value)
    class(newton_multistep_integrator), intent(inout) :: this
    integer, intent(in) :: value
    call this%m_sparseSolver%set_solver(value)
    this%m_jacReady = .false.
    this%m_sparsePreconditionerReady = .false.
end subroutine

subroutine mi_set_custom_sparse_solver(this, solver)
    class(newton_multistep_integrator), intent(inout) :: this
    class(sparse_linear_solver), allocatable, intent(inout) :: solver
    call this%m_sparseSolver%set_custom_solver(solver)
    call this%reset_newton_matrix()
end subroutine

subroutine mi_clear_custom_sparse_solver(this)
    class(newton_multistep_integrator), intent(inout) :: this
    call this%m_sparseSolver%clear_custom_solver()
    call this%reset_newton_matrix()
end subroutine

pure logical function mi_has_custom_sparse_solver(this) result(value)
    class(newton_multistep_integrator), intent(in) :: this
    value = this%m_sparseSolver%is_custom()
end function

subroutine mi_set_sparse_parallel_work(this, value)
    !! Sets the nonnegative ILUT work threshold and invalidates retained factors.
    !! Zero removes the work threshold, but not linalg's width and runtime checks.
    class(newton_multistep_integrator), intent(inout) :: this
    integer, intent(in) :: value
    if (value == this%m_sparseSolver%get_min_parallel_work()) return
    call this%m_sparseSolver%set_min_parallel_work(value)
    this%m_jacReady = .false.
    this%m_sparsePreconditionerReady = .false.
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_sparse_ilu_drop_tolerance(this) result(value)
    !! Gets the ILUT drop tolerance.
    class(newton_multistep_integrator), intent(in) :: this
    real(real64) :: value
    value = this%m_sparseSolver%get_drop_tolerance()
end function

subroutine mi_set_sparse_ilu_drop_tolerance(this, value)
    !! Sets a finite, nonnegative ILUT drop tolerance and invalidates factors.
    class(newton_multistep_integrator), intent(inout) :: this
    real(real64), intent(in) :: value
    if (value == this%m_sparseSolver%get_drop_tolerance()) return
    call this%m_sparseSolver%set_drop_tolerance(value)
    this%m_jacReady = .false.
    this%m_sparsePreconditionerReady = .false.
end subroutine

pure function mi_get_sparse_gmres_tolerance(this) result(value)
    !! Gets the RHS-relative true-residual tolerance for sparse GMRES.
    class(newton_multistep_integrator), intent(in) :: this
    real(real64) :: value
    value = this%m_sparseSolver%get_gmres_tolerance()
end function

subroutine mi_set_sparse_gmres_tolerance(this, value)
    !! Sets the finite relative GMRES tolerance in [epsilon, 1).
    class(newton_multistep_integrator), intent(inout) :: this
    real(real64), intent(in) :: value
    call this%m_sparseSolver%set_gmres_tolerance(value)
end subroutine

pure function mi_get_sparse_preconditioner_reuse(this) result(value)
    !! Gets whether the GMRES preconditioner may be reused after a matrix rebuild.
    class(newton_multistep_integrator), intent(in) :: this
    logical :: value
    value = this%m_reuseSparsePreconditioner
end function

subroutine mi_set_sparse_preconditioner_reuse(this, value)
    !! Enables or disables reuse of the GMRES preconditioner after matrix rebuilds.
    class(newton_multistep_integrator), intent(inout) :: this
    logical, intent(in) :: value
    if (value .eqv. this%m_reuseSparsePreconditioner) return
    this%m_reuseSparsePreconditioner = value
    this%m_jacReady = .false.
    this%m_sparsePreconditionerReady = .false.
end subroutine

pure function mi_get_sparse_adaptive_gmres(this) result(value)
    !! Gets whether sparse Newton uses an adaptive GMRES tolerance.
    class(newton_multistep_integrator), intent(in) :: this
    logical :: value
    value = this%m_adaptiveSparseGmres
end function

subroutine mi_set_sparse_adaptive_gmres(this, value)
    !! Enables or disables adaptive GMRES tolerances for sparse Newton.
    class(newton_multistep_integrator), intent(inout) :: this
    logical, intent(in) :: value
    this%m_adaptiveSparseGmres = value
end subroutine

! ------------------------------------------------------------------------------
pure logical function mi_can_reuse_jacobian(this, h) result(rst)
    !! Determines whether the retained modified Newton iteration matrix was
    !! formed for a step size and order close enough to the current ones.
    class(newton_multistep_integrator), intent(in) :: this
        !! The newton_multistep_integrator object.
    real(real64), intent(in) :: h
        !! The current step size.
    rst = this%m_jacReady .and. this%m_jacOrder == this%m_order .and. &
        this%m_jacReuses < this%m_jacMaxReuse
    if (rst) rst = abs(h - this%m_jacStep) <= this%m_jacStepBand * abs(this%m_jacStep)
end function

! ------------------------------------------------------------------------------
subroutine mi_update_jacobian_state(this, h, modified, converged, rebuilt)
    !! Records the step size and order of a newly built modified Newton
    !! matrix. The retained matrix is discarded after a failed attempt or a
    !! full Newton solve, which rebuilds the matrix at every iteration.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    real(real64), intent(in) :: h
        !! The step size used by the corrector.
    logical, intent(in) :: modified
        !! True if the corrector used modified Newton.
    logical, intent(in) :: converged
        !! True if the corrector converged.
    logical, intent(in) :: rebuilt
        !! True if the corrector formed a new matrix.
    if (modified .and. converged) then
        if (rebuilt) then
            this%m_jacReady = .true.
            this%m_jacStep = h
            this%m_jacOrder = this%m_order
            this%m_jacReuses = 0
        end if
    else
        this%m_jacReady = .false.
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_newton_iteration(this, sys, h, x, ypred, ynew, converged, modified, args, err)
    !! Runs dense full or modified Newton from the supplied predictor.
    !! Modified Newton retains the factors until the residual fails to shrink
    !! by the ratio set by `set_newton_refactor_ratio` (default 0.9), then
    !! rebuilds at the current iterate. Factors also persist across steps while
    !! the step size and order stay within the limits set by
    !! `set_jacobian_step_band` and `set_jacobian_max_reuse`.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: ypred
        !! The N-element array containing the predicted values at x + h.
    real(real64), intent(out), dimension(:) :: ynew
        !! The new estimate of the dependent variables.
    logical, intent(out) :: converged
        !! True if the Newton iteration process converged; else, false.
    logical, intent(in) :: modified
        !! True to reuse the iteration matrix while convergence is satisfactory.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! An optional argument that can be used to pass information in and
        !! out of the differential equation subroutine.

    ! Local Variables
    integer :: i, n, nmax, flag
    real(real64) :: tol, previous_residual, residual
    logical :: rebuild, factored

    ! Initialization
    converged = .false.
    n = size(ypred)
    if (size(ynew) /= n) error stop DIFFEQ_ARRAY_SIZE_ERROR
    if (allocated(this%m_denseRhs)) then
        if (size(this%m_denseRhs) /= n) then
            deallocate( &
                this%m_denseA, &
                this%m_denseRhs, &
                this%m_denseDelta &
            )
        end if
    end if
    if (.not.allocated(this%m_denseRhs)) then
        allocate( &
            this%m_denseA(n,n), &
            this%m_denseRhs(n), &
            this%m_denseDelta(n) &
        )
    end if
    nmax = this%get_newton_step_limit()
    tol = this%get_newton_tolerance()
    ynew = ypred
    rebuild = .true.
    factored = .false.
    if (modified) rebuild = .not.mi_can_reuse_jacobian(this, h)
    if (modified .and. .not.rebuild) this%m_jacReuses = this%m_jacReuses + 1
    previous_residual = huge(1.0d0)

    ! Process
    do i = 1, nmax
        if (rebuild) then
            call this%build_linear_system(sys, h, x + h, ynew, this%m_denseA, &
                this%m_denseRhs, args = args, err = err)
            if (err%error_flag /= 0) return
            call this%m_denseSolver%factor(this%m_denseA, flag)
            if (flag /= 0) exit
            call this%log_matrix_factorization()
            factored = .true.
        else
            call this%evaluate_corrector_rhs(sys, h, x + h, ynew, this%m_denseRhs, args = args, err = err)
            if (err%error_flag /= 0) return
        end if
        residual = norm2(this%m_denseRhs)
        if (.not.ieee_is_finite(residual)) exit
        if (modified .and. .not.rebuild .and. &
            residual >= this%m_refactorRatio * previous_residual) then
            call this%build_linear_system(sys, h, x + h, ynew, this%m_denseA, &
                this%m_denseRhs, args = args, err = err)
            if (err%error_flag /= 0) return
            call this%m_denseSolver%factor(this%m_denseA, flag)
            if (flag /= 0) exit
            call this%log_matrix_factorization()
            factored = .true.
            residual = norm2(this%m_denseRhs)
        end if
        call this%m_denseSolver%solve(this%m_denseRhs, this%m_denseDelta, flag)
        if (flag /= 0) exit

        ! Update the solution and test for convergence.  The tolerance is
        ! applied relative to the size of the solution so that the test
        ! behaves consistently across problems of differing scale.
        ynew = ynew + this%m_denseDelta
        if (.not.all(ieee_is_finite(ynew))) exit
        if (norm2(this%m_denseDelta) <= tol * max(1.0d0, norm2(ynew))) then
            converged = .true.
            exit
        end if
        previous_residual = residual
        rebuild = .not.modified
    end do
    call mi_update_jacobian_state(this, h, modified, converged, factored)
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_refactor_sparse(this, flag)
    class(newton_multistep_integrator), intent(inout) :: this
    integer, intent(out) :: flag

    call this%m_sparseSolver%factor(this%m_jac, flag)
    this%m_sparsePreconditionerReady = flag == LA_NO_ERROR
    this%m_sparsePreconditionerStale = .false.
    this%m_sparseReferenceApplications = 0
    if (flag == LA_NO_ERROR .and. .not.this%m_sparseSolver%is_custom()) call this%log_matrix_factorization()
end subroutine

subroutine mi_prepare_sparse_operator(this, modified, flag)
    class(newton_multistep_integrator), intent(inout) :: this
    logical, intent(in) :: modified
    integer, intent(out) :: flag
    logical :: reused

    if (modified .and. (this%m_sparseSolver%is_iterative() .or. this%m_sparseSolver%is_custom()) .and. &
        this%m_reuseSparsePreconditioner .and. this%m_sparsePreconditionerReady) then
        call this%m_sparseSolver%prepare_matrix(this%m_jac, flag, reused)
        if (flag == LA_NO_ERROR) then
            this%m_sparsePreconditionerStale = reused
        else
            this%m_sparsePreconditionerReady = .false.
        end if
    else
        call mi_refactor_sparse(this, flag)
    end if
end subroutine

subroutine mi_sparse_newton_iteration(this, sys, h, x, ypred, ynew, converged, modified, adaptive, args, err)
    !! Runs sparse full or modified Newton, retaining both the CSR matrix and
    !! its prepared factors while modified Newton convergence remains satisfactory.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: ypred
        !! The N-element array containing the predicted values at x + h.
    real(real64), intent(out), dimension(:) :: ynew
        !! The new estimate of the dependent variables.
    logical, intent(out) :: converged
        !! True if the Newton iteration process converged; else, false.
    logical, intent(in) :: modified
        !! True to reuse the matrix and factors while the residual decreases.
    logical, intent(in) :: adaptive
        !! True to use an adaptive linear solve tolerance.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! An optional argument that can be used to pass information in and
        !! out of the differential equation subroutine.

    ! Local Variables
    integer :: i, n, nmax, flag, applications
    real(real64) :: tol, residual, previous_residual, linear_tol
    logical :: rebuild, rebuilt

    ! Initialization
    converged = .false.
    err = ode_callback_error()
    n = size(ypred)
    nmax = this%get_newton_step_limit()
    tol = this%get_newton_tolerance()
    if (size(ynew) /= n) error stop DIFFEQ_ARRAY_SIZE_ERROR
    ynew = ypred
    call this%allocate_sparse_workspace(n)
    rebuild = .true.
    if (modified) rebuild = .not.mi_can_reuse_jacobian(this, h)
    if (modified .and. .not.rebuild) this%m_jacReuses = this%m_jacReuses + 1
    rebuilt = .false.
    previous_residual = huge(1.0d0)

    ! Process
    do i = 1, nmax
        if (rebuild) then
            call this%build_sparse_linear_system(sys, h, x + h, ynew, this%m_jac, &
                this%m_rhs, args = args, err = err)
            if (err%error_flag /= 0) then
                this%m_jacReady = .false.
                this%m_sparsePreconditionerReady = .false.
                return
            end if
            call mi_prepare_sparse_operator(this, modified, flag)
            if (flag /= 0) then
                if (this%m_sparseSolver%is_custom() .and. flag /= LA_CONVERGENCE_ERROR) &
                    err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR, .false.)
                exit
            end if
            rebuilt = .true.
        else
            call this%evaluate_corrector_rhs(sys, h, x + h, ynew, this%m_rhs, args = args, err = err)
            if (err%error_flag /= 0) then
                this%m_jacReady = .false.
                this%m_sparsePreconditionerReady = .false.
                return
            end if
        end if
        residual = norm2(this%m_rhs)
        if (.not.ieee_is_finite(residual)) exit
        if (modified .and. .not.rebuild .and. &
            residual >= this%m_refactorRatio * previous_residual) then
            call this%build_sparse_linear_system(sys, h, x + h, ynew, this%m_jac, &
                this%m_rhs, args = args, err = err)
            if (err%error_flag /= 0) then
                this%m_jacReady = .false.
                this%m_sparsePreconditionerReady = .false.
                return
            end if
            call mi_prepare_sparse_operator(this, modified, flag)
            if (flag /= 0) then
                if (this%m_sparseSolver%is_custom() .and. flag /= LA_CONVERGENCE_ERROR) &
                    err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR, .false.)
                exit
            end if
            rebuilt = .true.
            residual = norm2(this%m_rhs)
            if (.not.ieee_is_finite(residual)) exit
        end if
        linear_tol = this%m_sparseSolver%get_gmres_tolerance()
        if (adaptive) then
            linear_tol = 1.0d-2
            if (i > 1 .and. residual < previous_residual) &
                linear_tol = min(linear_tol, 0.5d0 * (residual / previous_residual)**2)
            linear_tol = max(this%m_sparseSolver%get_gmres_tolerance(), linear_tol)
        end if
        call this%m_sparseSolver%solve_prepared(this%m_rhs, this%m_dir, flag, applications, linear_tol)
        if (flag == LA_CONVERGENCE_ERROR .and. this%m_sparsePreconditionerStale) then
            call mi_refactor_sparse(this, flag)
            if (flag == LA_NO_ERROR) &
                call this%m_sparseSolver%solve_prepared(this%m_rhs, this%m_dir, flag, applications, linear_tol)
        end if
        if (flag /= 0) then
            if (this%m_sparseSolver%is_custom() .and. flag /= LA_CONVERGENCE_ERROR) &
                err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR, .false.)
            exit
        end if
        if (.not.this%m_sparsePreconditionerStale .and. this%m_sparseReferenceApplications == 0 .and. &
            applications > 0) this%m_sparseReferenceApplications = applications
        ! Refresh only between solves so GMRES sees a fixed preconditioner.
        if (this%m_sparsePreconditionerStale .and. &
            applications > max(12, 2*this%m_sparseReferenceApplications)) then
            call mi_refactor_sparse(this, flag)
            if (flag /= LA_NO_ERROR) exit
        end if

        ! Update the solution
        ynew = ynew + this%m_dir
        if (.not.all(ieee_is_finite(ynew))) exit
        if (norm2(this%m_dir) <= tol * max(1.0d0, norm2(ynew))) then
            converged = .true.
            exit
        end if
        previous_residual = residual
        rebuild = .not.modified
    end do
    call mi_update_jacobian_state(this, h, modified, converged, rebuilt)
    if (.not.converged) this%m_sparsePreconditionerReady = .false.
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_quasi_newton_iteration(this, sys, h, x, ypred, ynew, converged, args, err)
    !! Runs dense good-Broyden iteration with rank-one QR updates. The matrix
    !! and its factors persist across corrector calls and are refreshed when
    !! the residual fails to shrink by the refactor ratio. A new integration,
    !! a dimension change, a scheme change, a sparse solve, or a failed attempt
    !! invalidates them. If a correction reduces the residual by at least 90%
    !! and does not trigger a refresh, the existing factors are retained
    !! without a rank-one update. Otherwise, when an update is applied, the
    !! updated matrix satisfies the latest residual secant equation.
    !! Invalid factors or an exhausted iteration budget return nonconvergence
    !! so the dispatcher can try modified Newton.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: ypred
        !! The N-element array containing the predicted values at x + h.
    real(real64), intent(out), dimension(:) :: ynew
        !! The new estimate of the dependent variables.
    logical, intent(out) :: converged
        !! True if the Newton iteration process converged; else, false.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! An optional argument that can be used to pass information in and
        !! out of the differential equation subroutine.

    ! Local Variables
    integer :: i, j, n, nmax
    real(real64) :: tol, x2, previous_residual, residual
    logical :: refresh, fresh_matrix, small_step

    ! Initialization
    converged = .false.
    n = size(ypred)
    nmax = this%get_newton_step_limit()
    tol = this%get_newton_tolerance()
    if (size(ynew) /= n) error stop DIFFEQ_ARRAY_SIZE_ERROR
    ynew = ypred
    this%m_jacReady = .false.

    ! Workspace Allocations
    if (allocated(this%m_denseRhs)) then
        if (size(this%m_denseRhs) /= n) then
            this%m_broydenReady = .false.
            deallocate( &
                this%m_denseA, &
                this%m_denseRhs, &
                this%m_denseDelta &
            )
        end if
    end if
    if (.not.allocated(this%m_denseRhs)) then
        allocate( &
            this%m_denseA(n,n), &
            this%m_denseRhs(n), &
            this%m_denseDelta(n) &
        )
    end if
    if (allocated(this%m_s)) then
        if (size(this%m_s) /= n) deallocate(this%m_s, this%m_denseRhsOld, this%m_denseDeltaRhs)
    end if
    if (.not.allocated(this%m_s)) allocate(this%m_s(n), this%m_denseRhsOld(n), this%m_denseDeltaRhs(n))
    if (nmax < 1) return

    if (this%m_broydenReady) then
        call this%evaluate_corrector_rhs(sys, h, x + h, ynew, this%m_denseRhs, args = args, err = err)
        if (err%error_flag /= 0) return
        fresh_matrix = .false.
    else
        call this%build_linear_system(sys, h, x + h, ynew, this%m_denseA, this%m_denseRhs, args = args, err = err)
        if (err%error_flag /= 0) return
        if (.not.all(ieee_is_finite(this%m_denseA)) .or. .not.all(ieee_is_finite(this%m_denseRhs))) return
        call qr_factor(this%m_denseA, q = this%m_broydenQ, r = this%m_broydenR)
        call this%log_matrix_factorization()
        this%m_broydenReady = .true.
        fresh_matrix = .true.
    end if
    refresh = .false.
    do j = 1, nmax
        if (refresh) then
            call this%build_linear_system(sys, h, x + h, ynew, this%m_denseA, this%m_denseRhs, args = args, err = err)
            if (err%error_flag /= 0) return
            if (.not.all(ieee_is_finite(this%m_denseA)) .or. .not.all(ieee_is_finite(this%m_denseRhs))) exit
            call qr_factor(this%m_denseA, q = this%m_broydenQ, r = this%m_broydenR)
            call this%log_matrix_factorization()
            fresh_matrix = .true.
        end if
        if (.not.all(ieee_is_finite(this%m_denseRhs))) exit
        if (.not.all(ieee_is_finite(this%m_broydenR)) .or. &
            any([(this%m_broydenR(i,i) == 0.0d0, i = 1, n)])) exit
        previous_residual = norm2(this%m_denseRhs)
        if (.not.ieee_is_finite(previous_residual)) exit
        this%m_denseDeltaRhs = matmul(transpose(this%m_broydenQ), this%m_denseRhs)
        this%m_denseDelta = solve_triangular_system(.true., .false., .true., this%m_broydenR, this%m_denseDeltaRhs)
        if (.not.all(ieee_is_finite(this%m_denseDelta))) exit
        ynew = ynew + this%m_denseDelta
        if (.not.all(ieee_is_finite(ynew))) exit
        small_step = norm2(this%m_denseDelta) <= tol * max(1.0d0, norm2(ynew))
        this%m_denseRhsOld = this%m_denseRhs
        call this%evaluate_corrector_rhs(sys, h, x + h, ynew, this%m_denseRhs, args = args, err = err)
        if (err%error_flag /= 0) return
        if (.not.all(ieee_is_finite(this%m_denseRhs))) exit
        residual = norm2(this%m_denseRhs)
        if (.not.ieee_is_finite(residual)) exit
        refresh = previous_residual > 0.0d0 .and. residual >= this%m_refactorRatio * previous_residual
        ! A stale, badly scaled matrix can give a tiny step without reducing F.
        if (small_step .and. (.not.refresh .or. fresh_matrix)) then
            converged = .true.
            exit
        end if
        if (refresh) cycle
        if (residual <= 0.1d0 * previous_residual) then
            fresh_matrix = .false.
            cycle
        end if
        x2 = dot_product(this%m_denseDelta, this%m_denseDelta)
        if (.not.ieee_is_finite(x2) .or. x2 <= tiny(1.0d0)) exit
        ! The stored right-hand side is -F, so the secant difference is -db.
        this%m_s = (this%m_denseRhsOld - this%m_denseRhs - &
            matmul(this%m_denseA, this%m_denseDelta)) / x2
        if (.not.all(ieee_is_finite(this%m_s))) exit
        call rank1_update(1.0d0, this%m_s, this%m_denseDelta, this%m_denseA)
        call qr_rank1_update(this%m_broydenQ, this%m_broydenR, this%m_s, this%m_denseDelta)
        fresh_matrix = .false.
    end do
    if (.not.converged) this%m_broydenReady = .false.
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_newton_solver(this, sys, h, x, ypred, ynew, converged, args, err)
    !! Solves the corrector using the configured iteration scheme.
    !! Dense Broyden falls back to modified Newton, then full Newton. Modified
    !! Newton falls back to full Newton. Each attempt starts at the predictor
    !! and has its own `get_newton_step_limit()` iteration budget. Sparse
    !! systems use modified Newton in place of Broyden, then full Newton.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: ypred
        !! The N-element array containing the predicted values at x + h.
    real(real64), intent(out), dimension(:) :: ynew
        !! The new estimate of the dependent variables.
    logical, intent(out) :: converged
        !! True if the Newton iteration process converged; else, false.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! An optional argument that can be used to pass information in and
        !! out of the differential equation subroutine.

    if (sys%has_sparse_jacobian()) then
        this%m_broydenReady = .false.
        call this%sparse_correct(sys, h, x, ypred, ynew, converged, args = args, err = err)
        if (err%error_flag /= 0) return
        return
    end if
    select case (this%get_linear_solver_scheme())
    case (DIFFEQ_FULL_NEWTON_SOLVE)
        call mi_newton_iteration(this, sys, h, x, ypred, ynew, converged, .false., args = args, err = err)
        if (err%error_flag /= 0) return
    case (DIFFEQ_QUASI_NEWTON_SOLVE)
        call mi_quasi_newton_iteration(this, sys, h, x, ypred, ynew, converged, args = args, err = err)
        if (err%error_flag /= 0) return
        if (converged) return
        call mi_newton_iteration(this, sys, h, x, ypred, ynew, converged, .true., args = args, err = err)
        if (err%error_flag /= 0) return
        if (.not.converged) call mi_newton_iteration(this, sys, h, x, ypred, ynew, converged, .false., args = args, err = err)
        if (err%error_flag /= 0) return
    case (DIFFEQ_MODIFIED_NEWTON_SOLVE)
        call mi_newton_iteration(this, sys, h, x, ypred, ynew, converged, .true., args = args, err = err)
        if (err%error_flag /= 0) return
        if (.not.converged) call mi_newton_iteration(this, sys, h, x, ypred, ynew, converged, .false., args = args, err = err)
        if (err%error_flag /= 0) return
    end select
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_sparse_newton_solver(this, sys, h, x, ypred, ynew, converged, args, err)
    !! Dispatches sparse modified or full Newton. Broyden is dense-only:
    !! selecting it for a sparse Jacobian starts with modified Newton instead.
    !! A failed modified attempt restarts full Newton at the predictor.
    class(newton_multistep_integrator), intent(inout) :: this
        !! Integrator supplying the sparse corrector equation.
    class(ode_container), intent(inout) :: sys
        !! Model with a sparse Jacobian.
    real(real64), intent(in) :: h, x, ypred(:)
        !! Step size, starting point, and predicted solution.
    real(real64), intent(out) :: ynew(:)
        !! Corrected solution from the last attempt.
    logical, intent(out) :: converged
        !! True if the selected solver or its fallback converged.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! Optional model arguments.

    this%m_broydenReady = .false.
    if (this%m_solveType == DIFFEQ_FULL_NEWTON_SOLVE) then
        call mi_sparse_newton_iteration(this, sys, h, x, ypred, ynew, converged, .false., &
            this%m_adaptiveSparseGmres, args = args, err = err)
        if (err%error_flag /= 0) return
        if (.not.converged .and. this%m_adaptiveSparseGmres) then
            call mi_sparse_newton_iteration(this, sys, h, x, ypred, ynew, converged, .false., .false., &
                args = args, err = err)
            if (err%error_flag /= 0) return
        end if
    else
        call mi_sparse_newton_iteration(this, sys, h, x, ypred, ynew, converged, .true., &
            this%m_adaptiveSparseGmres, args = args, err = err)
        if (err%error_flag /= 0) return
        if (.not.converged) &
            call mi_sparse_newton_iteration(this, sys, h, x, ypred, ynew, converged, .false., .false., &
                args = args, err = err)
        if (err%error_flag /= 0) return
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_evaluate_corrector_rhs(this, sys, h, x, y, b, args, err)
    !! Evaluates the negative corrector residual. Subclasses should override
    !! this to avoid evaluating a Jacobian when the iteration matrix is reused.
    !! The default uses the existing system builder for compatibility.
    class(newton_multistep_integrator), intent(inout) :: this
        !! Integrator supplying the corrector equation.
    class(ode_container), intent(inout) :: sys
        !! Model being integrated.
    real(real64), intent(in) :: h, x, y(:)
        !! Current step size, evaluation point, and iterate.
    real(real64), intent(out) :: b(:)
        !! Negative residual at the supplied iterate.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional, target :: args
        !! Optional model arguments.
    real(real64), allocatable :: a(:,:)
    type(csr_matrix) :: sparse_a

    if (sys%has_sparse_jacobian()) then
        call this%build_sparse_linear_system(sys, h, x, y, sparse_a, b, args = args, err = err)
        if (err%error_flag /= 0) return
    else
        allocate(a(size(y),size(y)))
        call this%build_linear_system(sys, h, x, y, a, b, args = args, err = err)
        if (err%error_flag /= 0) return
    end if
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_linear_solver_scheme(this) result(rst)
    !! Gets the linear solver scheme utilized by the integrator.
    class(newton_multistep_integrator), intent(in) :: this
        !! The newton_multistep_integrator object.
    integer :: rst
        !! The solution scheme utilized.  It is one of the following constants:
        !! `DIFFEQ_FULL_NEWTON_SOLVE`, `DIFFEQ_QUASI_NEWTON_SOLVE`, or
        !! `DIFFEQ_MODIFIED_NEWTON_SOLVE`.
    rst = this%m_solveType
end function

! ---------------------
subroutine mi_set_linear_solver_scheme(this, x)
    !! Sets the linear solver scheme utilized by the integrator.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    integer, intent(in) :: x
        !! The solution scheme utilized.  It is one of the following constants:
        !! `DIFFEQ_FULL_NEWTON_SOLVE`, `DIFFEQ_QUASI_NEWTON_SOLVE`, or
        !! `DIFFEQ_MODIFIED_NEWTON_SOLVE`. Any other value selects modified
        !! Newton. Changing the scheme also discards cached Broyden factors.
    call this%reset_newton_matrix()
    if (x /= DIFFEQ_FULL_NEWTON_SOLVE .and. &
        x /= DIFFEQ_QUASI_NEWTON_SOLVE .and. &
        x /= DIFFEQ_MODIFIED_NEWTON_SOLVE) &
    then
        this%m_solveType = DIFFEQ_MODIFIED_NEWTON_SOLVE
    else
        this%m_solveType = x
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_reset_newton_matrix(this)
    !! Invalidates the retained Broyden approximation. Call before solving a
    !! different problem when using the corrector directly rather than solve.
    class(newton_multistep_integrator), intent(inout) :: this
        !! Integrator whose cached approximation is to be discarded.
    this%m_broydenReady = .false.
    this%m_jacReady = .false.
    this%m_sparsePreconditionerReady = .false.
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_alloc_sparse_workspace(this, n)
    !! Allocates workspace arrays for sparse Newton iteration.
    class(newton_multistep_integrator), intent(inout) :: this
        !! The newton_multistep_integrator object.
    integer, intent(in) :: n
        !! The equation count.

    if (allocated(this%m_rhs)) then
        if (size(this%m_rhs) /= n) then
            deallocate(this%m_rhs)
            allocate(this%m_rhs(n))
            this%m_jacReady = .false.
            this%m_sparsePreconditionerReady = .false.
        end if
    else
        allocate(this%m_rhs(n))
    end if

    if (allocated(this%m_dir)) then
        if (size(this%m_dir) /= n) then
            deallocate(this%m_dir)
            allocate(this%m_dir(n))
        end if
    else
        allocate(this%m_dir(n))
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_evaluate_derivative(this, sys, x, y, dydx, args, err)
    !! Evaluates the derivative that the solution history stores.
    !!
    !! The default implementation simply evaluates the right-hand side, which
    !! is correct whenever the mass matrix is the identity.  An integrator that
    !! requires \(y'\) itself, rather than \(f\), overrides this routine to
    !! resolve the mass matrix.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: x
        !! The value of the independent variable.
    real(real64), intent(in), dimension(:) :: y
        !! An N-element array containing the solution at x.
    real(real64), intent(out), dimension(:) :: dydx
        !! An N-element array where the derivative will be written.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional :: args
        !! An optional argument that can be used to pass information in and out
        !! of the differential equation subroutine.
    call sys%compute_rhs(x, y, dydx, args = args, err = err)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_prepare_for_solve(this)
    !! Performs whatever preparation the integrator requires at the beginning
    !! of an integration.
    !!
    !! The default implementation does nothing.  An integrator that caches a
    !! matrix factorization between steps overrides this routine to discard it,
    !! so that reusing the object with a different model cannot pick up stale
    !! information.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
end subroutine

! ------------------------------------------------------------------------------
pure function mi_get_order(this) result(rst)
    !! Gets the order of the integrator currently in use.
    !!
    !! A variable-order method changes this value as the integration proceeds,
    !! so it reports the order of the most recently attempted step.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    integer :: rst
        !! The order.
    rst = this%m_order
end function

! ------------------------------------------------------------------------------
pure function mi_get_max_order(this) result(rst)
    !! Gets the upper limit on the order of the method.
    !!
    !! The value reported is the limit actually in force, which is the lesser
    !! of any limit requested by the caller and the highest order the method
    !! supports.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    integer :: rst
        !! The order limit.
    rst = this%effective_max_order()
end function

! --------------------
subroutine mi_set_max_order(this, x)
    !! Sets the upper limit on the order of the method.
    !!
    !! The value is constrained to the range supported by the method.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
    integer, intent(in) :: x
        !! The order limit.
    if (x < 1) error stop DIFFEQ_INVALID_INPUT_ERROR
    this%m_maxOrder = min(x, this%get_maximum_supported_order())
end subroutine

! --------------------
pure function mi_effective_max_order(this) result(rst)
    !! Gets the order limit honoring both the user-requested limit and the
    !! highest order the method itself supports.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    integer :: rst
        !! The order limit.
    if (this%m_maxOrder < 1) then
        rst = this%get_maximum_supported_order()
    else
        rst = min(this%m_maxOrder, this%get_maximum_supported_order())
    end if
    rst = max(1, rst)
end function

! ------------------------------------------------------------------------------
pure function mi_get_stored_count(this) result(rst)
    !! Gets the number of previously accepted solution points currently held in
    !! the history.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    integer :: rst
        !! The number of stored points.
    rst = this%m_nHist
end function

! --------------------
pure function mi_get_stored_x(this, i) result(rst)
    !! Gets a stored value of the independent variable, where an index of one
    !! denotes the most recently accepted point.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    integer, intent(in) :: i
        !! The one-based index into the history.
    real(real64) :: rst
        !! The stored value.
    rst = this%m_xHist(i)
end function

! --------------------
pure function mi_get_stored_y(this, i) result(rst)
    !! Gets a stored solution vector, where an index of one denotes the most
    !! recently accepted point.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    integer, intent(in) :: i
        !! The one-based index into the history.
    real(real64), allocatable, dimension(:) :: rst
        !! The stored solution.
    rst = this%m_yHist(:,i)
end function

! --------------------
pure function mi_get_stored_f(this, i) result(rst)
    !! Gets a stored derivative vector, where an index of one denotes the most
    !! recently accepted point.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    integer, intent(in) :: i
        !! The one-based index into the history.
    real(real64), allocatable, dimension(:) :: rst
        !! The stored derivative.
    rst = this%m_fHist(:,i)
end function

! ------------------------------------------------------------------------------
pure subroutine mi_copy_stored_y(this, i, y)
    !! Copies the indexed solution without allocating a function result.
    class(multistep_integrator), intent(in) :: this
        !! Integrator containing the solution history.
    integer, intent(in) :: i
        !! One-based history index, with the most recent point first.
    real(real64), intent(out) :: y(:)
        !! Destination with one entry per state.
    if (i < 1 .or. i > this%m_nHist) error stop DIFFEQ_INVALID_INPUT_ERROR
    if (size(y) /= size(this%m_yHist,1)) error stop DIFFEQ_ARRAY_SIZE_ERROR
    y = this%m_yHist(:,i)
end subroutine

pure subroutine mi_copy_stored_f(this, i, f)
    !! Copies the indexed derivative without allocating a function result.
    class(multistep_integrator), intent(in) :: this
        !! Integrator containing the derivative history.
    integer, intent(in) :: i
        !! One-based history index, with the most recent point first.
    real(real64), intent(out) :: f(:)
        !! Destination with one entry per state.
    if (i < 1 .or. i > this%m_nHist) error stop DIFFEQ_INVALID_INPUT_ERROR
    if (size(f) /= size(this%m_fHist,1)) error stop DIFFEQ_ARRAY_SIZE_ERROR
    f = this%m_fHist(:,i)
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_reset_history(this)
    !! Clears the stored solution history.
    !!
    !! The integrator restarts at first order the next time it is used.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
    call this%invalidate_dense_output()
    this%m_nHist = 0
    this%m_order = 1
    this%m_stepsAtOrder = 0
end subroutine

! --------------------
subroutine mi_init_history(this, neqn)
    !! Allocates storage for the solution history.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
    integer, intent(in) :: neqn
        !! The number of equations being integrated.

    ! Local Variables
    integer :: nmax

    ! Room is required for the highest usable order plus the additional points
    ! the order controller needs in order to test one order higher.
    nmax = this%effective_max_order() + 3
    if (allocated(this%m_xHist)) then
        if (size(this%m_yHist, 1) == neqn .and. &
            size(this%m_xHist) == nmax) return
        deallocate(this%m_xHist)
        deallocate(this%m_yHist)
        deallocate(this%m_fHist)
    end if
    allocate(this%m_xHist(nmax), source = 0.0d0)
    allocate(this%m_yHist(neqn, nmax), source = 0.0d0)
    allocate(this%m_fHist(neqn, nmax), source = 0.0d0)
end subroutine

! --------------------
subroutine mi_push_history(this, x, y, f)
    !! Stores a newly accepted solution point at the front of the history.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
    real(real64), intent(in) :: x
        !! The independent variable value.
    real(real64), intent(in), dimension(:) :: y
        !! The solution at x.
    real(real64), intent(in), dimension(:) :: f
        !! The derivative at x.

    ! Local Variables
    integer :: i, nmax

    ! Process
    nmax = size(this%m_xHist)
    do i = min(this%m_nHist, nmax - 1), 1, -1
        this%m_xHist(i+1) = this%m_xHist(i)
        this%m_yHist(:,i+1) = this%m_yHist(:,i)
        this%m_fHist(:,i+1) = this%m_fHist(:,i)
    end do
    this%m_xHist(1) = x
    this%m_yHist(:,1) = y
    this%m_fHist(:,1) = f
    this%m_nHist = min(this%m_nHist + 1, nmax)
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_interpolate(this, x, y)
    !! Interpolates the stored solution history to the requested value of the
    !! independent variable.
    !!
    !! The polynomial passing through the most recently accepted points is the
    !! same polynomial on which the method itself is based, so dense output
    !! carries the accuracy of the current order and costs no additional
    !! function evaluations.
    class(multistep_integrator), intent(in) :: this
        !! The multistep_integrator object.
    real(real64), intent(in) :: x
        !! The value of the independent variable at which to compute the
        !! interpolation.
    real(real64), intent(out), dimension(:) :: y
        !! An N-element array where the interpolated solution is written.

    ! Local Variables
    integer :: np
    real(real64), allocatable, dimension(:,:) :: dd

    ! Input Checking
    if (this%m_nHist < 1) error stop DIFFEQ_INVALID_OPERATION_ERROR
    if (size(y) /= size(this%m_yHist, 1)) error stop DIFFEQ_ARRAY_SIZE_ERROR

    ! Process
    np = min(this%m_order + 1, this%m_nHist)
    if (np == 1) then
        y = this%m_yHist(:,1)
        return
    end if
    allocate(dd(size(y), np))
    call newton_divided_differences(this%m_xHist(1:np), &
        this%m_yHist(:,1:np), dd)
    call evaluate_newton_polynomial(this%m_xHist(1:np), dd, x, y)
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_cache_dense(this, x_start, x_end)
    class(multistep_integrator), intent(inout) :: this
    real(real64), intent(in) :: x_start, x_end
    integer :: np, n
    np = min(this%m_order + 1, this%m_nHist)
    n = size(this%m_yHist, 1)
    if (allocated(this%m_denseDifferences)) then
        if (size(this%m_denseDifferences, 1) /= n .or. &
            size(this%m_denseDifferences, 2) < np) deallocate(this%m_denseDifferences, this%m_denseNodes)
    end if
    if (.not.allocated(this%m_denseDifferences)) allocate( &
        this%m_denseDifferences(n,size(this%m_xHist)), this%m_denseNodes(size(this%m_xHist)))
    this%m_denseCount = np
    this%m_denseNodes(1:np) = this%m_xHist(1:np)
    call newton_divided_differences(this%m_denseNodes(1:np), &
        this%m_yHist(:,1:np), this%m_denseDifferences(:,1:np))
    call this%set_dense_interval(x_start, x_end, n)
end subroutine

subroutine mi_dense_output(this, x, y)
    class(multistep_integrator), intent(in) :: this
    real(real64), intent(in) :: x
    real(real64), intent(out) :: y(:)
    call evaluate_newton_polynomial(this%m_denseNodes(1:this%m_denseCount), &
        this%m_denseDifferences(:,1:this%m_denseCount), x, y)
end subroutine

! ------------------------------------------------------------------------------
pure subroutine newton_divided_differences(x, y, d)
    !! Computes the Newton divided-difference coefficients of the polynomial
    !! interpolating the supplied points.
    !!
    !! The resulting coefficients define
    !! \[
    !! P(t) = d_1 + d_2 (t - x_1) + d_3 (t - x_1)(t - x_2) + \cdots
    !! \]
    !! Divided differences are symmetric in their arguments, so the nodes need
    !! not be sorted.  Storing them most-recent-first keeps the terms of the
    !! extrapolation in decreasing order of significance.
    real(real64), intent(in), dimension(:) :: x
        !! An M-element array containing the interpolation nodes.
    real(real64), intent(in), dimension(:,:) :: y
        !! An N-by-M matrix whose columns contain the values at each node.
    real(real64), intent(out), dimension(:,:) :: d
        !! An N-by-M matrix where the coefficients will be written.

    ! Local Variables
    integer :: i, j, m

    ! Process
    m = size(x)
    d(:,1:m) = y(:,1:m)
    do j = 1, m - 1
        do i = m, j + 1, -1
            d(:,i) = (d(:,i) - d(:,i-1)) / (x(i) - x(i-j))
        end do
    end do
end subroutine

! --------------------
pure subroutine evaluate_newton_polynomial(x, d, xi, y)
    !! Evaluates a polynomial stored in Newton divided-difference form.
    real(real64), intent(in), dimension(:) :: x
        !! An M-element array containing the interpolation nodes.
    real(real64), intent(in), dimension(:,:) :: d
        !! An N-by-M matrix containing the divided-difference coefficients.
    real(real64), intent(in) :: xi
        !! The value at which to evaluate the polynomial.
    real(real64), intent(out), dimension(:) :: y
        !! An N-element array where the result will be written.

    ! Local Variables
    integer :: i, m

    ! Process
    m = size(x)
    y = d(:,m)
    do i = m - 1, 1, -1
        y = d(:,i) + (xi - x(i)) * y
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_adjust_order_step(this, yprev, ynew, ek, h)
    !! Selects the order and step size to use for the next step.
    !!
    !! The order is chosen by asking which of the neighboring orders would
    !! permit the largest step, and the step size then follows from the error
    !! estimate belonging to the order selected.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
    real(real64), intent(in), dimension(:) :: yprev
        !! The solution at the beginning of the step just accepted.
    real(real64), intent(in), dimension(:) :: ynew
        !! The solution at the end of the step just accepted.
    real(real64), intent(in) :: ek
        !! The scaled error norm of the step just accepted.
    real(real64), intent(inout) :: h
        !! On input, the step size just used.  On output, the step size to
        !! attempt next.

    ! Local Variables
    integer :: k, kmax, kbest, mmax, n
    real(real64) :: ekc, ekm1, ekp1, r, rbest, safe

    ! Initialization
    n = size(ynew)
    k = this%m_order
    kmax = this%effective_max_order()
    safe = this%get_step_size_factor()
    ekc = ek
    ekm1 = -1.0d0
    ekp1 = -1.0d0

    ! Build the divided-difference table over the accepted history.  The table
    ! supplies the local error the method would have committed had a
    ! neighboring order been used, and that is what drives the order selection.
    ! Every candidate is measured the same way so that the comparison between
    ! them is not distorted by the differing constants of each order.
    mmax = min(this%m_nHist, k + 3)
    if (mmax >= 2) then
        if (allocated(this%m_orderError)) then
            if (size(this%m_orderError) /= n .or. size(this%m_orderDifferences,2) < mmax) &
                deallocate(this%m_orderError, this%m_orderDifferences)
        end if
        if (.not.allocated(this%m_orderError)) allocate(this%m_orderError(n), &
            this%m_orderDifferences(n,size(this%m_xHist)))
        call newton_divided_differences(this%m_xHist(1:mmax), &
            this%m_yHist(:,1:mmax), this%m_orderDifferences(:,1:mmax))

        if (mmax >= k + 2) then
            call history_difference(this%m_xHist, this%m_orderDifferences, k + 1, this%m_orderError)
            this%m_orderError = this%get_truncation_constant(k) * this%m_orderError
            ekc = this%compute_error_norm(yprev, ynew, this%m_orderError)
        end if

        if (k > 1 .and. mmax >= k + 1) then
            call history_difference(this%m_xHist, this%m_orderDifferences, k, this%m_orderError)
            this%m_orderError = this%get_truncation_constant(k - 1) * this%m_orderError
            ekm1 = this%compute_error_norm(yprev, ynew, this%m_orderError)
        end if

        if (k < kmax .and. mmax >= k + 3) then
            call history_difference(this%m_xHist, this%m_orderDifferences, k + 2, this%m_orderError)
            this%m_orderError = this%get_truncation_constant(k + 1) * this%m_orderError
            ekp1 = this%compute_error_norm(yprev, ynew, this%m_orderError)
        end if
    end if

    ! Select whichever order permits the largest step
    kbest = k
    rbest = step_ratio(ekc, k)
    if (ekm1 >= 0.0d0) then
        r = step_ratio(ekm1, k - 1)
        if (r > rbest) then
            rbest = r
            kbest = k - 1
        end if
    end if

    ! An increase in order is considered only once the current order has proven
    ! itself, which keeps the method from chasing transients.
    if (ekp1 >= 0.0d0 .and. this%m_stepsAtOrder >= k + 1) then
        r = step_ratio(ekp1, k + 1)
        if (r > rbest) then
            rbest = r
            kbest = k + 1
        end if
    end if

    ! A formula of order k relates k + 1 points, and the predictor that
    ! accompanies it must extrapolate an equal number, so the order is held to
    ! one less than the number of points on hand.
    kbest = max(1, min(kbest, kmax, this%m_nHist - 1))
    if (kbest == this%m_order) then
        this%m_stepsAtOrder = this%m_stepsAtOrder + 1
    else
        this%m_order = kbest
        this%m_stepsAtOrder = 0
    end if

    ! Apply the step size ratio.  Modest changes are suppressed because the
    ! stability of a multi-step formula degrades when the spacing of the
    ! history it interpolates is disturbed without cause.
    r = safe * rbest
    if (r < 1.0d0) then
        r = max(r, 1.0d-1)
    else if (r < 2.0d0) then
        r = 1.0d0
    else
        r = min(r, 1.0d1)
    end if
    h = r * h

contains
    pure function step_ratio(e, korder) result(rst)
        !! Estimates the factor by which the step size could change were the
        !! given order used.
        real(real64), intent(in) :: e
        integer, intent(in) :: korder
        real(real64) :: rst
        rst = (1.0d0 / max(e, min_error))**(1.0d0 / (korder + 1.0d0))
    end function

    pure subroutine history_difference(xh, dtab, m, rst)
        !! Forms the difference between the accepted solution and the value a
        !! degree m-1 extrapolation of the preceding points would have given.
        real(real64), intent(in), dimension(:) :: xh
        real(real64), intent(in), dimension(:,:) :: dtab
        integer, intent(in) :: m
        real(real64), intent(out), dimension(:) :: rst
        integer :: i
        real(real64) :: p
        p = 1.0d0
        do i = 2, m + 1
            p = p * (xh(1) - xh(i))
        end do
        rst = dtab(:,m+1) * p
    end subroutine
end subroutine

! ------------------------------------------------------------------------------
subroutine mi_ode_solver(this, sys, x, iv, store_iv, err, args)
    !! Solves the supplied system of ODE's.
    !!
    !! The integration is driven by a predictor-corrector cycle.  Each step
    !! extrapolates the solution history to form a prediction, refines that
    !! prediction with Newton iteration on the implicit formula, and compares
    !! the two to estimate the local error.  A step whose error satisfies the
    !! requested tolerances is accepted and appended to the history; otherwise
    !! it is retried on a shorter step.
    class(multistep_integrator), intent(inout) :: this
        !! The multistep_integrator object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in), dimension(:) :: x
        !! An array of independent variable values at which to return the
        !! solution to the ODE's.  If only two values are supplied, the
        !! solution is returned at every successful integration step.
    real(real64), intent(in), dimension(:) :: iv
        !! An array containing the initial values for each ODE.
    logical, intent(in), optional :: store_iv
        !! An optional input that determines whether or not the 
        !! initial values are stored as part of the output.  The
        !! default is true such that the initial values are stored;
        !! however, set to false to avoid storing the initial values.
        !! This can be useful in cases of event detection where a 
        !! restart of the integrator is desired.
    class(*), intent(in), optional, target :: args
        !! An optional argument that can be used to pass information
        !! in and out of the differential equation subroutine.
    type(ode_callback_error), intent(out), optional :: err
        !! Callback, minimum-step, or step-limit status; omitted status causes
        !! failures to stop execution.

    ! Local Variables
    logical :: dense, need_dense, converged, forward, find_events, &
        event_found
    integer :: i, j, n, neqn, nsteps, k, nfail, nevents
    real(real64) :: h, xo, xn, xmax, e, minstep, xe
    type(ode_callback_error) :: status

    ! Initialization
    n = size(x)
    status = ode_callback_error()
    if (present(err)) err = status
    call this%invalidate_dense_output()
    nevents = sys%get_event_equation_count()
    find_events = sys%get_is_ode_event_function_defined() .and. nevents > 0
    call this%set_integration_successful(.false.)

    ! Input Checking
    if (n < 2) error stop DIFFEQ_ARRAY_SIZE_ERROR
    if (.not.sys%get_is_ode_defined()) error stop DIFFEQ_MISSING_ARGUMENT_ERROR

    ! Ensure interpolation is enabled if we're solving for events as well
    if (find_events) call this%set_dense_output_enabled(.true.)

    ! Additional Initialization
    neqn = size(iv)
    xo = x(1)
    xmax = x(n)
    forward = xmax >= xo
    j = 2
    dense = (n > 2)
    nsteps = this%get_step_limit()
    minstep = this%get_minimum_step_size()
    nfail = 0

    ! Reuse integration buffers across solves of the same size.
    if (allocated(this%m_solveF)) then
        if (size(this%m_solveF) /= neqn) deallocate(this%m_solveF, this%m_solveY, this%m_solveYn, &
            this%m_solveFn, this%m_solveFnew, this%m_solveYpred, this%m_solveYerr, this%m_solveYi, this%m_solveYe)
    end if
    if (.not.allocated(this%m_solveF)) allocate(this%m_solveF(neqn), this%m_solveY(neqn), &
        this%m_solveYn(neqn), this%m_solveFn(neqn), this%m_solveFnew(neqn), this%m_solveYpred(neqn), &
        this%m_solveYerr(neqn), this%m_solveYi(neqn), this%m_solveYe(neqn))
    associate(f => this%m_solveF, y => this%m_solveY, yn => this%m_solveYn, fn => this%m_solveFn, &
        fnew => this%m_solveFnew, ypred => this%m_solveYpred, yerr => this%m_solveYerr, &
        yi => this%m_solveYi, ye => this%m_solveYe)

    ! The method restarts at first order.  A first-order formula needs no
    ! history beyond the initial condition, so no starting procedure and no
    ! consistent initial derivative are required.
    call this%reset_history()
    select type (this)
    class is (newton_multistep_integrator)
        call this%reset_newton_matrix()
    end select
    call this%prepare_for_solve()
    call this%initialize_history(neqn)
    y = iv

    ! Estimate an initial step size
    !
    ! Outputs:
    ! - f: Value of the derivatives at xo
    ! - h: Initial step size estimate
    call this%estimate_inital_step_size(sys, xo, xmax, iv, f, h, args = args, err = status)
    if (status%error_flag /= 0) goto 900

    ! Seed the history
    call this%evaluate_derivative(sys, xo, y, f, args = args, err = status)
    if (status%error_flag /= 0) goto 900
    call this%push_history(xo, y, f)

    ! Store the initial conditions
    if (present(store_iv)) then
        if (store_iv) call this%append_to_buffer(xo, y)
    else
        call this%append_to_buffer(xo, y)
    end if

    ! Cycle until integration is complete
    do i = 1, nsteps
        call this%invalidate_dense_output()
        ! The order can never exceed what the stored history will support
        this%m_order = max(1, min(this%m_order, this%m_nHist - 1))
        k = this%m_order

        ! Do not overshoot the end of the integration range if the solver has
        ! been asked to terminate on it exactly
        if (.not.this%get_allow_overshoot()) then
            if ((xmax - x(1)) * (xo + h - xmax) > 0.0d0) then
                h = xmax - xo
            end if
        end if

        ! Predict, then correct
        call this%predictor(sys, h, xo, y, f, ypred, fn, args = args, err = status)
        if (status%error_flag /= 0) goto 900
        call this%correct(sys, h, xo, ypred, yn, converged, args = args, err = status)
        if (status%error_flag /= 0) goto 900

        if (.not.converged) then
            ! A failure of the corrector is a statement about the step size
            ! rather than about the accuracy of the result, so retry on a
            ! shorter step and fall back to the most robust order if failures
            ! persist.
            nfail = nfail + 1
            this%m_stepsAtOrder = 0
            h = 2.5d-1 * h
            if (nfail >= 3) this%m_order = 1
            if (abs(h) < minstep) then
                status = ode_callback_error(DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR, .false.)
                goto 900
            end if
            call this%log_failed_step()
            cycle
        end if

        ! The difference between the corrected and predicted solutions is
        ! proportional to the local truncation error of the formula
        yerr = this%get_error_constant(k) * (yn - ypred)
        e = this%compute_error_norm(y, yn, yerr)

        ! The negated test also rejects a step whose error is not a number,
        ! which is how a non-stiff corrector announces that it has diverged.
        if (.not.(e <= 1.0d0)) then
            ! Reject the step and try again on a shorter one
            nfail = nfail + 1
            this%m_stepsAtOrder = 0
            if (e <= huge(e)) then
                h = h * max(1.0d-1, min(5.0d-1, this%get_step_size_factor() * &
                    (1.0d0 / max(e, min_error))**(1.0d0 / (k + 1.0d0))))
            else
                h = 2.5d-1 * h
            end if
            if (nfail >= 3) this%m_order = 1
            if (abs(h) < minstep) then
                status = ode_callback_error(DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR, .false.)
                goto 900
            end if
            call this%log_failed_step()
            cycle
        end if

        ! The step was successful
        nfail = 0
        xn = xo + h
        call this%evaluate_derivative(sys, xn, yn, fnew, args = args, err = status)
        if (status%error_flag /= 0) goto 900
        call this%push_history(xn, yn, fnew)
        need_dense = dense .or. this%get_dense_output_enabled() .or. &
            ((xmax - x(1)) * (xn - xmax) > 0.0d0)
        if (need_dense) call this%cache_dense_output(xo, xn)
        call this%log_successful_step()
        if (associated(sys%status_update)) then
            call sys%status_update(ode_integration_status(xn, h, e, k))
        end if

        ! Detect events
        if (find_events) then
            event_found = this%event_solver%find_event(sys, &
                this, nevents, xo, y, xn, yn, xe, ye, args = args, err = status)
            if (status%error_flag /= 0) then
                call this%invalidate_dense_output()
                goto 900
            end if
            if (event_found) then
                if (dense) then
                    interp_event : do while (j <= n .and. &
                        ((forward .and. x(j) < xe) .or. &
                        (.not.forward .and. x(j) > xe)))
                        call this%evaluate_dense(x(j), yi)
                        call this%append_to_buffer(x(j), yi)
                        j = j + 1
                    end do interp_event
                end if
                call this%append_to_buffer(xe, ye)
                call this%set_integration_successful(.true.)
                return
            end if
        end if

        ! Store the results
        if (dense) then
            ! Interpolate to each requested point falling within this step
            interp : do while (j <= n .and. &
                ((forward .and. x(j) <= xn) .or. &
                (.not.forward .and. x(j) >= xn)))
                call this%evaluate_dense(x(j), yi)
                call this%append_to_buffer(x(j), yi)
                j = j + 1
                if (j > n) exit interp
            end do interp
        else if ((xmax - x(1)) * (xn - xmax) > 0.0d0) then
            ! The step carried past the end of the range, so report the
            ! solution interpolated back onto the requested end point
            if (j <= n) then
                call this%evaluate_dense(xmax, yi)
                call this%append_to_buffer(xmax, yi)
            end if
        else
            ! Report every successful step
            call this%append_to_buffer(xn, yn)
        end if

        ! Are we done?
        if ((xmax - x(1)) * (xn - xmax) >= 0.0d0) then
            call this%set_integration_successful(.true.)
            return
        end if

        ! Choose the order and step size for the next step
        call this%adjust_order_and_step(y, yn, e, h)
        if (abs(h) > this%get_maximum_step_size()) then
            h = sign(this%get_maximum_step_size(), h)
        end if
        if (abs(h) < minstep) then
            status = ode_callback_error(DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR, .false.)
            goto 900
        end if

        ! Update for the next step
        xo = xn
        y = yn
        f = fnew
    end do

    ! If we're here, the solver has run out of allowable steps
    status = ode_callback_error(DIFFEQ_ITERATION_COUNT_EXCEEDED_ERROR, .false.)
    goto 900
    end associate
    return
900 continue
    if (present(err)) then
        err = status
    else
        error stop status%error_flag
    end if
end subroutine

! ------------------------------------------------------------------------------
end module