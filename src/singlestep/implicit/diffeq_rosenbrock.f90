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

module diffeq_rosenbrock
    use iso_fortran_env
    use diffeq_base
    use diffeq_singlestep
    use diffeq_errors
    use linalg
    use diffeq_dense_workspace, only : dense_solver_workspace
    use diffeq_sparse_workspace, only : sparse_solver_workspace, sparse_preconditioner, sparse_linear_solver
    use linalg_errors, only : LA_NO_ERROR, LA_CONVERGENCE_ERROR
    implicit none
    private 
    public :: rosenbrock
    public :: sparse_preconditioner

    type, extends(single_step_integrator) :: rosenbrock
        !! A fourth-order Rosenbrock integrator for stiff systems.
        !!
        !! Instead of solving a nonlinear equation at every stage, the method
        !! reuses one factored linear system based on the Jacobian
        !! \( J = \partial f / \partial y \).  Without a mass matrix, the
        !! factored matrix is
        !! \[
        !! A = \frac{1}{\gamma h}I - J,
        !! \]
        !! while a user-supplied mass matrix produces
        !! \[
        !! A = \frac{1}{\gamma h}M - J.
        !! \]
        !! The method is appropriate for stiff problems where explicit
        !! Runge--Kutta methods would require prohibitively small steps.
        !! A mass matrix may be constant or state-dependent; state-dependent
        !! matrices are recomputed as needed.  Step sizes are selected by the
        !! Rosenbrock-specific controller rather than the inherited PI
        !! controller. Dense iteration matrices use pivoted LU with a
        !! rank-revealing QR fallback. A supplied sparse Jacobian selects CSR
        !! GMRES with ILUT by default; a sparse mass matrix must be constant
        !! in both x and y. Sparse systems have no rank-revealing fallback.
        real(real64), private, allocatable, dimension(:,:) :: jac
            ! The Jacobian matrix.
        real(real64), private, allocatable, dimension(:,:) :: mass
            ! The mass matrix.
        type(dense_solver_workspace), private, allocatable :: m_linear, m_massLinear
            !! Independent workspaces for the stage and mass-derivative systems.
        type(sparse_solver_workspace), private :: m_sparseLinear
        type(csr_matrix), private :: m_sparseJac, m_sparseMass, m_sparseA
        logical, private :: m_sparse = .false., m_sparseMassEnabled = .false.
        logical, private :: m_sparsePreconditionerReady = .false., m_sparsePreconditionerStale = .false.
        logical, private :: m_reuseSparsePreconditioner = .false., m_customPreconditioner = .false.
        integer, private :: m_sparseReferenceApplications = 0
        logical, private :: m_massComputed = .false.
            ! True if the mass matrix has been computed; else, false.
        real(real64), private, allocatable, dimension(:) :: dfdx
            ! N-element array of df/dx
        real(real64), private, allocatable, dimension(:,:) :: a
            ! System matrix.
        real(real64), private, allocatable :: m_rhs(:), m_derivative(:), m_state(:), m_massPerturbed(:,:)
            !! Reusable stage RHS and finite-difference mass-derivative scratch.
        real(real64), private, allocatable, dimension(:) :: rc1
            ! Interpolation coefficient array.
        real(real64), private, allocatable, dimension(:) :: rc2
            ! Interpolation coefficient array.
        real(real64), private, allocatable, dimension(:) :: rc3
            ! Interpolation coefficient array.
        real(real64), private, allocatable, dimension(:) :: rc4
            ! Interpolation coefficient array.
        logical, private :: m_firstStep = .true.
            ! True if the integrator is on its first step; else, false.
        logical, private :: m_rejectStep = .false.
            ! True if the previous step was rejected; else, false.
        real(real64), private :: m_hOld = 0.0d0
            ! The previous step size.
    contains
        procedure, public :: solve => rbrk_solve
        procedure, private :: initialize_matrices => rbrk_init_matrices
            !! Allocates internal storage for the system matrices.
        procedure, private :: initialize_interp => rbrk_init_interp
            !! Initializes private storage for the interpolation process.
        procedure, private :: solve_stage => rbrk_solve_stage
        procedure, public :: get_sparse_parallel_work => rbrk_get_sparse_parallel_work
            !! Gets the ILUT triangular-solve parallel work threshold.
        procedure, public :: set_sparse_parallel_work => rbrk_set_sparse_parallel_work
            !! Sets the nonnegative ILUT triangular-solve parallel work threshold.
        procedure, public :: get_sparse_ilu_drop_tolerance => rbrk_get_sparse_ilu_drop_tolerance
            !! Gets the ILUT drop tolerance.
        procedure, public :: set_sparse_ilu_drop_tolerance => rbrk_set_sparse_ilu_drop_tolerance
            !! Sets the finite, nonnegative ILUT drop tolerance.
        procedure, public :: get_sparse_gmres_tolerance => rbrk_get_sparse_gmres_tolerance
            !! Gets the GMRES relative residual tolerance.
        procedure, public :: set_sparse_gmres_tolerance => rbrk_set_sparse_gmres_tolerance
            !! Sets the GMRES relative residual tolerance, in [epsilon, 1).
        procedure, public :: get_sparse_solver => rbrk_get_sparse_solver
            !! Gets the sparse linear solver selection.
        procedure, public :: set_sparse_solver => rbrk_set_sparse_solver
            !! Selects sparse direct, GMRES/ILUT, GMRES/AMG, or optional PARDISO.
        procedure, public :: set_custom_sparse_solver => rbrk_set_custom_sparse_solver
            !! Transfers ownership of a custom sparse linear solver.
        procedure, public :: clear_custom_sparse_solver => rbrk_clear_custom_sparse_solver
            !! Restores the selected built-in sparse solver.
        procedure, public :: has_custom_sparse_solver => rbrk_has_custom_sparse_solver
            !! Reports whether a custom sparse solver is installed.
        procedure, public :: get_sparse_linear_tolerance => rbrk_get_sparse_gmres_tolerance
        procedure, public :: set_sparse_linear_tolerance => rbrk_set_sparse_gmres_tolerance
        procedure, public :: get_sparse_preconditioner_reuse => rbrk_get_sparse_preconditioner_reuse
            !! Gets whether preconditioners can be reused across matrix changes.
        procedure, public :: set_sparse_preconditioner_reuse => rbrk_set_sparse_preconditioner_reuse
            !! Enables or disables reuse across matrix changes; disabled by default.
        procedure, public :: set_sparse_preconditioner => rbrk_set_sparse_preconditioner
            !! Borrows a user-owned sparse GMRES preconditioner.
        procedure, public :: clear_sparse_preconditioner => rbrk_clear_sparse_preconditioner
            !! Restores the selected built-in GMRES preconditioner.
        procedure, public :: pre_step_action => rbrk_form_matrix
            !! Constructs the system matrix.
        procedure, public :: attempt_step => rbrk_attempt_step
            !! Attempts an integration step for this integrator.
        procedure, public :: post_step_action => rbrk_set_up_interp
            !! Sets up the interpolation process as the post-step action.
        procedure, public :: interpolate => rbrk_interp
            !! Performs the interpolation.
        procedure, public :: get_order => rbrk_get_order
            !! Gets the order of the integrator.
        procedure, public :: get_is_fsal => rbrk_get_is_fsal
            !! Gets a logical parameter stating if this is a first-same-as-last
            !! (FSAL) integrator.
        procedure, public :: get_stage_count => rbrk_get_stage_count
            !! Gets the stage count for this integrator.
        procedure, public :: estimate_next_step_size => rbrk_next_step
            !! Estimates the next step size.
    end type

contains
! ------------------------------------------------------------------------------
subroutine rbrk_solve(this, sys, x, iv, store_iv, err, args)
    class(rosenbrock), intent(inout) :: this
        !! The rosenbrock object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in), dimension(:) :: x
        !! An array of independent variable values at which to return the 
        !! the solution to the ODE's.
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

    this%m_massComputed = .false.
    this%m_firstStep = .true.
    this%m_rejectStep = .false.
    this%m_hOld = 0.0d0
    this%m_sparsePreconditionerReady = .false.
    this%m_sparsePreconditionerStale = .false.
    this%m_sparseReferenceApplications = 0
    call ssi_ode_solver(this, sys, x, iv, store_iv = store_iv, err = err, args = args)
end subroutine

! ------------------------------------------------------------------------------
subroutine rbrk_form_matrix(this, prevs, sys, h, x, y, f, args, err)
    use diffeq_rosenbrock_constants
    !! Constructs \( A = \frac{1}{\gamma h} M - J \) and prepares the
    !! selected dense or sparse stage solver.
    class(rosenbrock), intent(inout) :: this
        !! The rosenbrock object.
    logical, intent(in) :: prevs
        !! Defines the status of the previous step.  The value is true if the
        !! previous step was successful; else, false if the previous step 
        !! failed.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: y
        !! An N-element array containing the current solution at x.
    real(real64), intent(in), dimension(:) :: f
        !! An N-element array containing the values of the derivatives at x.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional :: args
        !! An optional argument that can be used to pass information
        !! in and out of the differential equation subroutine.

    ! Local Variables
    integer :: i, n, flag
    logical :: usemass, massDependent, sparse, sparseMass, reused
    real(real64) :: fac
    
    ! Initialization
    n = size(y)
    err = ode_callback_error()
    sparse = sys%has_sparse_jacobian()
    sparseMass = sys%has_sparse_mass_matrix()
    usemass = sys%has_mass_matrix()
    massDependent = sys%get_is_mass_matrix_dependent()
    if ((sparse .and. sparseMass .and. massDependent) .or. &
        (sparse .and. usemass .and. .not.sparseMass) .or. &
        (.not.sparse .and. sparseMass .and. .not.usemass)) then
        err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR, .false.)
        return
    end if
    sparseMass = sparse .and. sparseMass
    if (sparse) usemass = .false.
    call this%initialize_matrices(n, usemass, sparse)
    this%m_sparseMassEnabled = sparseMass

    ! Compute the Jacobian matrix - only need to update if the previous step
    ! was successful
    if (prevs) then
        if (sparse) then
            call sys%compute_sparse_jacobian(x, y, this%m_sparseJac, args = args, err = err)
        else
            call sys%compute_jacobian(x, y, this%jac, args = args, err = err)
            call this%log_function_evaluation(sys%get_jacobian_function_evaluations())
        end if
        call this%log_jacobian_evaluation()
        if (err%error_flag /= 0) return
        if (sparse) then
            flag = rbrk_validate_sparse_matrix(this%m_sparseJac, n)
            if (flag /= 0) then
                err = ode_callback_error(flag, .false.)
                return
            end if
        end if

        ! Compute the mass matrix
        if (sparseMass) then
            if (.not.this%m_massComputed) then
                call sys%compute_sparse_mass_matrix(x, y, this%m_sparseMass, args = args, err = err)
                if (err%error_flag /= 0) return
                flag = rbrk_validate_sparse_matrix(this%m_sparseMass, n)
                if (flag /= 0) then
                    err = ode_callback_error(flag, .false.)
                    return
                end if
                this%m_massComputed = .true.
            end if
        else if (usemass) then
            if (.not.this%m_massComputed .or. &
                massDependent) &
            then
                call sys%compute_mass_matrix(x, y, this%mass, args = args, err = err)
                if (err%error_flag /= 0) return
                this%m_massComputed = .true.
            end if
        end if
    end if

    if (usemass .and. massDependent) then
        fac = sys%get_finite_difference_step()
        if (.not.allocated(this%m_massPerturbed)) then
            allocate(this%m_massPerturbed(n,n), this%m_derivative(n), this%m_state(n))
        end if
        call this%m_massLinear%factor(this%mass, flag, qr_only = .true.)
        if (flag /= 0) error stop DIFFEQ_INVALID_OPERATION_ERROR
        call this%m_massLinear%solve(f, this%m_derivative, flag)
        if (flag /= 0) error stop DIFFEQ_INVALID_OPERATION_ERROR
        if (prevs) then
            do i = 1, n
                this%m_state = y
                this%m_state(i) = this%m_state(i) + fac
                call sys%compute_mass_matrix(x, this%m_state, this%m_massPerturbed, args = args, err = err)
                if (err%error_flag /= 0) return
                this%jac(:,i) = this%jac(:,i) - &
                    matmul((this%m_massPerturbed - this%mass) / fac, this%m_derivative)
            end do
        end if
    end if

    ! Form the system matrix, and then factor it accordingly
    fac = 1.0d0 / (gam * h)
    if (sparse) then
        if (sparseMass) then
            this%m_sparseA = fac * this%m_sparseMass - this%m_sparseJac
        else
            this%m_sparseA = diag_to_csr([(fac, i = 1, n)]) - this%m_sparseJac
        end if
    else if (usemass) then
        this%a = fac * this%mass - this%jac
    else
        this%a = -this%jac
        do i = 1, n
            this%a(i,i) = this%a(i,i) + fac
        end do
    end if

    ! Factor the equations
    if (sparse) then
        if ((this%m_sparseLinear%is_iterative() .or. this%m_sparseLinear%is_custom()) .and. &
            this%m_reuseSparsePreconditioner .and. &
            this%m_sparsePreconditionerReady) then
            call this%m_sparseLinear%prepare_matrix(this%m_sparseA, flag, reused)
            this%m_sparsePreconditionerStale = flag == LA_NO_ERROR .and. reused
        else
            call rbrk_factor_sparse(this, flag)
        end if
        if (flag /= LA_NO_ERROR) then
            this%m_sparsePreconditionerReady = .false.
            if (this%m_sparseLinear%is_custom() .and. flag == LA_CONVERGENCE_ERROR) then
                err = ode_callback_error(DIFFEQ_CONVERGENCE_ERROR, .false.)
            else
                err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR, .false.)
            end if
            return
        end if
    else
        call this%m_linear%factor(this%a, flag)
        if (flag /= 0) error stop DIFFEQ_INVALID_OPERATION_ERROR
        call this%log_matrix_factorization()
    end if

    ! Compute df/dx
    fac = sys%get_finite_difference_step()
    call sys%compute_time_derivative(x, y, f, this%dfdx, args = args, err = err)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return
    if (usemass .and. massDependent) then
        call sys%compute_mass_matrix(x + fac, y, this%m_massPerturbed, args = args, err = err)
        if (err%error_flag /= 0) return
        this%dfdx = this%dfdx - &
            matmul((this%m_massPerturbed - this%mass) / fac, this%m_derivative)
    end if
end subroutine

! ------------------------------------------------------------------------------
integer function rbrk_validate_sparse_matrix(matrix, n) result(flag)
    type(csr_matrix), intent(in) :: matrix
    integer, intent(in) :: n

    flag = DIFFEQ_MATRIX_SIZE_ERROR
    if (size(matrix, 1) /= n .or. size(matrix, 2) /= n) return
    flag = DIFFEQ_INVALID_OPERATION_ERROR
    if (.not.allocated(matrix%row_indices)) return
    if (size(matrix%row_indices) /= n+1) return
    if (validate_csr_storage(matrix) /= LA_NO_ERROR) return
    flag = 0
end function

! ------------------------------------------------------------------------------
subroutine rbrk_init_matrices(this, n, usemass, sparse)
    !! Allocates internal storage for the system matrices.
    class(rosenbrock), intent(inout) :: this
        !! The rosenbrock object.
    integer, intent(in) :: n
        !! The number of equations being integrated.
    logical, intent(in) :: usemass
        !! True if a mass matrix is used; else, false.
    logical, intent(in) :: sparse

    ! Process
    if (allocated(this%dfdx)) then
        if (size(this%dfdx) == n .and. (this%m_sparse .eqv. sparse)) then
            if (sparse) return
            if (usemass .and. .not.allocated(this%mass)) then
                allocate(this%mass(n, n))
                this%m_massComputed = .false.
            else if (.not.usemass .and. allocated(this%mass)) then
                deallocate(this%mass)
                this%m_massComputed = .false.
            end if
            ! All is good
            return
        else
            if (allocated(this%jac)) deallocate(this%jac)
            if (allocated(this%mass)) deallocate(this%mass)
            deallocate(this%dfdx)
            if (allocated(this%a)) deallocate(this%a)
            deallocate(this%m_rhs)
            if (allocated(this%m_massPerturbed)) deallocate(this%m_massPerturbed, this%m_derivative, this%m_state)
            if (allocated(this%m_linear)) deallocate(this%m_linear)
            if (allocated(this%m_massLinear)) deallocate(this%m_massLinear)
            this%m_massComputed = .false.
            this%m_sparsePreconditionerReady = .false.
        end if
    end if
    this%m_sparse = sparse
    if (sparse) then
        allocate(this%dfdx(n), this%m_rhs(n))
    else if (usemass) then
        allocate( &
            this%jac(n, n), &
            this%mass(n, n), &
            this%dfdx(n), &
            this%a(n, n), &
            this%m_rhs(n) &
        )
    else
        allocate( &
            this%jac(n, n), &
            this%dfdx(n), &
            this%a(n, n), &
            this%m_rhs(n) &
        )
    end if
    if (.not.sparse) allocate(this%m_linear, this%m_massLinear)

end subroutine

! ------------------------------------------------------------------------------
subroutine rbrk_attempt_step(this, sys, h, x, y, f, yn, fn, yerr, k, args, err)
    use diffeq_rosenbrock_constants
    !! Attempts an integration step for this integrator.
    class(rosenbrock), intent(inout) :: this
        !! The rosenbrock object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: y
        !! An N-element array containing the current solution at x.
    real(real64), intent(in), dimension(:) :: f
        !! An N-element array containing the values of the derivatives
        !! at x.
    real(real64), intent(out), dimension(:) :: yn
        !! An N-element array where this routine will write the next
        !! solution estimate at x + h.
    real(real64), intent(out), dimension(:) :: fn
        !! An N-element array where this routine will write the next
        !! derivative estimate at x + h.
    real(real64), intent(out), dimension(:) :: yerr
        !! An N-element array where this routine will write an estimate
        !! of the error in each equation.
    real(real64), intent(out), dimension(:,:) :: k
        !! An N-by-NSTAGES matrix containing the derivatives at each stage.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional :: args
        !! An optional argument that can be used to pass information
        !! in and out of the differential equation subroutine.

    ! Local Variables
    ! Process
    this%m_rhs = f + h * d1 * this%dfdx
    call this%solve_stage(k(:,1), err)
    if (err%error_flag /= 0) return

    yn = y + a21 * k(:,1)
    call sys%compute_rhs(x + c2 * h, yn, fn, err = err, args = args)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return

    this%m_rhs = c21 * k(:,1) / h
    call rbrk_apply_mass(this)
    this%m_rhs = fn + h * d2 * this%dfdx + this%m_rhs
    call this%solve_stage(k(:,2), err)
    if (err%error_flag /= 0) return

    yn = y + a31 * k(:,1) + a32 * k(:,2)
    call sys%compute_rhs(x + c3 * h, yn, fn, err = err, args = args)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return

    this%m_rhs = (c31 * k(:,1) + c32 * k(:,2)) / h
    call rbrk_apply_mass(this)
    this%m_rhs = fn + h * d3 * this%dfdx + this%m_rhs
    call this%solve_stage(k(:,3), err)
    if (err%error_flag /= 0) return

    yn = y + a41 * k(:,1) + a42 * k(:,2) + a43 * k(:,3)
    call sys%compute_rhs(x + c4 * h, yn, fn, err = err, args = args)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return

    this%m_rhs = (c41 * k(:,1) + c42 * k(:,2) + c43 * k(:,3)) / h
    call rbrk_apply_mass(this)
    this%m_rhs = fn + h * d4 * this%dfdx + this%m_rhs
    call this%solve_stage(k(:,4), err)
    if (err%error_flag /= 0) return

    yn = y + a51 * k(:,1) + a52 * k(:,2) + a53 * k(:,3) + a54 * k(:,4)
    call sys%compute_rhs(x + h, yn, fn, err = err, args = args)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return

    this%m_rhs = (c51 * k(:,1) + c52 * k(:,2) + c53 * k(:,3) + &
        c54 * k(:,4)) / h
    call rbrk_apply_mass(this)
    this%m_rhs = fn + this%m_rhs
    call this%solve_stage(k(:,5), err)
    if (err%error_flag /= 0) return


    yn = yn + k(:,5)
    call sys%compute_rhs(x + h, yn, fn, err = err, args = args) ! updated derivative
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return


    this%m_rhs = (c61 * k(:,1) + c62 * k(:,2) + c63 * k(:,3) + &
        c64 * k(:,4) + c65 * k(:,5)) / h
    call rbrk_apply_mass(this)
    this%m_rhs = fn + this%m_rhs
    call this%solve_stage(yerr, err)
    if (err%error_flag /= 0) return

    yn = yn + yerr
    call sys%compute_rhs(x + h, yn, fn, err = err, args = args)
    call this%log_function_evaluation()
    if (err%error_flag /= 0) return
end subroutine

! ------------------------------------------------------------------------------
subroutine rbrk_apply_mass(this)
    class(rosenbrock), intent(inout) :: this
    if (this%m_sparseMassEnabled) then
        this%m_rhs = matmul(this%m_sparseMass, this%m_rhs)
    else if (allocated(this%mass)) then
        this%m_rhs = matmul(this%mass, this%m_rhs)
    end if
end subroutine

subroutine rbrk_factor_sparse(this, flag)
    class(rosenbrock), intent(inout) :: this
    integer, intent(out) :: flag

    call this%m_sparseLinear%factor(this%m_sparseA, flag)
    this%m_sparsePreconditionerReady = flag == LA_NO_ERROR
    this%m_sparsePreconditionerStale = .false.
    this%m_sparseReferenceApplications = 0
    if (flag == LA_NO_ERROR .and. .not.this%m_sparseLinear%is_custom() .and. &
        (.not.this%m_customPreconditioner .or. .not.this%m_sparseLinear%is_iterative())) &
        call this%log_matrix_factorization()
end subroutine

subroutine rbrk_solve_stage(this, result, err)
    !! Solves the current stage RHS with the prepared iteration matrix.
    class(rosenbrock), intent(inout) :: this
        !! Integrator owning the matrix factors and RHS buffer.
    real(real64), intent(out) :: result(:)
        !! Computed stage increment.
    type(ode_callback_error), intent(out) :: err
    integer :: flag, applications

    err = ode_callback_error()
    if (.not.this%m_sparse) then
        call this%m_linear%solve(this%m_rhs, result, flag)
        if (flag /= 0) error stop DIFFEQ_INVALID_OPERATION_ERROR
        return
    end if
    call this%m_sparseLinear%solve_prepared(this%m_rhs, result, flag, applications)
    if (flag == LA_CONVERGENCE_ERROR .and. this%m_sparsePreconditionerStale) then
        call rbrk_factor_sparse(this, flag)
        if (flag == LA_NO_ERROR) &
            call this%m_sparseLinear%solve_prepared(this%m_rhs, result, flag, applications)
    end if
    if (flag /= LA_NO_ERROR) then
        this%m_sparsePreconditionerReady = .false.
        if (flag == LA_CONVERGENCE_ERROR) then
            err = ode_callback_error(DIFFEQ_CONVERGENCE_ERROR, .false.)
        else
            err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR, .false.)
        end if
        return
    end if
    if (.not.this%m_sparsePreconditionerStale .and. this%m_sparseReferenceApplications == 0 .and. &
        applications > 0) this%m_sparseReferenceApplications = applications
    if (this%m_sparsePreconditionerStale .and. &
        applications > max(12, 2 * this%m_sparseReferenceApplications)) then
        call rbrk_factor_sparse(this, flag)
        if (flag /= LA_NO_ERROR) err = ode_callback_error(DIFFEQ_INVALID_OPERATION_ERROR, .false.)
    end if
end subroutine

! ------------------------------------------------------------------------------
subroutine rbrk_init_interp(this, neqn)
    !! Allocates storage for the interpolation process.
    class(rosenbrock), intent(inout) :: this
        !! The rosenbrock object.
    integer, intent(in) :: neqn
        !! The number of equations being integrated.

    ! Process
    if (allocated(this%rc1)) then
        if (size(this%rc1) == neqn) then
            ! All is good
            return
        else
            deallocate(this%rc1)
            deallocate(this%rc2)
            deallocate(this%rc3)
            deallocate(this%rc4)
        end if
    end if

    allocate( &
        this%rc1(neqn), &
        this%rc2(neqn), &
        this%rc3(neqn), &
        this%rc4(neqn) &
    )
end subroutine

! ------------------------------------------------------------------------------
subroutine rbrk_set_up_interp(this, sys, dense, x, xn, y, yn, f, fn, k, args, err)
    use diffeq_rosenbrock_constants
    !! Sets up the interpolation process.
    class(rosenbrock), intent(inout) :: this
        !! The rosenbrock object.
    class(ode_container), intent(inout) :: sys
        !! The ode_container object containing the ODE's to integrate.
    logical, intent(in) :: dense
        !! Determines if dense output is requested (true); else, false.
    real(real64), intent(in) :: x
        !! The previous value of the independent variable.
    real(real64), intent(in) :: xn
        !! The current value of the independent variable.
    real(real64), intent(in), dimension(:) :: y
        !! An N-element array containing the solution at x.
    real(real64), intent(in), dimension(:) :: yn
        !! An N-element array containing the solution at xn.
    real(real64), intent(in), dimension(:) :: f
        !! An N-element array containing the derivatives at x.
    real(real64), intent(in), dimension(:) :: fn
        !! An N-element array containing the derivatives at xn.
    real(real64), intent(inout), dimension(:,:) :: k
        !! An N-by-NSTAGES matrix containing the derivatives at each stage.
    type(ode_callback_error), intent(out) :: err
        !! Callback status; numerical outputs are undefined on failure.
    class(*), intent(in), optional :: args
        !! An optional argument that can be used to pass information
        !! in and out of the differential equation subroutine.

    ! Local Variables
    integer :: i, n

    ! Quick Return
    if (.not.dense) return

    ! Initialization
    n = size(y)
    call this%initialize_interp(n)

    ! Process
    do i = 1, n
        this%rc1(i) = y(i)
        this%rc2(i) = yn(i)
        this%rc3(i) = d21 * k(i,1) + d22 * k(i,2) + d23 * k(i,3) + &
            d24 * k(i,4) + d25 * k(i,5)
        this%rc4(i) = d31 * k(i,1) + d32 * k(i,2) + d33 * k(i,3) + &
            d34 * k(i,4) + d35 * k(i,5)
    end do
end subroutine

! ------------------------------------------------------------------------------
subroutine rbrk_interp(this, x, xn, yn, fn, xn1, yn1, fn1, y)
    !! Performs the interpolation.
    class(rosenbrock), intent(in) :: this
        !! The rosenbrock object.
    real(real64), intent(in) :: x
        !! The value of the independent variable at which to compute
        !! the interpolation.
    real(real64), intent(in) :: xn
        !! The previous value of the independent variable at which the
        !! solution is computed.
    real(real64), intent(in), dimension(:) :: yn
        !! An N-element array containing the solution at xn.
    real(real64), intent(in), dimension(:) :: fn
        !! An N-element array containing the derivatives at xn.
    real(real64), intent(in) :: xn1
        !! The value of the independent variable at xn + h.
    real(real64), intent(in), dimension(:) :: yn1
        !! An N-element array containing the solution at xn + h.
    real(real64), intent(in), dimension(:) :: fn1
        !! An N-element array containing the derivatives at xn + h.
    real(real64), intent(out), dimension(:) :: y
        !! An N-element array where this routine will write the 
        !! solution values interpolated at x.

    ! Local Variables
    real(real64) :: h, s, s1

    ! Process
    h = xn1 - xn
    s = (x - xn) / h
    s1 = 1.0d0 - s
    y = this%rc1 * s1 + s * (this%rc2 + s1 * (this%rc3 + s * this%rc4))
end subroutine

! ------------------------------------------------------------------------------
pure function rbrk_get_sparse_parallel_work(this) result(value)
    class(rosenbrock), intent(in) :: this
    integer :: value
    value = this%m_sparseLinear%get_min_parallel_work()
end function

pure function rbrk_get_sparse_solver(this) result(value)
    class(rosenbrock), intent(in) :: this
    integer :: value
    value = this%m_sparseLinear%get_solver()
end function

subroutine rbrk_set_sparse_solver(this, value)
    class(rosenbrock), intent(inout) :: this
    integer, intent(in) :: value
    call this%m_sparseLinear%set_solver(value)
    this%m_sparsePreconditionerReady = .false.
end subroutine

subroutine rbrk_set_custom_sparse_solver(this, solver)
    class(rosenbrock), intent(inout) :: this
    class(sparse_linear_solver), allocatable, intent(inout) :: solver
    call this%m_sparseLinear%set_custom_solver(solver)
    this%m_sparsePreconditionerReady = .false.
    this%m_sparsePreconditionerStale = .false.
end subroutine

subroutine rbrk_clear_custom_sparse_solver(this)
    class(rosenbrock), intent(inout) :: this
    call this%m_sparseLinear%clear_custom_solver()
    this%m_sparsePreconditionerReady = .false.
    this%m_sparsePreconditionerStale = .false.
end subroutine

pure logical function rbrk_has_custom_sparse_solver(this) result(value)
    class(rosenbrock), intent(in) :: this
    value = this%m_sparseLinear%is_custom()
end function

subroutine rbrk_set_sparse_parallel_work(this, value)
    class(rosenbrock), intent(inout) :: this
    integer, intent(in) :: value
    call this%m_sparseLinear%set_min_parallel_work(value)
    this%m_sparsePreconditionerReady = .false.
end subroutine

pure function rbrk_get_sparse_ilu_drop_tolerance(this) result(value)
    class(rosenbrock), intent(in) :: this
    real(real64) :: value
    value = this%m_sparseLinear%get_drop_tolerance()
end function

subroutine rbrk_set_sparse_ilu_drop_tolerance(this, value)
    class(rosenbrock), intent(inout) :: this
    real(real64), intent(in) :: value
    call this%m_sparseLinear%set_drop_tolerance(value)
    this%m_sparsePreconditionerReady = .false.
end subroutine

pure function rbrk_get_sparse_gmres_tolerance(this) result(value)
    class(rosenbrock), intent(in) :: this
    real(real64) :: value
    value = this%m_sparseLinear%get_gmres_tolerance()
end function

subroutine rbrk_set_sparse_gmres_tolerance(this, value)
    class(rosenbrock), intent(inout) :: this
    real(real64), intent(in) :: value
    call this%m_sparseLinear%set_gmres_tolerance(value)
end subroutine

pure function rbrk_get_sparse_preconditioner_reuse(this) result(value)
    class(rosenbrock), intent(in) :: this
    logical :: value
    value = this%m_reuseSparsePreconditioner
end function

subroutine rbrk_set_sparse_preconditioner_reuse(this, value)
    class(rosenbrock), intent(inout) :: this
    logical, intent(in) :: value
    this%m_reuseSparsePreconditioner = value
    this%m_sparsePreconditionerReady = .false.
end subroutine

subroutine rbrk_set_sparse_preconditioner(this, preconditioner)
    !! Borrows a user-owned preconditioner, which must outlive the integrator's use of it.
    class(rosenbrock), intent(inout) :: this
    class(sparse_preconditioner), target, intent(inout) :: preconditioner
    call this%m_sparseLinear%set_preconditioner(preconditioner)
    this%m_customPreconditioner = .true.
    this%m_sparsePreconditionerReady = .false.
end subroutine

subroutine rbrk_clear_sparse_preconditioner(this)
    !! Restores the selected built-in GMRES preconditioner.
    class(rosenbrock), intent(inout) :: this
    call this%m_sparseLinear%clear_preconditioner()
    this%m_customPreconditioner = .false.
    this%m_sparsePreconditionerReady = .false.
end subroutine

! ------------------------------------------------------------------------------
pure function rbrk_get_order(this) result(rst)
    !! Gets the order of the integrator.
    class(rosenbrock), intent(in) :: this
        !! The rosenbrock object.
    integer :: rst
        !! The order.
    rst = 4
end function

! ------------------------------------------------------------------------------
pure function rbrk_get_is_fsal(this) result(rst)
    !! Gets a logical parameter stating if this is a first-same-as-last
    !! (FSAL) integrator.
    class(rosenbrock), intent(in) :: this
        !! The rosenbrock object.
    logical :: rst
        !! True for a FSAL integrator; else, false.
    rst = .true.
end function

! ------------------------------------------------------------------------------
pure function rbrk_get_stage_count(this) result(rst)
    !! Gets the stage count for this integrator.
    class(rosenbrock), intent(in) :: this
        !! The rosenbrock object.
    integer :: rst
        !! The stage count.
    rst = 6
end function

! ------------------------------------------------------------------------------
function rbrk_next_step(this, e, eold, h, x, err) result(rst)
    !! Estimates the next step size based upon the current and previous error
    !! estimates. A step below the minimum returns an error through `err`,
    !! or stops execution if `err` is omitted.
    class(rosenbrock), intent(inout) :: this
        !! The rosenbrock object.
    real(real64), intent(in) :: e
        !! The norm of the current scaled error estimate.
    real(real64), intent(inout) :: eold
        !! The norm of the previous step's scaled error estimate.  On output,
        !! this variable is updated.
    real(real64), intent(in) :: h
        !! The current step size.
    real(real64), intent(in) :: x
        !! The current independent variable value.
    type(ode_callback_error), intent(out), optional :: err
        !! Step-size status; omitted status causes failures to stop execution.
    real(real64) :: rst
        !! The new step size estimate.

    ! Parameters
    real(real64), parameter :: fac1 = 5.0d0
    real(real64), parameter :: fac2 = 1.0d0 / 6.0d0

    ! Local Variables
    real(real64) :: safe, fac, facpred, maxstep, minstep

    ! Initialization
    if (present(err)) err = ode_callback_error()
    safe = this%get_step_size_factor()
    maxstep = this%get_maximum_step_size()
    minstep = this%get_minimum_step_size()
    fac = max(fac2, min(fac1, e**(0.25d0) / safe))
    rst = h / fac

    ! Process
    if (e <= 1.0d0) then
        ! The step met error tolerances and is acceptable
        if (.not.this%m_firstStep) then
            facpred = (this%m_hOld / h) * (e * e / eold)**(0.25d00) / safe
            facpred = max(fac2, min(fac1, facpred))
            fac = max(fac, facpred)
            rst = h / fac
        end if
        this%m_firstStep = .false.
        this%m_hOld = h
        eold = max(1.0d-2, e)
        if (this%m_rejectStep) then
            ! Don't let the step size increase if the last step was rejected
            if (abs(h) >= 0.0d0) then
                rst = min(abs(rst), abs(h))
            else
                rst = max(abs(rst), abs(h))
            end if
            rst = sign(rst, h)
        end if
        this%m_rejectStep = .false.
    else
        ! The step is rejected, reduce the step size - already computed
        this%m_rejectStep = .true.
    end if

    if (abs(rst) > maxstep) rst = sign(maxstep, h)
    if (abs(rst) < minstep) then
        if (present(err)) then
            err = ode_callback_error(DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR)
        else
            error stop DIFFEQ_STEP_SIZE_TOO_SMALL_ERROR
        end if
    end if
end function

! ------------------------------------------------------------------------------
end module