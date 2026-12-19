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

module custom_diffusion_example
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use diffeq, only : sparse_linear_solver, DIFFEQ_SPARSE_SUCCESS, &
        DIFFEQ_SPARSE_NONCONVERGENCE, DIFFEQ_SPARSE_FAILURE
    use linalg, only : csr_matrix, create_csr_matrix, matmul, size
    implicit none
    private
    public :: tridiagonal_solver, heat_rhs, heat_jacobian, heat_mass
    public :: n, dx, preparations, linear_solves

    ! Linear finite elements on [0,1], with both endpoint temperatures fixed
    ! at zero. Only the n interior nodal temperatures are unknowns.
    integer, parameter :: n = 48
    real(real64), parameter :: dx = 1.0d0 / (n + 1)

    ! These counters make the example's calls visible. They are module
    ! variables only to keep the example simple; a reusable solver could
    ! instead expose its own diagnostics. Do not share them across threads.
    integer :: preparations = 0, linear_solves = 0

    type, extends(sparse_linear_solver) :: tridiagonal_solver
        ! The factors and matrix belong to the solver, not to the integrator.
        ! Keeping the matrix also lets solve check its true residual.
        type(csr_matrix) :: matrix
        real(real64), allocatable :: lower(:), diagonal(:), upper(:)
        logical :: ready = .false.
    contains
        procedure :: prepare => prepare_tridiagonal
        procedure :: solve => solve_tridiagonal
    end type

contains
    subroutine prepare_tridiagonal(this, a, allow_reuse, status, reused)
        class(tridiagonal_solver), intent(inout) :: this
        type(csr_matrix), intent(in) :: a
        logical, intent(in) :: allow_reuse
        integer, intent(out) :: status
        logical, intent(out) :: reused
        integer :: i, entry, column, order, alloc_status

        ! BDF passes its assembled iteration matrix A = c*M - J, NOT J.
        ! Here J = -K, so A = c*M + K is tridiagonal. The matrix is only
        ! borrowed during this call: save a copy if solve will need it.
        !
        ! This simple direct solver always refactors the current matrix, even
        ! if allow_reuse is true. Therefore no old numerical setup was reused.
        preparations = preparations + 1
        this%ready = .false.
        reused = .false.
        status = DIFFEQ_SPARSE_FAILURE
        order = size(a, 1)
        if (order < 1 .or. size(a, 2) /= order) return

        if (allocated(this%lower)) deallocate(this%lower)
        if (allocated(this%diagonal)) deallocate(this%diagonal)
        if (allocated(this%upper)) deallocate(this%upper)
        allocate(this%lower(order), this%diagonal(order), this%upper(order), stat=alloc_status)
        if (alloc_status /= 0) return
        this%lower = 0.0d0
        this%diagonal = 0.0d0
        this%upper = 0.0d0

        ! Extract the three diagonals from one-based CSR. Refuse a nonzero
        ! outside the band rather than silently solving a different system.
        do i = 1, order
            do entry = a%row_indices(i), a%row_indices(i+1) - 1
                column = a%column_indices(entry)
                select case (column - i)
                case (-1)
                    this%lower(i) = a%values(entry)
                case (0)
                    this%diagonal(i) = a%values(entry)
                case (1)
                    this%upper(i) = a%values(entry)
                case default
                    if (a%values(entry) /= 0.0d0) return
                end select
            end do
        end do

        ! Thomas factorization: store L's multipliers in lower and U's
        ! diagonal in diagonal. The positive pivots are expected for this
        ! forward-time diffusion problem. This unpivoted method is not a
        ! general-purpose solver for arbitrary sparse matrices.
        status = DIFFEQ_SPARSE_NONCONVERGENCE
        do i = 2, order
            if (.not.ieee_is_finite(this%diagonal(i-1))) return
            if (this%diagonal(i-1) <= 0.0d0) return
            this%lower(i) = this%lower(i) / this%diagonal(i-1)
            this%diagonal(i) = this%diagonal(i) - this%lower(i) * this%upper(i-1)
        end do
        if (.not.ieee_is_finite(this%diagonal(order))) return
        if (this%diagonal(order) <= 0.0d0) return

        this%matrix = a
        this%ready = .true.
        status = DIFFEQ_SPARSE_SUCCESS
    end subroutine

    subroutine solve_tridiagonal(this, b, x, rtol, status)
        class(tridiagonal_solver), intent(inout) :: this
        real(real64), intent(in) :: b(:), rtol
        real(real64), intent(out) :: x(:)
        integer, intent(out) :: status
        real(real64) :: rhs_norm, residual_norm
        real(real64), allocatable :: residual(:)
        integer :: i, order

        ! The integrator may call solve repeatedly for the same prepared A.
        ! Forward and backward substitution use the retained factors.
        linear_solves = linear_solves + 1
        status = DIFFEQ_SPARSE_FAILURE
        if (.not.this%ready) return
        order = size(b)
        if (order /= size(this%diagonal) .or. size(x) /= order) return
        if (.not.all(ieee_is_finite(b)) .or. .not.ieee_is_finite(rtol)) return
        if (rtol <= 0.0d0 .or. rtol >= 1.0d0) return
        if (all(b == 0.0d0)) then
            x = 0.0d0
            status = DIFFEQ_SPARSE_SUCCESS
            return
        end if
        x = b
        do i = 2, order
            x(i) = x(i) - this%lower(i) * x(i-1)
        end do
        x(order) = x(order) / this%diagonal(order)
        do i = order - 1, 1, -1
            x(i) = (x(i) - this%upper(i) * x(i+1)) / this%diagonal(i)
        end do

        ! A successful custom solve must meet the requested true-residual
        ! tolerance. Even a direct factorization can fail this check due to
        ! roundoff or conditioning. On failure, x need not be defined.
        status = DIFFEQ_SPARSE_NONCONVERGENCE
        if (.not.all(ieee_is_finite(x))) return
        residual = matmul(this%matrix, x) - b
        if (.not.all(ieee_is_finite(residual))) return
        rhs_norm = norm2(b)
        residual_norm = norm2(residual)
        if (.not.ieee_is_finite(rhs_norm) .or. .not.ieee_is_finite(residual_norm)) return
        if (rhs_norm == 0.0d0 .or. residual_norm > rtol * rhs_norm) return
        status = DIFFEQ_SPARSE_SUCCESS
    end subroutine

    subroutine heat_rhs(t, y, dydt, args)
        real(real64), intent(in) :: t, y(:)
        real(real64), intent(out) :: dydt(:)
        class(*), intent(in), optional :: args

        ! The semi-discrete finite-element problem is M*y' = -K*y.
        ! For unit diffusivity K has diagonal 2/dx and off-diagonal -1/dx.
        dydt = -2.0d0 * y / dx
        dydt(1:n-1) = dydt(1:n-1) + y(2:n) / dx
        dydt(2:n) = dydt(2:n) + y(1:n-1) / dx
    end subroutine

    subroutine heat_jacobian(t, y, jac, args)
        real(real64), intent(in) :: t, y(:)
        type(csr_matrix), intent(out) :: jac
        class(*), intent(in), optional :: args
        ! J is the derivative of the RHS, so J = -K.
        jac = tridiagonal_csr(-2.0d0 / dx, 1.0d0 / dx)
    end subroutine

    subroutine heat_mass(t, y, mass, args)
        real(real64), intent(in) :: t, y(:)
        type(csr_matrix), intent(out) :: mass
        class(*), intent(in), optional :: args
        ! The consistent linear-element mass matrix has diagonal 2*dx/3
        ! and off-diagonal dx/6. It is constant and is not inverted by BDF.
        mass = tridiagonal_csr(2.0d0 * dx / 3.0d0, dx / 6.0d0)
    end subroutine

    function tridiagonal_csr(diagonal, off_diagonal) result(a)
        real(real64), intent(in) :: diagonal, off_diagonal
        type(csr_matrix) :: a
        integer :: rows(3*n-2), columns(3*n-2), i, entry
        real(real64) :: values(3*n-2)

        ! create_csr_matrix accepts coordinate triplets and constructs CSR.
        entry = 0
        do i = 1, n
            if (i > 1) then
                entry = entry + 1
                rows(entry) = i
                columns(entry) = i-1
                values(entry) = off_diagonal
            end if
            entry = entry + 1
            rows(entry) = i
            columns(entry) = i
            values(entry) = diagonal
            if (i < n) then
                entry = entry + 1
                rows(entry) = i
                columns(entry) = i+1
                values(entry) = off_diagonal
            end if
        end do
        a = create_csr_matrix(n, n, rows, columns, values)
    end function
end module

program custom_sparse_solver_example
    use iso_fortran_env, only : real64
    use diffeq
    use fplot_core
    use custom_diffusion_example
    implicit none

    integer, parameter :: noutput = 5, high_mode = 5
    real(real64), parameter :: pi = acos(-1.0d0)
    real(real64), parameter :: times(noutput) = [0.0d0, 0.002d0, 0.01d0, 0.04d0, 0.1d0]
    real(real64) :: position(n+2), initial(n), profile(n+2), expected(n), max_error
    real(real64) :: theta1, theta5, rate1, rate5
    real(real64), allocatable :: solution(:,:)
    type(ode_container) :: model
    type(bdf) :: integrator
    type(ode_callback_error) :: status
    class(sparse_linear_solver), allocatable :: linear
    type(plot_2d) :: plt
    type(plot_data_2d) :: curves(noutput)
    class(terminal), pointer :: term
    class(legend), pointer :: key
    character(len=GNUPLOT_MAX_PATH_LENGTH) :: image_name, gnuplot_name
    character(len=32) :: label
    logical :: image_exists
    integer :: i, j, argument_status, name_length

    ! Sparse callbacks select BDF's sparse path. A sparse mass matrix must be
    ! supplied when using a mass matrix with a sparse Jacobian.
    model%fcn => heat_rhs
    model%sparse_jacobian => heat_jacobian
    model%sparse_mass_matrix => heat_mass
    call model%set_is_mass_matrix_dependent(.false.)

    ! Allocate a concrete implementation through the abstract type. Installing
    ! it transfers ownership to BDF: linear becomes unallocated, and the
    ! integrator releases the solver when it is cleared or destroyed.
    allocate(tridiagonal_solver :: linear)
    call integrator%set_custom_sparse_solver(linear)
    if (allocated(linear)) error stop "Custom solver ownership was not transferred"
    call integrator%set_absolute_tolerance(1.0d-8)
    call integrator%set_relative_tolerance(1.0d-8)
    call integrator%set_sparse_linear_tolerance(1.0d-8)

    ! A mixture of two spatial modes makes the fast and slow decay visible.
    position = [(real(i, real64) * dx, i = 0, n+1)]
    initial = sin(pi * position(2:n+1)) + 0.35d0 * sin(high_mode * pi * position(2:n+1))
    call integrator%solve(model, times, initial, err=status)
    if (status%error_flag /= 0) then
        print "(A,I0)", "BDF integration failed with status ", status%error_flag
        error stop "Custom sparse solver example failed"
    end if
    solution = integrator%get_solution()
    if (any(shape(solution) /= [noutput, n+1])) error stop "Unexpected solution shape"

    ! Uniform linear elements have known discrete eigenvalues. Compare against
    ! the exact SEMI-DISCRETE solution, not the continuous PDE eigenvalues:
    ! rate(theta) = (2 - 2*cos(theta))/dx / (dx*(2 + cos(theta))/3).
    theta1 = pi / (n+1)
    theta5 = high_mode * theta1
    rate1 = 6.0d0 * (1.0d0 - cos(theta1)) / (dx**2 * (2.0d0 + cos(theta1)))
    rate5 = 6.0d0 * (1.0d0 - cos(theta5)) / (dx**2 * (2.0d0 + cos(theta5)))
    max_error = 0.0d0
    do j = 1, noutput
        expected = exp(-rate1 * times(j)) * sin(pi * position(2:n+1)) + &
            0.35d0 * exp(-rate5 * times(j)) * sin(high_mode * pi * position(2:n+1))
        max_error = max(max_error, maxval(abs(solution(j,2:n+1) - expected)))
    end do
    print "(A,I0)", "Interior finite-element nodes: ", n
    print "(A,I0,A,I0)", "Custom matrix preparations: ", preparations, ", linear solves: ", linear_solves
    print "(A,ES12.4)", "Maximum error against the exact discrete solution: ", max_error
    if (preparations == 0 .or. linear_solves == 0) error stop "Custom solver was not called"
    if (max_error > 1.0d-5) error stop "Solution failed the discrete accuracy check"

    ! FPLOT writes a PNG without opening an interactive window. The optional
    ! command-line argument changes the output path; otherwise the file is
    ! written in the current working directory.
    image_name = "custom_sparse_solver_example.png"
    if (command_argument_count() > 0) then
        call get_command_argument(1, image_name, status=argument_status)
        if (argument_status /= 0) error stop "Could not read the plot filename"
    end if
    if (len_trim(image_name) == 0) error stop "Plot filename must not be empty"
    ! FPLOT emits the filename inside a gnuplot double-quoted string. Escape
    ! backslashes (including Windows path separators) and embedded quotes.
    gnuplot_name = ""
    name_length = 0
    do i = 1, len_trim(image_name)
        if (image_name(i:i) == achar(92) .or. image_name(i:i) == achar(34)) then
            if (name_length + 1 >= len(gnuplot_name)) error stop "Plot filename is too long for FPLOT"
            name_length = name_length + 1
            gnuplot_name(name_length:name_length) = achar(92)
        else
            if (name_length >= len(gnuplot_name)) error stop "Plot filename is too long for FPLOT"
        end if
        name_length = name_length + 1
        gnuplot_name(name_length:name_length) = image_name(i:i)
    end do
    call plt%initialize(GNUPLOT_TERMINAL_PNG, fname=trim(gnuplot_name))
    term => plt%get_terminal()
    call term%set_window_width(1100)
    call term%set_window_height(700)
    call plt%set_title("Finite-element diffusion with a custom BDF linear solver")
    call plt%set_x_axis_title("Position")
    call plt%set_y_axis_title("Temperature")
    key => plt%get_legend()
    call key%set_is_visible(.true.)
    call key%set_draw_border(.false.)
    call key%set_draw_inside_axes(.false.)
    call key%set_vertical_position(LEGEND_CENTER)
    do j = 1, noutput
        ! Include the prescribed zero-temperature endpoints in the plot.
        profile(1) = 0.0d0
        profile(2:n+1) = solution(j,2:n+1)
        profile(n+2) = 0.0d0
        call curves(j)%define_data(position, profile)
        write(label, '("t = ",F5.3)') times(j)
        call curves(j)%set_name(trim(label))
        call curves(j)%set_line_width(2.5)
        call plt%push(curves(j))
    end do
    call plt%draw(persist=.false.)
    inquire(file=trim(image_name), exist=image_exists)
    if (.not.image_exists) error stop "FPLOT did not create the PNG"
    print "(A,A)", "Plot written to ", trim(image_name)
end program
