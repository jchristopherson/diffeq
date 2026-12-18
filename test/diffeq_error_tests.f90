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

program diffeq_error_tests
    use diffeq
    use linalg, only : csr_matrix, diag_to_csr
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    implicit none

    character(len=32) :: test_name
    type(runge_kutta_45) :: integrator
    type(bdf) :: bdf_integrator
    type(adams) :: adams_integrator
    type(kennedy_carpenter_4) :: kc_integrator
    type(rosenbrock) :: rosenbrock_integrator
    type(ode_container) :: mdl
    type(ggl_container) :: ggl_mdl
    real(real64), dimension(8) :: ggl_state, ggl_rhs
    real(real64), dimension(8,8) :: ggl_mass
    type(csr_matrix) :: ggl_sparse_mass
    type(ode_callback_error) :: status
    real(real64) :: next_step, previous_error
    logical :: consistent

    call get_command_argument(1, test_name)
    select case (trim(test_name))
    case ("missing_ode")
        call integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("short_grid")
        mdl%fcn => constant_ode
        call integrator%solve(mdl, [0.0d0], [0.0d0])
    case ("step_limit")
        mdl%fcn => constant_ode
        call integrator%set_step_limit(0)
        call integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("small_step_singlestep")
        mdl%fcn => constant_ode
        call integrator%set_minimum_step_size(1.0d0)
        call integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("small_step_rosenbrock")
        mdl%fcn => constant_ode
        call rosenbrock_integrator%set_minimum_step_size(1.0d0)
        call rosenbrock_integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("small_step_multistep")
        mdl%fcn => constant_ode
        call adams_integrator%set_minimum_step_size(1.0d0)
        call adams_integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("small_step_estimate")
        previous_error = 1.0d0
        call integrator%set_minimum_step_size(1.0d0)
        next_step = integrator%estimate_next_step_size(2.0d0, previous_error, 0.1d0, 0.0d0)
    case ("small_step_rosenbrock_estimate")
        previous_error = 1.0d0
        call rosenbrock_integrator%set_minimum_step_size(1.0d0)
        next_step = rosenbrock_integrator%estimate_next_step_size(2.0d0, previous_error, 0.1d0, 0.0d0)
    case ("tolerance_size")
        mdl%fcn => constant_ode
        call integrator%set_absolute_tolerance([1.0d-6, 1.0d-6])
        call integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("bdf_step_exhaustion")
        mdl%fcn => constant_ode
        call bdf_integrator%set_step_limit(1)
        call bdf_integrator%set_maximum_step_size(1.0d-3)
        call bdf_integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("bdf_negative_parallel_work")
        call bdf_integrator%set_sparse_parallel_work(-1)
    case ("bdf_invalid_sparse_solver")
        call bdf_integrator%set_sparse_solver(-1)
    case ("bdf_unavailable_pardiso")
        call bdf_integrator%set_sparse_solver(DIFFEQ_SPARSE_PARDISO)
    case ("bdf_negative_ilu_drop")
        call bdf_integrator%set_sparse_ilu_drop_tolerance(-1.0d0)
    case ("bdf_nan_ilu_drop")
        call bdf_integrator%set_sparse_ilu_drop_tolerance(ieee_value(0.0d0, ieee_quiet_nan))
    case ("bdf_small_gmres_tol")
        call bdf_integrator%set_sparse_gmres_tolerance(0.0d0)
    case ("bdf_large_gmres_tol")
        call bdf_integrator%set_sparse_gmres_tolerance(1.0d0)
    case ("bdf_nan_gmres_tol")
        call bdf_integrator%set_sparse_gmres_tolerance(ieee_value(0.0d0, ieee_quiet_nan))
    case ("adams_step_exhaustion")
        mdl%fcn => constant_ode
        call adams_integrator%set_step_limit(1)
        call adams_integrator%set_maximum_step_size(1.0d-3)
        call adams_integrator%solve(mdl, [0.0d0, 1.0d0], [0.0d0])
    case ("kc_newton_step_limit")
        call kc_integrator%set_newton_step_limit(0)
    case ("kc_newton_tolerance")
        call kc_integrator%set_newton_tolerance(0.0d0)
    case ("ggl_dimensions")
        call ggl_mdl%initialize(2, 3)
    case ("ggl_gains")
        call ggl_mdl%initialize(2, 1, alpha = -1.0d0)
    case ("ggl_state_size", "ggl_rhs_size", "ggl_matrix_size", "ggl_missing_callback", &
        "ggl_tolerance", "ggl_singular_mass", "ggl_singular_init", &
        "ggl_singular_constraints", &
        "ggl_sparse_singular", "ggl_sparse_bad_rhs_size", "ggl_sparse_bad_mass_size")
        call ggl_mdl%initialize(2, 1)
        ggl_mdl%fcn => constant_ode
        ggl_mdl%constraints => linear_constraints
        ggl_mdl%constraint_jacobian => linear_gradient
        ggl_mdl%constraint_curvature => linear_curvature
        ggl_state = 0.0d0
        select case (trim(test_name))
        case ("ggl_state_size")
            call ggl_mdl%compute_rhs(0.0d0, ggl_state(1:5), ggl_rhs(1:6), err=status)
        case ("ggl_rhs_size")
            call ggl_mdl%compute_rhs(0.0d0, ggl_state(1:6), ggl_rhs(1:5), err=status)
        case ("ggl_matrix_size")
            call ggl_mdl%compute_mass_matrix(0.0d0, ggl_state(1:6), ggl_mass(1:5,1:5))
        case ("ggl_missing_callback")
            nullify(ggl_mdl%constraint_curvature)
            call ggl_mdl%compute_rhs(0.0d0, ggl_state(1:6), ggl_rhs(1:6), err=status)
        case ("ggl_tolerance")
            consistent = ggl_mdl%validate_initial_conditions(0.0d0, ggl_state(1:6), -1.0d0)
        case ("ggl_singular_mass")
            ggl_mdl%mass_matrix => singular_mass
            call ggl_mdl%compute_rhs(0.0d0, ggl_state(1:6), ggl_rhs(1:6), err=status)
        case ("ggl_singular_init")
            ggl_mdl%mass_matrix => singular_mass
            call ggl_mdl%initialize_multipliers(0.0d0, ggl_state(1:6))
        case ("ggl_sparse_singular")
            ggl_mdl%sparse_mass_matrix => singular_sparse_mass
            call ggl_mdl%compute_rhs(0.0d0, ggl_state(1:6), ggl_rhs(1:6), err=status)
        case ("ggl_sparse_bad_rhs_size")
            ggl_mdl%sparse_mass_matrix => wrong_sparse_mass
            call ggl_mdl%compute_rhs(0.0d0, ggl_state(1:6), ggl_rhs(1:6), err=status)
        case ("ggl_sparse_bad_mass_size")
            ggl_mdl%sparse_mass_matrix => wrong_sparse_mass
            call ggl_mdl%compute_sparse_mass_matrix(0.0d0, ggl_state(1:6), ggl_sparse_mass)
        case ("ggl_singular_constraints")
            call ggl_mdl%initialize(2, 2)
            call ggl_mdl%initialize_multipliers(0.0d0, ggl_state)
        end select
        if (status%error_flag /= 0) error stop status%error_flag
    case default
        error stop 2
    end select

contains
    subroutine linear_constraints(x, q, g, args)
        real(real64), intent(in) :: x
        real(real64), intent(in), dimension(:) :: q
        real(real64), intent(out), dimension(:) :: g
        class(*), intent(in), optional :: args
        g = q(1)
    end subroutine

    subroutine linear_gradient(x, q, gradient, args)
        real(real64), intent(in) :: x
        real(real64), intent(in), dimension(:) :: q
        real(real64), intent(out), dimension(:,:) :: gradient
        class(*), intent(in), optional :: args
        gradient = 0.0d0
        gradient(:,1) = 1.0d0
    end subroutine

    subroutine linear_curvature(x, q, direction, v, curvature, args)
        real(real64), intent(in) :: x
        real(real64), intent(in), dimension(:) :: q, direction, v
        real(real64), intent(out), dimension(:) :: curvature
        class(*), intent(in), optional :: args
        curvature = 0.0d0
    end subroutine

    subroutine singular_mass(x, q, mass, args)
        real(real64), intent(in) :: x
        real(real64), intent(in), dimension(:) :: q
        real(real64), intent(out), dimension(:,:) :: mass
        class(*), intent(in), optional :: args
        mass = 0.0d0
    end subroutine

    subroutine singular_sparse_mass(x, q, mass, args)
        real(real64), intent(in) :: x, q(:)
        type(csr_matrix), intent(out) :: mass
        class(*), intent(in), optional :: args
        mass = diag_to_csr([1.0d0, 0.0d0])
    end subroutine

    subroutine wrong_sparse_mass(x, q, mass, args)
        real(real64), intent(in) :: x, q(:)
        type(csr_matrix), intent(out) :: mass
        class(*), intent(in), optional :: args
        mass = diag_to_csr([1.0d0, 1.0d0, 1.0d0])
    end subroutine

    subroutine constant_ode(x, y, dydx, args)
        real(real64), intent(in) :: x, y(:)
        real(real64), intent(out) :: dydx(:)
        class(*), intent(in), optional :: args
        dydx = 1.0d0
    end subroutine
end program