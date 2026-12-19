## Multistep Integrators

Multistep integrators advance the solution using a history of previously accepted points. The abstract `multistep_integrator` type in [diffeq_multistep.f90](diffeq_multistep.f90) provides history management, adaptive step-size and order selection, dense output, and the common `solve` and `get_solution` interface. Both methods start at order one and increase the order as sufficient history becomes available.

| Integrator | Method | Order | Intended problems | Source |
|---|---|---|---|---|
| `adams` | Adams--Bashforth--Moulton PECE | 1--12 | Non-stiff ODEs; nonsingular mass matrices | [diffeq_pece.f90](diffeq_pece.f90) |
| `bdf` | Backward differentiation formula | 1--5 | Stiff ODEs and index-1 mass-matrix DAEs | [diffeq_bdf.f90](diffeq_bdf.f90) |

### Adams Predictor--Corrector

`adams` uses an Adams--Bashforth prediction, evaluates the derivative at the predicted state, applies one Adams--Moulton correction, and evaluates the corrected derivative. The predictor--corrector difference estimates the local error. This PECE cycle does not require a Jacobian or a nonlinear solve; its single correction makes it best suited to non-stiff problems. Stiff problems may force small steps for stability.

The method supports a nonsingular mass matrix, which is factored to obtain the derivative. A singular mass matrix requires a DAE-capable method such as `bdf`.

### Backward Differentiation Formula

`bdf` approximates the derivative using a polynomial through the new point and previous solution points. Its coefficients use the actual history spacing, so the step size can vary. The implicit corrector is solved by Newton iteration. For $M(x,y)y' = f(x,y)$, the iteration matrix is approximately

$$
A = \frac{\alpha_0}{h}M - J, \qquad J = \frac{\partial f}{\partial y}.
$$

When no mass matrix is supplied, $M$ is the identity. The iteration matrix does not require $M$ to be inverted, so `bdf` can solve regular index-1 DAEs with singular mass matrices. Initial conditions should satisfy the algebraic constraints. For a state-dependent mass matrix, the iteration matrix neglects derivatives of the mass matrix; this can affect Newton convergence.

The dense path can use a supplied Jacobian, automatic differentiation, or finite differences. Supplying a sparse Jacobian selects the sparse Newton path, which uses CSR matrices and GMRES with ILUT preconditioning by default. Sparse Jacobians must currently be provided by the user; automatic sparse Jacobian construction is not yet available. A mass matrix used with the sparse path must also be supplied as a sparse matrix.

#### Sparse linear solver selection

Both `bdf` and `rosenbrock` provide `set_sparse_solver` and
`get_sparse_solver`. The constants are exported by `diffeq`:

| Selection | Method |
|---|---|
| `DIFFEQ_SPARSE_DIRECT` | Native general pivoted sparse LU. |
| `DIFFEQ_SPARSE_GMRES_ILUT` | Restarted GMRES with ILUT preconditioning (default). |
| `DIFFEQ_SPARSE_GMRES_AMG` | Restarted GMRES with scalar smoothed-aggregation AMG. |
| `DIFFEQ_SPARSE_PARDISO` | Optional oneMKL PARDISO general sparse solver. |

```fortran
use diffeq
type(bdf) :: integrator
call integrator%set_sparse_solver(DIFFEQ_SPARSE_DIRECT)
```

Changing iterative settings or assigning a custom Rosenbrock preconditioner
does not switch a direct solver to GMRES. A custom preconditioner overrides
the selected built-in GMRES preconditioner until cleared. Direct solves do not
use the GMRES, ILUT, adaptive-tolerance, or preconditioner-reuse controls.
Switching solvers invalidates retained factors. Sparse direct solvers have no
dense rank-revealing fallback and may require substantial memory due to fill.
ILUT does not pivot and can fail even for nonsingular matrices, including
systems with a zero pivot. Sparse DAEs such as GGL systems may therefore need
an explicitly selected direct solver.

AMG requires the **iteration matrix**, not merely the Jacobian or mass
matrix, to be symmetric positive definite at every setup. This is the caller's
responsibility; linalg's checks do not prove it. In particular, reverse-time
integration or a singular mass matrix can violate the requirement.

PARDISO is opt-in at build time: configure CMake with
`-DDIFFEQ_ENABLE_MKL_PARDISO=ON`. The fetched linalg is built with PARDISO;
an installed linalg must itself have been built with
`LINALG_ENABLE_MKL_PARDISO=ON`. Linalg 4.1 requires 64-bit Windows or Linux,
Intel Fortran, Intel OpenMP and oneMKL, including its runtime libraries.
PARDISO is not available in the fpm build. Selecting it in a build without
support stops with an explicit error. PARDISO handles alias when enclosing
integrators are copied; do not copy an integrator while its PARDISO factors
are live. See linalg's PARDISO documentation for threading and lifetime details.

#### Custom sparse linear solvers

Both `bdf` and `rosenbrock` can use a user-defined Fortran solver instead of
the built-in sparse workspace. Extend `sparse_linear_solver` from `diffeq` and
implement these deferred bindings (argument names and intents must match):

```fortran
subroutine prepare(this, a, allow_reuse, status, reused)
    class(my_sparse_solver), intent(inout) :: this
    type(csr_matrix), intent(in) :: a
    logical, intent(in) :: allow_reuse
    integer, intent(out) :: status
    logical, intent(out) :: reused
end subroutine

subroutine solve(this, b, x, rtol, status)
    class(my_sparse_solver), intent(inout) :: this
    real(real64), intent(in) :: b(:), rtol
    real(real64), intent(out) :: x(:)
    integer, intent(out) :: status
end subroutine
```

`a` is the current square, one-based `linalg` CSR **iteration matrix**
`c*M - J`, not the Jacobian alone. It is valid only during `prepare`; copy or
convert it if needed later. The solver must solve with this matrix even when
reusing setup from an older matrix. `allow_reuse` permits (but does not require)
retaining numerical setup such as a preconditioner; `reused` must be true only
when potentially stale numerical setup was actually retained. When reuse is
disallowed, refresh numerical setup; valid symbolic analysis may be reused.
An integration starts with reuse disallowed. Repeated `solve` calls can follow
one `prepare`, with different right-hand sides or tolerances.

On success, `solve` must return a finite `x` satisfying
`norm2(a*x - b) <= rtol*norm2(b)` for the prepared matrix; for zero `b`, return
a zero residual. The backend is responsible for this guarantee, including
roundoff or conditioning limitations; diffeq does not recompute the residual.
Return `DIFFEQ_SPARSE_SUCCESS`, `DIFFEQ_SPARSE_NONCONVERGENCE` for a numerical
failure, or `DIFFEQ_SPARSE_FAILURE` for an invalid input or backend failure.
Any other status is treated as a backend failure. Outputs are undefined on
failure. If a solve fails to converge after reported numerical reuse, diffeq
prepares fresh numerical setup and retries once. BDF can then retry its Newton
corrector or reject a step; fatal backend failures are reported through `err`.

Install a configured solver by transferring an allocated polymorphic object:

```fortran
use diffeq
class(sparse_linear_solver), allocatable :: linear
type(bdf) :: integrator
allocate(my_sparse_solver :: linear)
! Configure the concrete object with SELECT TYPE if needed.
call integrator%set_custom_sparse_solver(linear)  ! linear is now unallocated
call integrator%solve(model, times, initial, err=status)
call integrator%clear_custom_sparse_solver()       ! restores the built-in selection
```

The integrator owns and deallocates the solver on replacement, clear, or
destruction. An unallocated argument is an error. `has_custom_sparse_solver()`
reports whether one is installed. Calling `set_sparse_solver` also removes the
custom solver, even when selecting the same built-in value; `get_sparse_solver`
reports the retained built-in selection. Do not copy an integrator containing
a custom solver with non-copyable resources or aliased handles, and do not use
the same mutable resources in concurrent integrations.

`set_sparse_linear_tolerance` and `get_sparse_linear_tolerance` are aliases
for the existing GMRES tolerance controls and set the tolerance passed to the
custom solver. BDF's `set_sparse_adaptive_gmres` also applies to custom solvers.
`set_sparse_preconditioner_reuse` controls the reuse permission. ILUT/GMRES
implementation settings and Rosenbrock's custom preconditioner apply only to
the built-in solver and remain configured while a custom solver is installed.
Custom setup calls are not counted as matrix factorizations; application-count
refresh heuristics apply only to built-in GMRES. See the diagonal test solver
in [diffeq_rosenbrock_sparse_tests.f90](../../test/diffeq_rosenbrock_sparse_tests.f90).
This interface does not add matrix-free or distributed assembly, and is not
exposed by the C API. For a commented BDF example with an explicit finite-element
mass matrix and a custom tridiagonal solver, see
[custom_sparse_solver_example.f90](../../examples/custom_sparse_solver_example.f90).

#### Newton corrector schemes

The default is `DIFFEQ_MODIFIED_NEWTON_SOLVE`. At the start of each corrector it reuses the iteration matrix and factors from the last converged modified Newton step when the step size is within a relative band of the step at which they were built (`set_jacobian_step_band`, default 0.3), the order is unchanged, and fewer than `set_jacobian_max_reuse` steps (default 20) have reused them. Otherwise it builds a new matrix. Within a corrector, if the residual fails to decrease by the refactor ratio, the matrix is rebuilt at the current iterate. Reuse changes only the convergence rate, not the solution, because the residual is always evaluated at the current step size. If modified Newton does not converge, full Newton restarts from the predictor and rebuilds the matrix at every iteration.

For sparse solves, each matrix rebuild prepares direct factors or a CSR operator
and selected GMRES preconditioner. These are reused while the iteration matrix
is retained, including across modified-Newton steps. A GMRES preconditioner
remains fixed during each solve.

LINALG chooses parallel ILUT triangular levels based on estimated work.
Use `set_sparse_parallel_work` to change its minimum work threshold and
`get_sparse_parallel_work` to read it. The default comes from LINALG (262144
in v4.1.0); zero disables the work threshold but retains LINALG's minimum
level-width and runtime checks. Changing the threshold invalidates retained
sparse Newton factors. Negative values are rejected.

`set_sparse_ilu_drop_tolerance` controls ILUT dropping (finite and
nonnegative; default `0.01`), and changing it rebuilds the
preconditioner on the next corrector. `set_sparse_gmres_tolerance` controls
the relative true-residual tolerance of the linear solve (from machine epsilon
inclusive to one exclusive; default `1e-8`). Their
corresponding `get_` methods return the current settings. Larger values may
reduce linear-solver work, but can also slow or prevent Newton convergence;
check accuracy and total solve time on the actual problem.

Two additional sparse controls are disabled by default:

- `set_sparse_preconditioner_reuse(.true.)` permits modified Newton to retain
  the preconditioner when its iteration matrix is rebuilt. The operator is updated
  for the new matrix, and the preconditioner stays fixed during each GMRES
  solve. A GMRES convergence failure with reused factors is retried once with
  fresh factors; after a successful solve, factors are refreshed if applications
  exceed `max(12, 2 * reference)`, where `reference` is the first nonzero
  application count after factorization. Factors are discarded for reuse at
  the start of an integration, after a failed corrector, when dimensions change,
  or when ILUT settings change.
- `set_sparse_adaptive_gmres(.true.)` uses an initial relative GMRES tolerance
  of 0.01. When the nonlinear residual decreases, it uses
  `min(0.01, 0.5*(r_current/r_previous)**2)`; otherwise it uses 0.01. The
  configured GMRES tolerance is a lower bound. A failed adaptive corrector
  restarts with full Newton and the configured tolerance.

The corresponding `get_` methods return the selected settings. Both controls
can change convergence work, and adaptive GMRES can change the numerical
trajectory. Check accuracy and total solve time on the actual problem.

Dense systems can instead select `DIFFEQ_QUASI_NEWTON_SOLVE`, a good-Broyden method that retains the approximate matrix and its QR factors across corrector calls and rebuilds when the residual fails to decrease by the refactor ratio. Otherwise, when a correction reduces the residual to at most 10% of its previous value, the method keeps the existing factors; for slower progress it applies a rank-one update using the residual difference. This can change the convergence trajectory and is not always faster. A failed Broyden attempt retries with modified Newton, then full Newton. Broyden factors are invalidated for a new integration, dimension or scheme change, sparse solve, or failed attempt. When invoking the corrector directly on a different problem, call `reset_newton_matrix` first.

Dense full and modified Newton use LU with a condition estimate and residual check, falling back to rank-revealing QR when necessary. Dense QR solves factor the matrix once with DGEQP3 and reuse that factorization for later solves of the same matrix while it is full rank. Rank-deficient matrices call DGELSY on every solve.

Select `DIFFEQ_FULL_NEWTON_SOLVE` to use full Newton directly. A sparse Jacobian always uses sparse modified or full Newton; selecting Broyden starts with modified Newton instead. Each fallback gets its own `set_newton_step_limit` iteration budget and starts from the original predictor. Convergence uses the update norm relative to `max(1,norm2(y))`, controlled by `set_newton_tolerance`. The residual progress test governs matrix refresh for modified and quasi-Newton. Its ratio (default 0.9) is set with `set_newton_refactor_ratio` and read with `get_newton_refactor_ratio`. It does not change the integration error tolerance.
Fallbacks do not change the selected scheme. Each new corrector attempt starts with the selected scheme again (or modified Newton for a sparse Broyden selection), including after a rejected step; there is no waiting period for successful steps. A failed Broyden attempt invalidates its cached approximation, so its next attempt builds a fresh matrix. If every applicable corrector attempt fails, BDF rejects the step and retries with a smaller step size.

```fortran
call integrator%set_linear_solver_scheme(DIFFEQ_QUASI_NEWTON_SOLVE)
! Alternatively: DIFFEQ_MODIFIED_NEWTON_SOLVE or DIFFEQ_FULL_NEWTON_SOLVE.
```

Custom `newton_multistep_integrator` subclasses can override `evaluate_corrector_rhs` to evaluate the negative corrector residual without rebuilding the Jacobian. Its compatibility implementation calls the existing system builder, so subclasses that do not override it still work but cannot avoid Jacobian evaluations during matrix reuse.

See the [benchmark README](../../benchmarks/README.md) for sparse BDF and
parallel Jacobian benchmarks and results.

### Choosing and Configuring an Integrator

- **Non-stiff systems:** use `adams` when a variable-order predictor--corrector is appropriate.
- **Stiff systems or index-1 DAEs:** use `bdf`; provide a sparse Jacobian for large sparse systems.

Both integrators expose `set_absolute_tolerance`, `set_relative_tolerance`, and `set_maximum_order`. With two output times, `solve` stores accepted integration steps; with more than two, it interpolates to the requested times. The first solution column contains the independent variable, followed by the state variables. Call `clear_buffer` before a separate solve when previous output should not be retained.

For a broader comparison, see [Choosing an Integrator](../../README.md#choosing-an-integrator) in the main README.

### Examples

The examples below are located in the top-level [examples/](../../examples) folder and use fplot to display or save their results.

#### Custom Sparse Solver: Finite-Element Diffusion

[custom_sparse_solver_example.f90](../../examples/custom_sparse_solver_example.f90)
integrates a one-dimensional heat equation with BDF, a consistent sparse
finite-element mass matrix, and an educational custom tridiagonal direct
solver. It checks the result against the exact discrete eigenmode decay. The
example writes `custom_sparse_solver_example.png` in the working directory;
an optional first command-line argument supplies a different output path.

![Finite-element diffusion using a custom sparse solver](../../images/custom_sparse_solver_example.png?raw=true)

#### Sparse BDF: Heat Equation

[sparse_bdf_example.f90](../../examples/sparse_bdf_example.f90) discretizes the one-dimensional heat equation with zero boundary temperatures. Its 1,000 interior points yield a stiff system with a tridiagonal Jacobian. The example supplies that Jacobian as a CSR matrix, solves at five output times, and compares the numerical result with the exact decay of the discrete system's eigenmodes.

```fortran
type(bdf) :: integrator
type(ode_container) :: model
real(real64), allocatable :: solution(:,:)

model%fcn => heat_rhs
model%sparse_jacobian => heat_jacobian
call integrator%solve(model, times, initial)
solution = integrator%get_solution()
```

The callbacks and the `times` and `initial` arrays are defined in the example. The plotted curves show the temperature profile at each requested time.

![Sparse BDF heat equation profiles](../../images/sparse_bdf_example.png?raw=true)

#### BDF: Automatic, Finite-Difference, and Analytical Jacobians

[ad_example.f90](../../examples/ad_example.f90) solves the Van der Pol equation with $\mu = 5$ using `bdf`. It compares a dual-number right-hand side for automatic differentiation (AD), a real-valued right-hand side with a finite-difference Jacobian (FD), and an explicitly supplied analytical Jacobian. The example also reports timing and solver statistics.

```fortran
type(ode_container) :: modelAD, modelFD, model
type(bdf) :: integrator
type(ode_results) :: rstAD, rstFD, rst

modelAD%fcn_ad => vanderpol_ad
call integrator%solve(modelAD, x, ic)
rstAD = integrator%get_ode_results()

modelFD%fcn => vanderpol
call integrator%clear_buffer()
call integrator%solve(modelFD, x, ic)
rstFD = integrator%get_ode_results()

model%fcn => vanderpol
model%jacobian => vanderpol_analytical_jacobian
call integrator%clear_buffer()
call integrator%solve(model, x, ic)
rst = integrator%get_ode_results()
```

The figure compares the solutions and their differences from the analytical-Jacobian run; the latter is a numerical reference, not an exact solution of the ODE.

![BDF solutions and differences for three Jacobian approaches](../../images/ad_example.png?raw=true)

#### Adams PECE: Damped Oscillator

[adams_example.f90](../../examples/adams_example.f90) solves a non-stiff damped oscillator with initial displacement one and velocity zero. It compares displacement and velocity with the exact solution, and reports the accepted-step count and highest order used.

```fortran
type(adams) :: integrator
type(ode_container) :: model
real(real64), allocatable :: solution(:,:)

model%fcn => oscillator_rhs
call integrator%set_absolute_tolerance(1.0d-8)
call integrator%set_relative_tolerance(1.0d-8)
call integrator%solve(model, times, [1.0d0, 0.0d0])
solution = integrator%get_solution()
```

![Adams solution and exact damped oscillator response](../../images/adams_example.png?raw=true)