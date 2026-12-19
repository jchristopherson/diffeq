## Single-Step Integrators

Single-step integrators advance the solution from one point to the next using only the current state. Each integrator derives from the abstract `single_step_integrator` type defined in [diffeq_singlestep.f90](diffeq_singlestep.f90), which provides the adaptive step-size driver, dense output, and the common `solve` and `get_solution` interface.

The integrators are grouped below by source folder.

| Integrator | Type | Order | Embedded Estimate | Source |
|---|---|---|---|---|
| `runge_kutta_23` | Explicit | 3 | 2 | [explicit/diffeq_rk23.f90](explicit/diffeq_rk23.f90) |
| `runge_kutta_45` | Explicit | 5 | 4 | [explicit/diffeq_rk45.f90](explicit/diffeq_rk45.f90) |
| `tsitouras_54` | Explicit | 5 | 4 | [explicit/diffeq_tsitouras.f90](explicit/diffeq_tsitouras.f90) |
| `runge_kutta_853` | Explicit | 8 | 5 and 3 | [explicit/diffeq_rk853.f90](explicit/diffeq_rk853.f90) |
| `rosenbrock` | Linearly implicit | 4 | Yes | [implicit/diffeq_rosenbrock.f90](implicit/diffeq_rosenbrock.f90) |
| `kennedy_carpenter_4` | Implicit (ESDIRK) | 4 | 3 | [implicit/diffeq_kennedy_carpenter.f90](implicit/diffeq_kennedy_carpenter.f90) |
| `kennedy_carpenter_5` | Implicit (ESDIRK) | 5 | 4 | [implicit/diffeq_kennedy_carpenter.f90](implicit/diffeq_kennedy_carpenter.f90) |

### Explicit Methods

#### `runge_kutta_23`
The Bogacki--Shampine RK23 method. A third-order solution is paired with an embedded second-order solution, giving the local error estimate $e_{n+1} = y_{n+1}^{[3]} - y_{n+1}^{[2]}$. The method has four stages with first-same-as-last (FSAL) reuse. Its lower order reduces the cost per step, which makes it useful when high accuracy is not required.

#### `runge_kutta_45`
The Dormand--Prince RK45 method. A fifth-order solution is paired with an embedded fourth-order solution, and the fifth-order result is used after an accepted step. The local error estimate is $e_{n+1} = y_{n+1}^{[5]} - y_{n+1}^{[4]}$. The method has seven stages and FSAL reuse, so the final stage derivative becomes the first derivative of the next step. It is a general-purpose choice for moderate-to-high accuracy on non-stiff problems.

#### `tsitouras_54`
The Tsitouras fifth-order Runge--Kutta method with an embedded fourth-order estimator. The seven-stage FSAL tableau is designed for efficient adaptive integration of non-stiff systems.

#### `runge_kutta_853`
The Fehlberg RK8(5,3) method. It computes an eighth-order solution together with fifth- and third-order embedded solutions. The error estimate is $e_{n+1} = y_{n+1}^{[5]} - y_{n+1}^{[3]}$, while the accepted solution is the eighth-order result. The higher order is useful for smooth, non-stiff problems over long integration intervals.

### Implicit Methods

#### `rosenbrock`
A fourth-order Rosenbrock method for stiff systems. Rather than solving a nonlinear equation at every stage, it reuses one linear system based on the Jacobian $J = \partial f / \partial y$. Without a mass matrix the system matrix is $A = \frac{1}{\gamma h}I - J$, and a user-supplied mass matrix produces $A = \frac{1}{\gamma h}M - J$. Dense mass matrices may be constant or state-dependent. The method can solve regular index-1 DAEs when the initial conditions satisfy the algebraic constraints. Step sizes are chosen by a Rosenbrock-specific controller rather than the inherited PI controller. Dense matrices use pivoted LU, with a rank-revealing QR fallback.

##### Sparse Rosenbrock systems

Assign `model%sparse_jacobian` (or its status-aware alternative) to select the
CSR path. Sparse Jacobians must be supplied by the user; AD and finite-difference
Jacobian construction use the dense path. A mass matrix on the CSR path must
be supplied through `sparse_mass_matrix` or `sparse_mass_matrix_aware` and
must be **constant in both time and state**. Set
`model%set_is_mass_matrix_dependent(.false.)` and ensure the callback actually
returns a constant matrix; the solver cannot detect time variation. A sparse
mass without a sparse Jacobian, or a dense-only mass with a sparse Jacobian,
is rejected. If both mass representations are available, the one matching the
selected Jacobian representation is used. Sparse singular mass matrices may
represent regular index-1 DAEs; consistent initial states are required.

The sparse path uses GMRES with ILUT preconditioning by default. See
[sparse linear solver selection](../multistep/README.md#sparse-linear-solver-selection)
for GMRES/ILUT, GMRES/AMG and optional PARDISO choices and their requirements.
The same documentation describes the opt-in
[custom sparse linear solver interface](../multistep/README.md#custom-sparse-linear-solvers)
shared with BDF; the built-in solver remains the default.
It has no dense QR fallback: failures are reported through `err`, or stop execution
if `err` is omitted. When GMRES is selected, `set_sparse_parallel_work`,
`set_sparse_ilu_drop_tolerance`, and `set_sparse_gmres_tolerance` configure
ILUT parallel work, dropping, and the relative GMRES residual tolerance.
The defaults are LINALG's parallel threshold, `0.01`, and `1e-8`,
respectively. GMRES is restarted at `min(N,50)` and
uses at most 200 iterations. Iterative error can affect Rosenbrock's order and
integration accuracy; tighten the GMRES tolerance and check convergence on the
actual problem.

`set_sparse_preconditioner_reuse(.true.)` optionally retains the preconditioner
when the matrix changes, while updating the operator for every step attempt.
It is disabled by default. A failed GMRES solve with a reused preconditioner
is retried with a fresh one; excessive applications trigger a refresh between
solves. The Jacobian itself is still refreshed after every accepted step.
Reuse applies to user preconditioners, ILUT and AMG, and can affect runtime
and numerical results. Check both accuracy and performance.

For a custom preconditioner, extend the public `sparse_preconditioner` type
from `diffeq`. Implement `setup(this, a, flag)` to prepare for the CSR matrix
`a` and return zero on success, the pure `size(this, dim)` binding to report
both dimensions, and `apply(this, x, y)` to calculate the approximate inverse
times `x`. The matrix passed to `setup` is valid for that call only. The
operator must remain a fixed linear map during each GMRES solve; `apply` has
no status argument. See the diagonal example in
[diffeq_rosenbrock_sparse_tests.f90](../../test/diffeq_rosenbrock_sparse_tests.f90).
The preconditioner is borrowed, not copied: declare the actual object with
`target`, keep it alive until after the solve, and call
`clear_sparse_preconditioner()` before it leaves scope. Do not share a
mutable preconditioner between concurrent solves.

```fortran
type(my_preconditioner), target :: preconditioner
type(rosenbrock) :: integrator
model%sparse_jacobian => my_csr_jacobian
model%sparse_mass_matrix => my_constant_csr_mass  ! optional
call integrator%set_sparse_preconditioner(preconditioner)
call integrator%set_sparse_solver(DIFFEQ_SPARSE_GMRES_ILUT)
call integrator%solve(model, times, initial)
call integrator%clear_sparse_preconditioner()      ! restore the built-in preconditioner
```

The matrix-factorization statistic counts direct and built-in preconditioner
factorizations, not custom preconditioner setup calls. This interface is available through the Fortran
API; the C API does not expose sparse callbacks or custom preconditioners.

#### `kennedy_carpenter_4` and `kennedy_carpenter_5`
Kennedy--Carpenter ESDIRK methods for stiff systems. `kennedy_carpenter_4` is the ARK4(3)6L[2]SA method, which is fourth order with a third-order embedded estimate. `kennedy_carpenter_5` is the ARK5(4)8L[2]SA method, which is fifth order with a fourth-order embedded estimate. Both share an implementation that solves each stage with a simplified Newton iteration. A supplied mass matrix is incorporated in each stage system as $M - h\gamma J$.

Both use cubic Hermite dense output by default. `set_midpoint_dense_output(.true.)` opts into auxiliary, error-controlled substeps when interpolation is needed, including for events. ODEs and nonsingular mass matrices use two Hermite pieces; singular mass matrices use a quartic through three auxiliary interior states and the endpoints. This adds implicit solves, may change Jacobian refreshes and the step trajectory, and does not guarantee interpolation accuracy or constraint satisfaction.

Every implicit stage shares the diagonal coefficient $\gamma$, so a single factorization serves all stages and Newton iterations within a step. The factorization is retained until the step size changes, and the Jacobian is retained across steps until the Newton iteration converges slowly or fails. A failed iteration first refreshes any stale Jacobian or factorization. If the iteration still fails, the step is rejected and retried with a smaller step size.

The Newton iteration limit and convergence tolerance are adjustable through `set_newton_step_limit` and `set_newton_tolerance`. The applied tolerance never exceeds one percent of the smallest positive integration tolerance. These solvers use the inherited, configurable PI step-size controller. Singular mass matrices require consistent initial conditions and an index-1 system.

### Choosing an Integrator

- **Non-stiff problems:** start with `runge_kutta_45` or `tsitouras_54`. Use `runge_kutta_853` for smooth problems that need high accuracy over long intervals, and `runge_kutta_23` when modest accuracy is acceptable at low cost.
- **Stiff problems or mass-matrix DAEs:** use `rosenbrock` or one of the Kennedy--Carpenter methods. The explicit methods are not intended for stiff systems or mass-matrix DAEs.

For a fuller comparison, see the [Choosing an Integrator](../../README.md#choosing-an-integrator) section of the main README.

### Examples

The examples below are located in the top-level [examples/](../../examples) folder.

#### Explicit vs. Implicit: Van der Pol Equation
[rk853_example.f90](../../examples/rk853_example.f90) and [rosenbrock_example.f90](../../examples/rosenbrock_example.f90) solve the same Van der Pol problem ($\mu = 5$, $0 \le x \le 50$, $y_1(0) = 2$, $y_2(0) = 0$). The first uses the explicit `runge_kutta_853` method, and the second uses the implicit `rosenbrock` method. The results can be compared directly, since both should produce the same solution curve. The explicit method is well suited to this non-stiff case, while the Rosenbrock method is designed for problems where explicit methods would need prohibitively small steps.

Explicit method, `runge_kutta_853`:
```fortran
type(runge_kutta_853) :: integrator
type(ode_container) :: mdl
real(real64), allocatable :: sol(:,:)

mdl%fcn => vanderpol
call integrator%solve(mdl, [0.0d0, 5.0d1], [2.0d0, 0.0d0])
sol = integrator%get_solution()
```

![](../../images/rk853_example.png?raw=true)

Implicit method, `rosenbrock`:
```fortran
type(rosenbrock) :: integrator
type(ode_container) :: mdl
real(real64) :: mu
real(real64), allocatable :: sol(:,:)

mu = 5.0d0
mdl%fcn => vanderpol_args
call integrator%solve(mdl, [0.0d0, 5.0d1], [2.0d0, 0.0d0], args = mu)
sol = integrator%get_solution()
```

![](../../images/rosenbrock_example.png?raw=true)

#### Differential-Algebraic Equations: Constrained Pendulum
[dae_example.f90](../../examples/dae_example.f90) models a pendulum as a mass-matrix DAE and solves it with `rosenbrock`. The mass matrix is supplied through `mdl%mass_matrix`, and the initial conditions satisfy the algebraic constraint. The model parameters are passed through `args`.

```fortran
type(rosenbrock) :: integrator
type(ode_container) :: mdl
type(cartesian_pendulum_properties) :: args

mdl%fcn => cartesian_pendulum
mdl%mass_matrix => cartesian_pendulum_mass_matrix
call mdl%set_is_mass_matrix_dependent(.false.)

call integrator%solve( &
    mdl, &
    [0.0d0, 1.0d1], &
    [length, 0.0d0, 0.0d0, 0.0d0, 0.0d0], &
    args = args &
)
sol = integrator%get_solution()
```

![](../../images/dae_results.png?raw=true)

#### Event Detection: Bouncing Ball
[event_detection_example.f90](../../examples/event_detection_example.f90) models a ball dropped from a height of 5 m and uses `tsitouras_54` to integrate it. An event function, `ball_ground_constraint`, returns the ball's height. The integrator stops when that value crosses zero, which is the moment the ball hits the ground. The example then restarts the solve from the impact point. It reverses the impact velocity and scales it by a coefficient of restitution $k = 0.7$, which gives two bounces. Passing `store_iv = .false.` on each restart prevents the impact point from being stored twice, so the solution buffer accumulates the full trajectory across all three solves.

```fortran
type(ode_container) :: model
type(tsitouras_54) :: integrator
integer :: n
real(real64) :: ic(2), t(2), v
real(real64), allocatable :: sol(:,:)

! Set up the model and the event detection
model%fcn => ball
model%event_function => ball_ground_constraint
call model%set_event_equation_count(1)

! Solve until the ball first impacts the ground
t = [0.0d0, 1.0d1]
ic = [initial_height, initial_velocity]
call integrator%set_maximum_step_size(1.0d-2)
call integrator%solve(model, t, ic)

! Restart from the impact point with the rebound velocity
sol = integrator%get_solution()
n = size(sol, 1)
v = sol(n, 3)
ic = [0.0d0, -k * v]
t(1) = sol(n, 1)
call integrator%solve(model, t, ic, store_iv = .false.)
```

The event function has the same form as the right-hand side routine. It writes one value for each event equation, and an event occurs when one of those values changes sign:

```fortran
subroutine ball_ground_constraint(t, x, f, args)
    real(real64), intent(in) :: t
    real(real64), intent(in), dimension(:) :: x
    real(real64), intent(out), dimension(:) :: f
    class(*), intent(in), optional :: args
    f(1) = x(1)     ! the event occurs when the height reaches zero
end subroutine
```

The maximum step size is not needed to find the events. It is limited here only to give a smooth plot. The left plot shows the ball's height. The right plot shows its kinetic, potential, and total energy. The total energy stays constant during each flight and drops at each impact.

![](../../images/event_detection_example.png?raw=true)