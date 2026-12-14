# Benchmarks

The optional benchmarks can be built independently of the examples.
For example, from the repository root with a single-configuration CMake
generator on Windows:

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_DIFFEQ_BENCHMARKS=ON
cmake --build build --config Release --target sparse_bdf_benchmark parallel_jacobian_benchmark dense_solver_benchmark
```

## Dense solver benchmark and profiling

[dense_solver_benchmark.f90](dense_solver_benchmark.f90) runs one selected
solver per process. Its manufactured nonlinear ODE has a dense, state-dependent
analytical Jacobian. For `i = 1..n`, it uses

```
y' = z' - D(y-z) + W(sin(y)-sin(z))
z_i = a_i (cos(2t) + 0.25 sin(3t))
a_i = 0.5 + 0.5 sin(pi i/(n+1))
D_ii = 0.5 + 3.5(i-1)/(n-1)       [nonstiff]
     = 5 + 95(i-1)/(n-1)           [stiff]
W_ij = (2/n) sin(ij/(n+1)).
```

The initial state is `z(0)` and the exact solution is `z(t)`. The program
checks the Jacobian against finite differences away from the solution and
checks every output at `t = 0, 0.5, 1, 1.5, 2` against the exact solution.
Both integration tolerances are 1e-7; the maximum permitted absolute solution
error is 1e-4. This global-error check is not equivalent to the local error
tolerances. Integration failure, invalid arguments, nonfinite output, or an
accuracy failure produces a nonzero exit.

Arguments are `[solver [stiff|nonstiff [states [repetitions]]]]`. Defaults
are `bdf-modified stiff 64 5`; state count is 4--512 and repetitions must be
positive. Solver names are `adams`, `bdf-full`, `bdf-modified`, `bdf-quasi`,
`rk23`, `rk45`, `rk853`, `tsit54`, `rosenbrock`, `kc4`, and `kc5`. The BDF
names select full Newton, modified Newton, and good-Broyden quasi-Newton,
respectively. BDF may fall back to another scheme on a failed corrector, so
the selection does not prove that every iteration used that scheme.

```powershell
$env:OMP_NUM_THREADS = "1"
$env:OMP_DYNAMIC = "FALSE"
$env:MKL_NUM_THREADS = "1"
$env:MKL_DYNAMIC = "FALSE"
$env:OPENBLAS_NUM_THREADS = "1"
.\build\benchmarks\dense_solver_benchmark.exe bdf-quasi stiff 64 100
foreach ($solver in "adams", "bdf-full", "bdf-modified", "bdf-quasi",
    "rk23", "rk45", "rk853", "tsit54", "rosenbrock", "kc4", "kc5") {
    .\build\benchmarks\dense_solver_benchmark.exe $solver stiff 64 10
    .\build\benchmarks\dense_solver_benchmark.exe $solver nonstiff 64 10
}
```

One untimed solve warms up the runtime and solver workspace. Each timed solve
restarts from the same initial conditions with an empty output buffer; wall
time includes the solve and requested output interpolation, but not solution
retrieval or validation. The printed counts are for the final solve, not the
sum over repetitions. The program reports total and mean wall time; repeat
whole processes and compare medians or distributions. Set the threading
controls appropriate to the linked BLAS, and record the compiler, flags,
dependencies, hardware, and thread settings.

For function-level investigation, build with optimization and debug symbols
(for example, CMake `RelWithDebInfo`), then run a CPU sampling profiler on one
selected command. Increase repetitions until samples are adequate; the
profiler also sees startup, the Jacobian check, the warm-up, and validation,
which are outside the printed solve time. Include symbols for the library and,
where possible, the BLAS. Compare profiles across state counts and both
workloads, and inspect solver, callback, allocation, and linear-algebra costs.
Counts alone do not measure where time is spent; matrix factorization counts,
for example, do not include every operation on retained factors.

### Example measurements

One optimized GNU Fortran 15.2 Windows build with Intel MKL and a local LINALG
checkout was run with one OpenMP and one MKL thread. Each entry is the median
of three process runs, each the mean of five timed 64-state solves, in
milliseconds; these are exploratory measurements, not stable rankings or
function-level profiles.
Maximum checked errors ranged from 1.2e-9 to 6.93e-5.

| Solver | Nonstiff ms | Stiff ms | Stiff RHS / Jacobians / factorizations |
|---|---:|---:|---:|
| Adams | 0.910 | 2.106 | 324 / 0 / 0 |
| BDF full | 30.562 | 30.825 | 343 / 169 / 169 |
| BDF modified | 10.648 | 10.171 | 413 / 26 / 26 |
| BDF quasi | 7.237 | 8.712 | 514 / 5 / 5 |
| RK23 | 2.281 | 3.818 | 1177 / 0 / 0 |
| RK45 | 0.715 | 4.231 | 1267 / 0 / 0 |
| RK853 | 1.497 | 17.945 | 5866 / 0 / 0 |
| Tsitouras 54 | 0.731 | 3.758 | 1240 / 0 / 0 |
| Rosenbrock | 10.020 | 24.640 | 1730 / 247 / 247 |
| Kennedy--Carpenter 4 | 5.778 | 10.500 | 825 / 1 / 75 |
| Kennedy--Carpenter 5 | 3.848 | 8.512 | 705 / 1 / 46 |

These counts suggest examining BDF matrix reuse versus extra RHS and
quasi-Newton update work, Rosenbrock factorization frequency, and the explicit
methods' RHS work under stiffness. KC4 and KC5 reuse the Jacobian while still
refactoring as steps change, another candidate for measurement. The nonstiff
KC5 run had maximum error 6.93e-5, much higher than several others despite
the same requested tolerances: compare actual error, not just runtime.
The manufactured forcing keeps the solution on a smooth trajectory and the
dense callback itself does substantial work; results do not generalize to
other nonlinear systems, DAEs, sparse models, or BLAS implementations.

### Rosenbrock performance investigation

The following measurements originally guided the residual-check change. They used
the dense benchmark above, an `-O3` static GNU Fortran 15.2 build on Windows,
Intel MKL from oneAPI 2024.0, LINALG checkout `97c4818b`, and an Intel
i7-4790K. OpenMP and MKL used one thread and dynamic teams were disabled.
Instrumentation in isolated copies of the benchmark and dense workspace used
`system_clock` around selected routines; it adds overhead and does not
provide a sampling profile. The original measurements preceded the production
change.

For the stiff 128-state case, an instrumented solve took 126.4 ms. Its
measured components, in milliseconds per solve, were:

| Component | Time |
|---|---:|
| Six stage solves per step, including residual checks | 70.5 |
| Residual checks within those stage solves | 63.8 |
| Triangular solves within those stage solves | 6.4 |
| Matrix preparation and factorization | 33.4 |
| LU within matrix preparation | 18.3 |
| Condition estimation within matrix preparation | 6.2 |
| RHS callbacks | 16.1 |
| Analytical Jacobian callbacks | 1.9 |

These intervals are inclusive where indicated, so subcomponents must not be
added to their parents. Unlisted solver and timer overhead accounts for the
remaining time. There were 247 accepted steps, no rejected steps, 247
Jacobians and factorizations, 1,482 stage solves and no QR fallbacks. At 256
states, a 604.7 ms solve spent 358.8 ms in residual checks and 93.1 ms in LU.
These results describe this particular manufactured ODE and machine, not all
Rosenbrock workloads.

The original residual check in
[diffeq_dense_workspace.f90](../src/diffeq_dense_workspace.f90) walked a
column-major matrix by rows and recomputed the right-hand-side and solution
infinity norms for each row. Two isolated prototypes kept the LU residual
check and QR fallback:

1. **Hoist:** compute the two vector norms once per stage solve.
2. **Stream:** also accumulate the matrix-vector product and absolute row
   sums by columns, with contiguous matrix access.

The library now implements both optimizations with reusable workspace. The
following compares the original implementation with the final change, using
matched `-O3 -g -pg` builds on the same machine and thread settings described
above. Unlike the component breakdown, these measurements have no explicit
routine timers. Each entry is the median of three process runs, each the mean
of five timed solves, in milliseconds. Baseline and updated runs were
interleaved.

| Problem | States | Original | Updated |
|---|---:|---:|---:|
| Stiff | 32 | 12.323 | 10.181 |
| Stiff | 64 | 37.743 | 26.995 |
| Stiff | 128 | 126.677 | 86.958 |
| Stiff | 256 | 618.882 | 316.558 |
| Nonstiff | 32 | 4.992 | 4.092 |
| Nonstiff | 64 | 14.353 | 10.359 |
| Nonstiff | 128 | 52.795 | 34.188 |
| Nonstiff | 256 | 242.291 | 130.315 |

For every case, the step, RHS, Jacobian, and factorization counts and the
printed maximum solution errors agreed between the original and updated
implementations. The checks use the same threshold and retain the QR fallback,
but a different accumulation order may change rounding. These measurements do
not establish equivalent behavior or speedups for every matrix, problem,
compiler, or BLAS library.

**Further investigation:**

- A per-matrix cached infinity norm might avoid recalculating row sums for
  all six stages. Preserve finite checks, the residual threshold, factor
  invalidation and QR fallback; test extreme scales, singular and nearly
  singular matrices, and all consumers of the shared workspace.
- After that, measure factorization and condition estimation. Reusing an old
  Jacobian or factorization is a higher-risk algorithmic change: the
  Rosenbrock iteration matrix also changes with step size, and order,
  stability, error control, and DAE behavior must be validated. Do not remove
  the condition estimate or residual check merely to save time.
- For rejected steps, examine whether the time derivative, evaluated at the
  unchanged starting state, can be safely reused. The measured problem had no
  rejected steps, so it provides no estimate of the benefit. The extra work
  for state-dependent mass matrices was also not measured.

## Sparse BDF benchmark

[sparse_bdf_benchmark.f90](sparse_bdf_benchmark.f90) integrates a
two-dimensional, five-point heat equation with an analytical CSR Jacobian. The
default 80-by-80 grid has 6,400 equations and 31,680 Jacobian nonzeros. It
reports solve wall time, solver statistics, and the maximum error against two
known discrete Laplacian eigenmodes; it exits with an error if integration or
the accuracy check fails. This linear scalar diffusion problem is not a
substitute for a nonlinear finite-element model or a generalized-alpha comparison.

```powershell
$env:OMP_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
.\build\benchmarks\sparse_bdf_benchmark.exe
.\build\benchmarks\sparse_bdf_benchmark.exe 80 0
.\build\benchmarks\sparse_bdf_benchmark.exe 80 100 1.0
.\build\benchmarks\sparse_bdf_benchmark.exe 80 20 0.3 0
.\build\benchmarks\sparse_bdf_benchmark.exe 80 20 0.3 262144 0.01 0.0001
.\build\benchmarks\sparse_bdf_benchmark.exe 80 20 0.3 262144 0.01 0.0001 1 1
```

The optional arguments are grid size (4--160), maximum cross-step matrix
reuses, relative step-size reuse band, ILUT parallel work threshold, ILUT drop
tolerance, and relative GMRES tolerance. The last five default to the solver
settings; zero reuses disables cross-step reuse. Two further optional arguments
enable ILUT reuse after matrix changes and adaptive GMRES, respectively: each
is `0` (default) or `1`. Compare repeated runs with the
same optimized build, thread settings, tolerances, and error check. Fewer
factorizations need not mean a faster solve: an older iteration matrix can
increase corrector work. The reported factorization count is not a timing
breakdown; use a profiler to separate ILUT construction from GMRES and other
solver costs.

### Opt-in implementation measurements

On the 160-by-160 heat problem, a shared release build with GNU Fortran 15.2,
LINALG 4.0.4, and Intel MKL on an Intel i7-4790K gave these median wall times
over three runs. OpenMP and MKL each used one thread, with dynamic teams
disabled. The baseline uses the default ILUT and GMRES tolerances.

| Enabled controls | Median solve time |
|---|---:|
| None | 2.972 s |
| ILUT reuse | 2.369 s |
| Adaptive GMRES | 1.906 s |
| Both | 1.197 s |

With both controls enabled, ILUT factorizations fell from 16 to 3; both runs
had 56 accepted and two rejected steps, with maximum error approximately
2.104e-6 at the checked output times. With four OpenMP threads and one MKL
thread, median baseline and combined times were 3.047 s and 1.284 s,
respectively. These measurements do not guarantee an improvement or the same
accuracy on another problem.

### Exploratory sparse performance study

The following experiments used isolated prototypes, not changes to the
library's defaults. ILUT reuse and adaptive GMRES are now available as the
opt-in controls described above; the ILUT selection optimization remains
experimental. Measurements used a static release build with GNU Fortran
15.2, LINALG 4.0.4, and Intel MKL on Windows on an Intel i7-4790K (four physical
cores, eight logical processors). OpenMP used one thread and MKL used one
thread, with dynamic teams disabled.

Both problems had 25,600 equations. The first is the heat benchmark above.
The second was a temporary manufactured nonlinear diffusion-reaction problem,
`u' = L_h u - 50000 u**3 + forcing(t)`, where `L_h` is the same discrete
Laplacian and the forcing makes the exact solution
`phi1*exp(-10*t) + phi2*exp(-50*t)`. Here `phi1 = sin(pi*x)*sin(pi*y)` and
`phi2 = 0.5*sin(5*pi*x)*sin(3*pi*y)`. Its analytical sparse Jacobian changes
with the state. Both problems were checked against their exact discrete
solutions at all three output times.

Times below are median wall-clock seconds: eight runs for heat and three for
the nonlinear problem. The tuned setting uses ILUT drop tolerance 0.01 and
GMRES tolerance 0.0001; other settings are unchanged. Each row is an
independent experiment, not a combination of improvements.

| Variant | Heat, default | Heat, tuned | Nonlinear, default | Nonlinear, tuned |
|---|---:|---:|---:|---:|
| Baseline | 3.041 | 1.532 | 2.202 | 1.041 |
| Reuse ILUT on matrix changes | 2.443 | 1.185 | 1.802 | 0.927 |
| Reuse ILUT sorting scratch | 2.544 | 1.340 | 1.677 | 0.814 |
| Scratch plus partial selection | 2.830 | 1.307 | 1.894 | 0.792 |
| Adaptive GMRES tolerance | 2.069 | 1.315 | 1.396 | 0.834 |

- **ILUT reuse:** The prototype rebuilt the operator when the matrix changed,
  kept its preconditioner fixed during each solve, and refreshed the factors
  when applications exceeded `max(12, 2 * reference)`, where `reference` was
  the first solve's application count after factorization. It also refactored
  and retried a failed solve. On the heat problem, default factorization count
  fell from 16 to 4, while preconditioner applications rose from 1,274 to
  1,451. On the nonlinear problem the counts changed from 15 to 7 and from
  706 to 877, respectively. A forced one-product GMRES budget exercised 12
  refactor-and-retry paths successfully; normal benchmark runs needed none.
- **ILUT row selection:** The scratch variant allocated sorting workspace once
  per factorization and skipped sorting already ordered rows. The partial
  variant additionally selected the largest entries when the fill limit was
  at most 16, falling back to the original sort for ties at the cutoff or
  larger limits. Both matched reference factor fingerprints in 1,080 varied
  test cases. Partial selection was slower than scratch alone with default
  settings, so it is not an unconditional improvement.
- **Adaptive GMRES:** The prototype used an initial relative tolerance of
  0.01, then `min(0.01, 0.5*(r_current/r_previous)**2)`, bounded below by
  the configured tolerance. It restarted with strict full Newton after a
  failed adaptive corrector. For the default heat problem, preconditioner
  applications fell from 1,274 to 400, with 182 GMRES solves instead of
  179. A deliberately limited adaptive corrector exercised the strict
  fallback successfully. The nonlinear default run took 26 accepted steps,
  versus 24 for the baseline, illustrating that the numerical trajectory can
  change.

The maximum error at the checked output times was approximately 2.104e-6 for
heat and at most 3.180e-7 for the nonlinear problem. These checks and the
library regression tests do not establish accuracy or robustness for other
models. The prototypes need broader nonlinear, mass-matrix, concurrency,
failure, and performance testing before production use.

With four OpenMP threads and one MKL thread, three tuned runs gave the
following median seconds. Threading and shared-machine noise can affect these
comparisons; measure on the target application and hardware.

| Variant | Heat | Nonlinear |
|---|---:|---:|
| Baseline | 1.649 | 1.292 |
| Reuse ILUT on matrix changes | 1.311 | 1.109 |
| Reuse ILUT sorting scratch | 1.388 | 0.836 |
| Scratch plus partial selection | 1.383 | 0.830 |
| Adaptive GMRES tolerance | 1.361 | 0.862 |

## Parallel Jacobian benchmark

[parallel_jacobian_benchmark.f90](parallel_jacobian_benchmark.f90) times
numerical Jacobian construction separately from a complete dense BDF solve. It
uses a thread-safe nonlinear, densely coupled manufactured problem with a known
solution and checks both the Jacobian and the integrated solution. Run the
finite-difference (`fd`, default) and automatic differentiation (`ad`) modes
separately:

```powershell
$env:OMP_DYNAMIC = "FALSE"
$env:OMP_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:MKL_DYNAMIC = "FALSE"
foreach ($threads in 1, 2, 4, 8) {
    .\build\benchmarks\parallel_jacobian_benchmark.exe 32 $threads 1000 fd
    .\build\benchmarks\parallel_jacobian_benchmark.exe 512 $threads 40 fd
    .\build\benchmarks\parallel_jacobian_benchmark.exe 128 $threads 20 ad
}
```

The arguments are state count (4--1024), requested Jacobian threads,
Jacobian repetitions, and mode. The unmeasured initial Jacobian records the
actual OpenMP team and number of threads that performed RHS work; runtime
limits can reduce the team. The reported Jacobian time is the mean after that
warm-up, while BDF time is for one solve. Repeat complete runs and compare both
times. `OMP_NUM_THREADS=1` limits other OpenMP work, but the Jacobian explicitly
requests the selected thread count. Set the thread controls for the BLAS
library in use and record relevant OpenMP settings.

### Example thread-scaling results

These are median Jacobian wall times from three runs using the commands above,
with an optimized GNU Fortran 15.2 build, LINALG 4.0.4, and Intel MKL on Windows.
The Intel i7-4790K has four physical cores and eight logical processors. Each
run reported the requested team and all its threads performing RHS work.
Maximum solution errors were below 2.0e-7.

| Workload | 1 thread | 2 threads | 4 threads | 8 threads |
|---|---:|---:|---:|---:|
| FD, 32 states | 0.033 ms | 0.063 ms | 0.073 ms | 0.101 ms |
| FD, 512 states | 57.6 ms | 30.0 ms | 20.1 ms | 15.2 ms |
| AD, 128 states | 24.8 ms | 13.0 ms | 7.4 ms | 6.8 ms |

For the 512-state FD case, median complete BDF solve times were 788, 498, 387,
and 339 ms, respectively. In two additional 16-thread runs with 15 Jacobian
repetitions each, Jacobian times were 17.4--18.6 ms. Small workloads can lose
to parallel scheduling overhead; eight threads here use logical processors,
not more threads than the machine has logical processors.

The two modes evaluate the same equations with different callback
implementations, so their absolute timings are not a controlled comparison of
AD against finite differences. This dense synthetic model also does not measure
nested parallelism inside a user-defined callback. The sparse benchmark
above supplies an analytical sparse Jacobian and does not exercise parallel
numerical Jacobian evaluation. Measure the actual application before selecting
a thread count or solver settings.
