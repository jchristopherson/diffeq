# Historical benchmark studies

These are archived investigations and measurements. Build instructions,
defaults, and benchmark names below may be outdated; use the current
[benchmark README](README.md) for running benchmarks and current comparisons.

The optional benchmarks can be built independently of the examples.
For example, from the repository root with a single-configuration CMake
generator on Windows:

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_DIFFEQ_BENCHMARKS=ON
cmake --build build --config Release --target sparse_bdf_benchmark sparse_rosenbrock_benchmark parallel_jacobian_benchmark dense_solver_benchmark rosenbrock_order_benchmark
```

## Dense solver benchmark and profiling

[dense_solver_benchmark.f90](dense_solver_benchmark.f90) runs one selected
solver per process. Its manufactured nonlinear ODE has a dense, state-dependent
Jacobian. For `i = 1..n`, it uses

```
y' = z' - D(y-z) + W(sin(q*y)-sin(q*z))
z_i = a_i (cos(2t) + 0.25 sin(3t))
a_i = 0.5 + 0.5 sin(pi i/(n+1))
D_ii = 0.5 + 3.5(i-1)/(n-1)       [nonstiff]
     = 5 + 95(i-1)/(n-1)           [other problems]
W_ij = (2/n) sin(ij/(n+1)).
```

The coupling frequency `q` is 8 for `strong` and `strong-fd`, and 1 for the
other problems. `stiff-fd` and `strong-fd` omit the analytical Jacobian
callback so the solver uses its finite-difference Jacobian. The standalone
analytical-Jacobian check still runs for every problem.
For `linear` and `linear-fd`, replace the nonlinear coupling by `W(y-z)`;
the resulting Jacobian is constant, although the forcing depends on time.
`linear-fd` uses finite differences instead of the analytical Jacobian.
For `transient`, add `0.25*a_i*exp(-D_ii*t)` to `z_i`, including its
derivative in the forcing. The initial state is `z(0)` and the exact solution
is `z(t)`. The program checks the Jacobian against finite differences away
from the solution and checks every output at `t = 0, 0.5, 1, 1.5, 2` against
the exact solution. For `transient`, it also checks `t = 0.005, 0.02` during
the initial decay.
Both integration tolerances are 1e-7; the maximum permitted absolute solution
error is 1e-4. This global-error check is not equivalent to the local error
tolerances. Integration failure, invalid arguments, nonfinite output, or an
accuracy failure produces a nonzero exit.

Arguments are `[solver [problem [states [repetitions [reuses [band]]]]]]`,
where `problem` is `stiff`, `nonstiff`, `transient`, `stiff-fd`, `strong`,
`strong-fd`, `linear`, or `linear-fd`. Defaults are
`bdf-modified stiff 64 5`; state count is 4--512 and repetitions must be
positive. The optional nonnegative reuse limit and finite nonnegative relative
step-size reuse band apply only to BDF. They default to the solver settings,
currently `20` and `0.3`; zero reuses disables cross-step reuse. Solver names
are `adams`, `bdf-full`, `bdf-modified`, `bdf-quasi`,
`rk23`, `rk45`, `rk853`, `tsit54`, `rosenbrock`, `kc4`, `kc5`,
`kc4-midpoint`, and `kc5-midpoint`. The midpoint variants enable the
Kennedy--Carpenter auxiliary-substep dense output option. The BDF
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
.\build\benchmarks\dense_solver_benchmark.exe bdf-modified transient 128 5 0 0
.\build\benchmarks\dense_solver_benchmark.exe bdf-modified transient 128 5 20 0.3
.\build\benchmarks\dense_solver_benchmark.exe bdf-modified transient 128 5 200 2.0
.\build\benchmarks\dense_solver_benchmark.exe kc4 strong 128 5
.\build\benchmarks\dense_solver_benchmark.exe kc4 strong-fd 128 5
.\build\benchmarks\dense_solver_benchmark.exe kc5-midpoint transient 128 3
.\build\benchmarks\dense_solver_benchmark.exe rosenbrock linear 128 3
.\build\benchmarks\dense_solver_benchmark.exe rosenbrock linear-fd 128 3
.\build\benchmarks\rosenbrock_order_benchmark.exe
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
function-level profiles. The BDF rows were rerun after the dense BDF changes
and the Rosenbrock row after row-sum caching; the other rows retain earlier
measurements.
Maximum checked errors ranged from 1.2e-9 to 6.93e-5.

| Solver | Nonstiff ms | Stiff ms | Stiff RHS / Jacobians / factorizations |
|---|---:|---:|---:|
| Adams | 0.910 | 2.106 | 324 / 0 / 0 |
| BDF full | 11.029 | 10.772 | 343 / 169 / 169 |
| BDF modified | 4.828 | 4.597 | 413 / 26 / 26 |
| BDF quasi | 5.708 | 6.636 | 538 / 5 / 5 |
| RK23 | 2.281 | 3.818 | 1177 / 0 / 0 |
| RK45 | 0.715 | 4.231 | 1267 / 0 / 0 |
| RK853 | 1.497 | 17.945 | 5866 / 0 / 0 |
| Tsitouras 54 | 0.731 | 3.758 | 1240 / 0 / 0 |
| Rosenbrock | 9.696 | 24.309 | 1730 / 247 / 247 |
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

#### Follow-up: residual work and reuse

A new instrumented baseline after the earlier residual-check change used the
same hardware and toolchain with an optimized static build, one OpenMP and MKL
thread, and dynamic teams disabled. Explicit `system_clock` intervals add
overhead and are inclusive, not sampling-profile measurements. For the stiff
128-state problem, mean time over five solves was 92.831 ms: matrix
preparation took 46.857 ms (including 20.533 ms LU and 7.248 ms condition
estimation), and stage solves took 28.593 ms (including 20.863 ms residual
checks). RHS callbacks took 17.819 ms and analytical Jacobians 2.348 ms.
There were 247 accepted steps, no rejections, 247 factorizations, 1,482 stage
solves, and no QR fallback. At 256 states, mean time was 333.991 ms, including
96.128 ms LU and 81.783 ms residual checks.

Two isolated prototypes retained the condition estimate, residual bound,
finite checks and QR fallback: cache each matrix's absolute row sums once per
factorization, and then additionally use BLAS `DGEMV` for the residual
matrix-vector product. The table shows medians of three interleaved process
runs, each the mean of two timed solves, in milliseconds. The isolated
prototypes were not retained; the library now implements row-sum caching,
but not the `DGEMV` change. The "Current" column is the pre-caching baseline.

| Problem | States | Current | Cached row sums | Cached + DGEMV |
|---|---:|---:|---:|---:|
| Stiff | 32 | 10.07 | 9.43 | 9.00 |
| Stiff | 64 | 24.91 | 22.88 | 22.37 |
| Stiff | 128 | 82.24 | 77.04 | 70.41 |
| Stiff | 256 | 339.22 | 292.24 | 263.32 |
| Stiff | 512 | 1588.72 | 1523.55 | 1404.54 |
| Nonstiff | 128 | 33.17 | 32.02 | 28.81 |
| Transient | 128 | 94.67 | 86.75 | 80.15 |
| Strong, finite-difference Jacobian | 64 | 76.83 | 75.15 | 71.90 |

Printed step, callback and factorization counts and maximum errors matched
across variants. Both passed the core, dense-output, event, and callback-status
test executables, but the existing core tests printed floating-point exception
flags. This is not exhaustive extreme-value or cross-BLAS validation. Cached
row sums are replaced whenever a new LU factorization is accepted. `DGEMV`
can change rounding and therefore fallback decisions. The workspace is also
shared by BDF and Kennedy--Carpenter.

An additional experimental variant retained a just-accepted step size when
the controller proposed an increase of at most 10%, and reused factors only
when the newly formed matrix matched the previous matrix exactly. It used the
cached + DGEMV prototype above; this changes the adaptive trajectory and is not
a library option. Three interleaved process runs, each the mean of three
solves, gave:

| Problem | States | Cached + DGEMV ms | Exact-factor experiment ms | Factorizations before / after |
|---|---:|---:|---:|---:|
| Linear, analytical Jacobian | 128 | 66.15 | 54.52 | 247 / 160 |
| Linear, analytical Jacobian | 256 | 259.19 | 199.55 | 247 / 152 |
| Linear, finite-difference Jacobian | 128 | 304.79 | 316.05 | 247 / 249 |
| Stiff, changing Jacobian | 128 | 69.28 | 71.15 | 247 / 249 |

Maximum checked errors stayed below 1e-4. Finite-difference rounding prevented
exact matches in this run. This optimization is workload-dependent, adds
comparison work, and needs reverse integration, rejection, mass-matrix,
event, and convergence testing before any opt-in implementation.

By contrast, an ODE-only experiment that refreshed the Jacobian every five
accepted steps (and on a failed retry) showed substantial order loss despite
refactoring for the actual step size. For `y' = y^2`, `y(0)=1`, fixed steps
to `t=0.5`, errors for 40, 80 and 160 steps were `1.504e-9`, `9.837e-11`,
and `6.281e-12` with the current method, versus `7.891e-5`, `1.977e-5`,
and `4.959e-6` with the frozen Jacobian. The observed orders approach four
and two, respectively. On the adaptive strong 64-state case, freezing also
increased accepted/rejected steps from 248/0 to 1,042/357. A passing global
error check alone does not establish order or stiff/DAE reliability; stale
Jacobians or mismatched factors should not be adopted for this method without
appropriate method order conditions and broader validation.

[rosenbrock_order_benchmark.f90](rosenbrock_order_benchmark.f90) reproduces
the current method's fixed-step convergence check at 20, 40 and 80 steps; it
fails if the last two observed refinement orders fall below 3.3. Rejected-step
time-derivative reuse and state-dependent mass-matrix costs remain unmeasured.
Do not remove the condition estimate or residual check merely to save time.

### Dense BDF performance investigation

The following comparisons measured isolated prototypes before their adoption.
The build, hardware, and thread settings match the
Rosenbrock investigation above. Each time is the median of three interleaved
process runs, each the mean of three timed solves, in milliseconds. Explicit
`system_clock` instrumentation adds overhead. In every prototype and its
baseline, the local `factored` flag in the dense Newton iteration was
initialized to false to make cross-step reuse bookkeeping deterministic. The
production implementation now also initializes the flag.

**Matrix reuse.** On transient 128, modified Newton with the prior QR-only
solve gave:

| Maximum reuses / step band | Time | RHS evaluations | Factorizations |
|---|---:|---:|---:|
| 0 / 0 | 83.829 | 670 | 170 |
| 20 / 0.3 (default) | 35.794 | 720 | 26 |
| 200 / 2.0 | 46.634 | 980 | 17 |

More aggressive reuse saved factorizations but increased RHS work and runtime.
The LU-first prototype below showed the same tradeoff. This does not imply
that the default is optimal for other systems.

**Full and modified Newton.** The previous dense path requested QR only.
An isolated prototype instead used the shared workspace's LU-first path,
retaining its condition estimate, residual check, and rank-revealing QR
fallback. QR factorization in the baseline is lazy and occurs during the
first workspace solve, not the factor-setup call alone.

| Problem | States | Full QR | Full LU-first | Modified QR | Modified LU-first |
|---|---:|---:|---:|---:|---:|
| Stiff | 128 | 72.495 | 35.017 | 23.404 | 13.633 |
| Stiff | 256 | 379.283 | 140.164 | 87.703 | 48.251 |
| Transient | 128 | 146.443 | 68.855 | 35.836 | 23.044 |
| Transient | 256 | 760.341 | 285.740 | 122.564 | 76.758 |

For these comparisons the printed step, RHS, Jacobian, and factorization
counts and maximum checked errors matched. The production implementation now
uses the LU-first path. Regression tests also cover singular and
ill-conditioned corrector matrices, a state-dependent mass, and an index-1
DAE; they cannot establish equivalent behavior for every system.

**Quasi-Newton.** For transient 256, one instrumented baseline averaged
about 57 ms per solve in QR rank-one updates, out of 173 ms total; that
interval is not a sampling profile. A separate prototype skipped the update
when the residual after a correction was at most 10% of its prior value,
retaining the previous factors. It did not use the LU-first prototype:

| Problem | States | Baseline | Conditional updates |
|---|---:|---:|---:|
| Stiff | 128 | 32.428 | 25.986 |
| Stiff | 256 | 94.461 | 59.699 |
| Transient | 64 | 14.337 | 14.875 |
| Transient | 128 | 49.084 | 42.391 |
| Transient | 256 | 173.442 | 139.241 |

On transient 256, QR updates fell from 284 to 174 per solve, but accepted
steps changed from 169 to 175 and RHS evaluations from 991 to 993. On
transient 64 the prototype was slower, with RHS evaluations increasing from
924 to 1,032. Maximum checked errors in the table were at most 8.7e-7.
The production implementation now uses conditional updates by default.
They change the nonlinear iteration and can alter convergence and accuracy.
For example, the existing pendulum DAE at tolerances 1e-9 had maximum
constraint error about 1.1e-5 with conditional updates and 1.2e-5 with the
previous unconditional updates; neither result should be taken as a general
DAE accuracy guarantee.
A separate scratch-reuse/triangular-solve experiment did not consistently
improve performance. An algebraic secant simplification was faster in some
cases but assumes an exact linear solve and needs substantial numerical
validation; it should not be adopted on these measurements alone.

All timings and accuracy checks are specific to these manufactured problems,
output times, build, and machine. The prototypes are independent and their
benefits cannot be added together.

After implementation, uninstrumented transient benchmark runs on the same
machine and settings gave the following median milliseconds over three
processes, each averaging three solves:

| States | Full Newton | Modified Newton | Quasi-Newton |
|---|---:|---:|---:|
| 64 | 21.364 | 7.597 | 14.334 |
| 128 | 69.186 | 22.604 | 42.574 |
| 256 | 281.227 | 75.638 | 138.556 |

### Kennedy--Carpenter Jacobian and factorization study

KC4 and KC5 use simplified Newton with the exact current stage residual and
one factorization of `M - h*gamma*J` across the implicit stages. The
Jacobian persists across steps until Newton converges slowly or fails.
Factors are invalidated when that Jacobian is refreshed, the step coefficient
changes, or a state-dependent mass is recomputed. Newton failure with a stale
Jacobian refreshes it and retries; failure with a current Jacobian rejects
the step. The contraction-rate refresh test is 0.03.

The measurements below used isolated prototypes and the same GNU Fortran,
MKL, hardware, and single-thread settings as the Rosenbrock study. Times are
medians of three interleaved process runs, each averaging three timed solves.
Explicit `system_clock` instrumentation adds overhead; these are not sampling
profiles. The prototypes have **not** been applied to the library.

On `stiff` with 128 states, the baseline performed 75 factorizations for KC4
and 46 for KC5, but evaluated each analytical Jacobian only once. In one
KC4 run averaging 33.2 ms per solve, factor setup took about 11.0 ms and
stage iterations 21.2 ms, of which linear solves took 13.0 ms. The latter is
included in stage time; interval timings and timer overhead should not be
added as independent costs.

**Jacobian reuse.** An isolated comparison refreshed the Jacobian at each
accepted step. On `strong` at 128 states, more frequent refreshes reduced
Newton/RHS work enough to win with the cheap analytical Jacobian, while the
finite-difference Jacobian made refresh much more expensive:

| Solver / Jacobian | Reuse ms | Refresh ms | RHS reuse / refresh | Jacobians reuse / refresh |
|---|---:|---:|---:|---:|
| KC4 analytical | 43.642 | 39.367 | 1,159 / 952 | 2 / 72 |
| KC5 analytical | 36.562 | 32.519 | 1,044 / 879 | 4 / 42 |
| KC4 finite difference | 46.318 | 137.791 | 1,417 / 10,240 | 2 / 72 |
| KC5 finite difference | 43.788 | 90.044 | 1,560 / 6,297 | 4 / 42 |

RHS counts include finite-difference evaluations. Each comparison passed the
benchmark's exact-solution check; the counts and timings depend on Jacobian
cost and how rapidly it changes. Lowering the contraction-rate refresh
threshold from 0.03 to 0.01 gave 41.829 -> 40.100 ms for KC4 and
38.055 -> 33.473 ms for KC5 with the analytical Jacobian in a separate
interleaved comparison. With finite differences, the same change gave
48.308 -> 60.832 ms and 44.461 -> 61.872 ms, respectively. An adaptive
refresh policy would need to weigh actual Jacobian cost against additional
Newton work rather than simply refresh more often.

**Reuse factors at a different step size.** A separate prototype kept the
old factorization when `abs(h_new - h_factor) <= band*abs(h_factor)`, but
still evaluated the stage residual at the actual new step size. On a failed
iteration with mismatched factors it refactored for the current step and
retried before the existing Jacobian-refresh/rejection logic. It reduced
factorizations, but often increased RHS and stage-solve work:

| Stiff problem | Baseline ms | 5% band ms | Factorizations baseline / 5% | RHS baseline / 5% |
|---|---:|---:|---:|---:|
| KC4, 128 | 33.441 | 32.200 | 75 / 41 | 823 / 969 |
| KC4, 256 | 127.001 | 118.997 | 76 / 41 | 833 / 986 |
| KC5, 128 | 25.417 | 26.775 | 46 / 31 | 679 / 824 |
| KC5, 256 | 90.978 | 95.031 | 46 / 31 | 664 / 811 |

At 10%, KC5 stiff 128 took 29.847 ms versus 25.391 ms, and Jacobian
evaluations rose from 1 to 7: slow convergence can also trigger refreshes
when the factorization, rather than the Jacobian, is stale. The 1% band saved
few factors. Normal 1%, 5%, and 10% runs did not exercise the retry; a
deliberately aggressive 100% band on `strong` KC5 exercised one exact-factor
retry successfully. This experiment needs broader failure and numerical
testing and is not an unconditional improvement.

**Retain an accepted step size.** Another prototype left the controller's
rejection behavior unchanged. After an accepted step, if it proposed a
larger step no more than 15% above the current one, and current factors
were available with no pending Jacobian refresh, the prototype kept the
current step instead. Thus the retained factorization still matched the
actual step. This changes the adaptive trajectory and can add steps.

| Problem | Baseline ms | Retained-step ms | Factorizations baseline / retained |
|---|---:|---:|---:|
| KC4 stiff, 128 | 32.605 | 29.277 | 75 / 49 |
| KC4 stiff, 256 | 129.073 | 108.706 | 76 / 50 |
| KC5 stiff, 128 | 25.587 | 22.555 | 46 / 30 |
| KC5 stiff, 256 | 92.030 | 87.292 | 46 / 31 |
| KC4 transient, 256 | 153.934 | 138.256 | 90 / 63 |

For transient with 128 states at a tighter `1e-8` tolerance in the isolated
benchmark, KC5 changed from 48.344 to 48.210 ms and from 76 to 55
factorizations; at 256 states it changed from 171.131 to 160.374 ms and
76 to 55 factorizations. The checks passed, but the smaller case shows that
fewer factorizations need not translate to a meaningful speedup. The
retained-step prototype and the 10% factor-band prototype passed the main
solver, dense-output, and callback-status regression executables. Before
adoption, validate accuracy, long-term step-size behavior, reverse integration,
step limits, rejected steps, events, and state-dependent/singular mass
matrices. In particular, a state-dependent mass invalidates factors even when
the step size is retained.

**KC5 transient accuracy.** At the benchmark's `1e-7` tolerances, KC5 fails
the `1e-4` global-error check for transient 128 and 256 states: maximum
errors are approximately 1.057e-4 and 1.181e-4 at `t = 0.005`. For the
128-state baseline, the adjacent accepted states at `t = 0.0017235` and
`0.0107804` had errors about 1.6e-10 and 2.0e-6. A separate cubic Hermite
interpolation using the *exact* solution and derivatives at those rounded
endpoints has error about 1.065e-4 at `t = 0.005`, strongly implicating
the current cubic dense output rather than factor reuse. Tightening the
integration tolerances to `1e-8` reduced the checked error to 2.31e-5, still
well above the requested local tolerance.

The optional `kc5-midpoint` mode now computes an error-controlled auxiliary
midpoint and uses two cubic pieces. In a subsequent GNU Fortran 15.2 `-O3`
Windows shared-library build with Intel MKL and one OpenMP and MKL thread, one
process with three timed solves gave the following results:

| Transient states | Default error at `t = 0.005` | Midpoint maximum checked error | Midpoint mean time |
|---|---:|---:|---:|
| 128 | 1.057e-4 | 5.875e-6 | 71.4 ms |
| 256 | 1.181e-4 | 2.634e-6 | 246.1 ms |

These are different runs, not a controlled timing comparison. The midpoint
mode can change Jacobian refreshes and the main step trajectory. The
additional implicit solves can be expensive, and neither local tolerances nor
these examples guarantee interpolation
accuracy. For singular mass matrices the option instead uses three auxiliary
states and a quartic, avoiding potentially inconsistent algebraic derivatives;
it does not enforce nonlinear DAE constraints between states.
In one additional five-solve run of `stiff 128`, default KC5 averaged 27.0 ms
and midpoint KC5 averaged 51.3 ms; their maximum checked errors were
6.625e-7 and 3.845e-7, respectively.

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

## Sparse Rosenbrock comparison

[sparse_rosenbrock_benchmark.f90](sparse_rosenbrock_benchmark.f90) uses the
same heat equation, grid range, output times, tolerances, analytical CSR
Jacobian, exact discrete solution, and error limit as the sparse BDF benchmark.
It reports the same solve statistics, making the two paths directly
comparable. The default grid is 80-by-80. Its arguments are
`[grid [drop [gmres_tol [reuse_ilu]]]]`; the latter three default to
Rosenbrock's settings, and `reuse_ilu` defaults to `0`. Run both programs
repeatedly with the same Release build and single-thread environment; compare
medians, errors, and work counts rather than relying on one timing.

```powershell
cmake --build build --config Release --target sparse_bdf_benchmark sparse_rosenbrock_benchmark
$env:OMP_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
.\build\benchmarks\sparse_bdf_benchmark.exe 80
.\build\benchmarks\sparse_rosenbrock_benchmark.exe 80
.\build\benchmarks\sparse_bdf_benchmark.exe 80 20 0.3 262144 0.01 0.0001 1
.\build\benchmarks\sparse_rosenbrock_benchmark.exe 80 0.01 0.0001 1
```

The final pair applies the same ILUT drop tolerance, GMRES tolerance, and
matrix-change ILUT reuse to each solver; sparse BDF's adaptive GMRES option is
left disabled. This linear diffusion problem compares solver paths but does
not predict relative performance for nonlinear systems or DAEs. Factorization
counts do not expose GMRES iterations or time within callbacks; use a sampling
profiler to locate the dominant costs before changing implementation.

An exploratory 160-by-160 comparison used GNU Fortran 16.1.0, LINALG 4.0.4,
Release `-O3`, an Intel Core i7-10850H, and one OpenMP thread. Each time is the
median of three independent process runs. The tuned cases use ILUT drop
tolerance `0.01` and GMRES tolerance `1e-4`; adaptive GMRES is disabled.

| Solver | Configuration | Median seconds | Jacobians / ILUT factorizations | Maximum error |
|---|---|---:|---:|---:|
| BDF | Defaults | 2.798 | 16 / 16 | 2.104e-6 |
| BDF | Tuned, no ILUT reuse | 1.552 | 16 / 16 | 2.104e-6 |
| BDF | Tuned, ILUT reuse | 1.128 | 16 / 2 | 2.104e-6 |
| Rosenbrock | Defaults | 3.573 | 29 / 29 | 6.105e-7 |
| Rosenbrock | Tuned, no ILUT reuse | 2.346 | 39 / 39 | 1.218e-6 |
| Rosenbrock | Tuned, ILUT reuse | 1.172 | 33 / 2 | 1.006e-6 |

Both tuned-and-reused runs were within the benchmark error limit of `2e-4`.
Relative to the tuned cases without reuse, ILUT reuse reduced median time by
27% for BDF and 50% for Rosenbrock. At this size the tuned-and-reused times
were close; BDF took about 4% less time, which should not be treated as a
general ranking. Reuse changes GMRES convergence and thus can also change the
step sequence; compare accuracy and work counts along with wall time.

Potential follow-up optimizations suggested by the implementation and counts:

- The Rosenbrock path assembles `A` by constructing a diagonal CSR matrix and
  subtracting the Jacobian on each step. It then rebuilds the owned CSR
  operator when preparing the matrix, even if only values changed. Reusing the
  CSR pattern and updating values in place could avoid allocations and copies
  when the callback preserves its sparsity structure; see
  [diffeq_rosenbrock.f90](../src/singlestep/implicit/diffeq_rosenbrock.f90)
  and [diffeq_sparse_workspace.f90](../src/diffeq_sparse_workspace.f90).
- Rosenbrock performs six GMRES stage solves per attempted step. The sparse
  workspace delegates each solve to GMRES, whose Krylov basis and scratch are
  allocated per call. Reusable GMRES work arrays could reduce allocation
  traffic, particularly for large systems and tight tolerances.
- This constant-Jacobian workload used 29--39 Rosenbrock Jacobian evaluations
  versus 16 for BDF. A safe, opt-in constant-Jacobian contract could avoid
  repeated callback work for such models; automatic reuse for general
  state-dependent Jacobians would need safeguards and accuracy checks.

These are candidates rather than profiled hotspots; sampling profiles and
measurements on non-constant Jacobians are needed before prioritizing them.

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
