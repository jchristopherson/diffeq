# Benchmarks

## Build and run

Build the optional programs from the repository root. This example uses a
Windows Ninja Release build; use a separate build directory for each compiler.
Install and initialize the appropriate compiler, BLAS/LAPACK and OpenMP
runtime first.

```powershell
cmake -S . -B benchmarks\compiler-gfortran -G Ninja `
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER=gfortran `
  -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ `
  -DBUILD_DIFFEQ_BENCHMARKS=ON -DBUILD_DIFFEQ_EXAMPLES=OFF `
  -DBUILD_TESTING=OFF -DBUILD_SHARED_LIBS=OFF `
  -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF -DBLA_VENDOR=Intel10_64_dyn
cmake --build benchmarks\compiler-gfortran --target dense_solver_benchmark `
  sparse_bdf_benchmark sparse_rosenbrock_benchmark `
  parallel_jacobian_benchmark rosenbrock_order_benchmark
```

For IFX, initialize the Visual Studio and oneAPI environments in the same
command shell that configures and builds the project. For example, from a
Developer Command Prompt after running oneAPI `setvars.bat`:

```cmd
cmake -S . -B benchmarks\compiler-ifx -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER=ifx -DCMAKE_C_COMPILER=cl -DCMAKE_CXX_COMPILER=cl -DBUILD_DIFFEQ_BENCHMARKS=ON -DBUILD_DIFFEQ_EXAMPLES=OFF -DBUILD_TESTING=OFF -DBUILD_SHARED_LIBS=OFF -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF -DBLA_VENDOR=Intel10_64_dyn
cmake --build benchmarks\compiler-ifx --target dense_solver_benchmark sparse_bdf_benchmark sparse_rosenbrock_benchmark parallel_jacobian_benchmark rosenbrock_order_benchmark
```

Use the same dependency versions and BLAS for both builds. CMake can fetch
dependencies, or `FETCHCONTENT_SOURCE_DIR_LINALG`,
`FETCHCONTENT_SOURCE_DIR_AUTODIFF`, and `FETCHCONTENT_SOURCE_DIR_ARPACK` can
select matching local source checkouts. Build outputs below are under
`benchmarks\compiler-gfortran\benchmarks`; substitute `compiler-ifx` for IFX.

```powershell
$env:OMP_NUM_THREADS = "1"
$env:OMP_DYNAMIC = "FALSE"
$env:OMP_MAX_ACTIVE_LEVELS = "1"
$env:MKL_NUM_THREADS = "1"
$env:MKL_DYNAMIC = "FALSE"
$env:MKL_THREADING_LAYER = "SEQUENTIAL"
$env:OPENBLAS_NUM_THREADS = "1"
$bin = ".\benchmarks\compiler-gfortran\benchmarks"
& "$bin\dense_solver_benchmark.exe" rosenbrock stiff 64 30
& "$bin\sparse_bdf_benchmark.exe" 80
& "$bin\sparse_rosenbrock_benchmark.exe" 80
& "$bin\parallel_jacobian_benchmark.exe" 128 4 100 fd
& "$bin\rosenbrock_order_benchmark.exe"
```

### Programs and arguments

| Program | Arguments and purpose |
|---|---|
| [dense_solver_benchmark.f90](dense_solver_benchmark.f90) | `[solver [problem [states [repetitions [reuses [band]]]]]]`; defaults `bdf-modified stiff 64 5`. States: 4--512. `reuses` and `band` are nonnegative BDF-only cross-step reuse controls. |
| [sparse_bdf_benchmark.f90](sparse_bdf_benchmark.f90) | `[grid [reuses [band [work [drop [gmres_tol [reuse_ilu [adaptive [solver]]]]]]]]]`; grid 4--160, default 80; reuse and adaptive flags are 0 or 1. |
| [sparse_rosenbrock_benchmark.f90](sparse_rosenbrock_benchmark.f90) | `[grid [drop [gmres_tol [reuse_ilu [solver]]]]]`; grid 4--160, default 80; reuse is 0 or 1 and defaults to 0. |
| [parallel_jacobian_benchmark.f90](parallel_jacobian_benchmark.f90) | `[states [threads [repetitions [fd\|ad]]]]`; defaults `256 1 10 fd`. States: 4--1024; threads: 1--states. Reports both Jacobian and BDF-solve times. |
| [rosenbrock_order_benchmark.f90](rosenbrock_order_benchmark.f90) | No arguments. Fixed-step convergence check, not a timing benchmark. |

Dense solvers are `adams`, `bdf-full`, `bdf-modified`, `bdf-quasi`, `rk23`,
`rk45`, `rk853`, `tsit54`, `rosenbrock`, `kc4`, `kc5`, `kc4-midpoint`,
and `kc5-midpoint`. Problems are `stiff`, `nonstiff`, `transient`,
`stiff-fd`, `strong`, `strong-fd`, `linear`, and `linear-fd`; `-fd` selects
finite-difference Jacobians. The midpoint variants enable auxiliary dense
output. See the [archived studies](historical-studies.md) for problem
equations and earlier investigations; historical instructions and results
may be outdated.

The sparse benchmarks accept `direct`, `ilut`, `amg`, or `pardiso` as the
last argument. They default to `ilut`, as does the library. AMG requires an SPD
iteration matrix; PARDISO requires an enabled PARDISO build. Iterative-only
controls have no effect on direct solves.

### Exploratory sparse solver comparison

One process run per method on the 40-by-40 heat problem (1,600 equations),
GNU Fortran 16.1 Release, LINALG 4.1.0, OpenBLAS, and one OpenMP/BLAS thread
gave the following solve times. Both GMRES methods used tolerance `1e-8`;
ILUT used drop tolerance `0.01`. Preconditioner reuse and adaptive GMRES were
disabled. All runs passed the benchmark's `2e-4` accuracy check. These single
runs do not establish a general ranking; repeat and profile on the target
problem, especially because sparse LU fill can increase memory and runtime.

| Method | BDF (s) | Rosenbrock (s) |
|---|---:|---:|
| Native direct LU | 0.252 | 0.376 |
| GMRES/ILUT | 0.076 | 0.089 |
| GMRES/AMG | 0.173 | 0.180 |

```powershell
foreach ($method in "direct", "ilut", "amg") {
    & "$bin\sparse_bdf_benchmark.exe" 40 20 0.3 262144 0.01 1e-8 0 0 $method
    & "$bin\sparse_rosenbrock_benchmark.exe" 40 0.01 1e-8 0 $method
}
```

Timed programs select the finer reported resolution of `system_clock` and
OpenMP's wall clock. Dense timing includes integration and requested
interpolation, excludes retrieval and validation, and averages repeated solves
after one warm-up. Sparse timing covers one solve, without a separate warm-up.
The Jacobian program warms up its Jacobian calculation, times repeated
calculations, and separately times one BDF solve. All runs check the computed
solution; numerical Jacobians are checked against an analytical result.
Errors outside the checks or on other workloads are not bounded by these
tests. For reproducible comparisons, repeat whole processes, interleave
variants, and record environment and compiler settings.

### Measurement environment

The tables below were measured on Windows, Intel Core i7-4790K (four physical
cores, eight logical processors), with GNU Fortran 15.2.0 and Intel IFX
2026.2.1, Ninja, static Release builds (`-O3` and `/O2`, respectively), and
interprocedural optimization disabled. Both linked Intel oneMKL 2026.2
`mkl_rt`, with sequential MKL, one OpenMP thread except where noted, and
dynamic teams disabled. LINALG was checkout `97c4818b`, autodiff `95ad1a7`,
and ARPACK `315a4ac`; DIFFEQ was `74e88b3` plus the benchmark clock changes.
Compiler defaults, different OpenMP runtimes and numerical trajectories are
part of this comparison. Times are medians of three independent process runs,
interleaved GNU/IFX, IFX/GNU, GNU/IFX; each dense run averages 30 timed
solves unless noted. They are exploratory wall times, not universal compiler
rankings; shared-machine noise was substantial in some cases.

## Dense benchmark comparisons

The dense manufactured nonlinear ODE has a known solution and dense
state-dependent Jacobian. `nonstiff` and `stiff` vary the decay rates; the
local tolerances are `1e-7` and maximum checked output error must be below
`1e-4`. The comparison uses 64 states and analytical Jacobians. Commands:

```powershell
foreach ($solver in "adams", "bdf-full", "bdf-modified", "bdf-quasi",
    "rk23", "rk45", "rk853", "tsit54", "rosenbrock", "kc4", "kc5") {
    foreach ($problem in "nonstiff", "stiff") {
        & "$bin\dense_solver_benchmark.exe" $solver $problem 64 30
    }
}
```

| Solver | Nonstiff GNU ms | Nonstiff IFX ms | Stiff GNU ms | Stiff IFX ms |
|---|---:|---:|---:|---:|
| Adams | 0.955 | 0.762 | 2.655 | 1.846 |
| BDF full Newton | 11.119 | 16.374 | 10.639 | 17.967 |
| BDF modified Newton | 4.266 | 4.801 | 4.196 | 5.149 |
| BDF quasi-Newton | 4.926 | 8.913 | 5.519 | 11.023 |
| RK23 | 1.894 | 1.913 | 3.677 | 3.681 |
| RK45 | 0.832 | 0.635 | 4.279 | 3.730 |
| RK853 | 1.910 | 1.490 | 21.086 | 17.922 |
| Tsitouras 54 | 0.767 | 0.684 | 4.126 | 3.988 |
| Rosenbrock | 9.434 | 12.694 | 29.170 | 37.587 |
| Kennedy--Carpenter 4 | 5.279 | 6.901 | 8.592 | 14.118 |
| Kennedy--Carpenter 5 | 3.473 | 4.208 | 7.281 | 9.744 |

Maximum checked errors across the table were `6.922e-5` for both compilers
(KC5 nonstiff); timings alone do not compare accuracy. For example, stiff
BDF quasi-Newton used 5 GNU versus 6 IFX factorizations. Stiff Rosenbrock
GNU runs ranged from 22.664 to 32.955 ms, so its median is especially noisy.

The untimed Rosenbrock order check integrates `y' = y^2`, `y(0) = 1`, to
`t = 0.5` with 20, 40 and 80 fixed steps. It requires both observed refinement
orders to exceed 3.3:

| Compiler | Error, 20 steps | Error, 40 steps | Error, 80 steps | Observed order, 40 / 80 |
|---|---:|---:|---:|---:|
| GNU | 2.1529e-8 | 1.5036e-9 | 9.8365e-11 | 3.8398 / 3.9341 |
| IFX | 2.1529e-8 | 1.5036e-9 | 9.8367e-11 | 3.8398 / 3.9341 |

## Sparse benchmark comparisons

Both sparse programs solve the same five-point heat equation with an
analytical CSR Jacobian. The 80-by-80 grid has 6,400 equations and 31,680
Jacobian nonzeros. Both use `1e-6` local tolerances and require error below
`2e-4` against the known discrete solution at three output times. They use
the then-default ILUT drop tolerance of `2.220446049250313e-16` and GMRES
tolerance of `1.4901161193847656e-8`, with preconditioner reuse disabled.
These settings differ from the current defaults.

| Solver | GNU ms | IFX ms | Jacobians / ILUT factorizations | Maximum error |
|---|---:|---:|---:|---:|
| BDF | 667.069 | 859.157 | 16 / 16 | 2.0911e-6 |
| Rosenbrock | 1204.141 | 1085.786 | 29 / 29 | 1.8163e-7 |

GNU Rosenbrock ranged from 754.728 to 1211.076 ms; the apparent ordering is
not reliable. The single linear diffusion problem does not establish
performance on nonlinear models, DAEs, or other sparsity patterns.

## Effects of opt-in optimizations

### Sparse ILUT reuse and adaptive GMRES

With the same 80-by-80 problem and historical ILUT/GMRES tolerances, the two
reuse and adaptive BDF flags select ILUT reuse after matrix changes and adaptive GMRES.
Rosenbrock supports the ILUT reuse flag, not adaptive GMRES. Each entry is
the median of three single-solve processes per compiler.

```powershell
& "$bin\sparse_bdf_benchmark.exe" 80 20 0.3 262144 2.220446049250313e-16 1.4901161193847656e-8 0 0
& "$bin\sparse_bdf_benchmark.exe" 80 20 0.3 262144 2.220446049250313e-16 1.4901161193847656e-8 1 0
& "$bin\sparse_bdf_benchmark.exe" 80 20 0.3 262144 2.220446049250313e-16 1.4901161193847656e-8 0 1
& "$bin\sparse_bdf_benchmark.exe" 80 20 0.3 262144 2.220446049250313e-16 1.4901161193847656e-8 1 1
& "$bin\sparse_rosenbrock_benchmark.exe" 80 2.220446049250313e-16 1.4901161193847656e-8 1
```

| Solver / enabled controls | GNU ms | IFX ms | ILUT factorizations | Maximum error |
|---|---:|---:|---:|---:|
| BDF, neither | 576.434 | 785.332 | 16 | 2.0911e-6 |
| BDF, reuse | 379.045 | 577.366 | 3 | 2.0911e-6 |
| BDF, adaptive GMRES | 472.183 | 574.943 | 16 | 2.0911e-6 |
| BDF, both | 241.375 | 349.624 | 2 | 2.0911e-6 |
| Rosenbrock, reuse | 310.578 | 528.979 | 2 | 1.8160e-7 |

The BDF baseline here is a separate measurement of the historical settings shown
above. Reuse and adaptive tolerances can alter convergence and trajectories;
fewer factorizations do not guarantee lower runtime. Recheck solution accuracy
and convergence on the application.

### Parallel numerical Jacobians

For the dense 128-state Jacobian workload, `fd` and `ad` are separate
callback implementations. Timings are milliseconds, medians of three
processes, with 100 FD or 20 AD Jacobian repetitions per process. Requested
and observed teams and active RHS workers were 1 or 4 respectively; other
OpenMP work and MKL remained single-threaded. This is not a controlled
comparison of FD versus AD callback cost.

```powershell
foreach ($mode in "fd", "ad") {
    foreach ($threads in 1, 4) {
        $reps = if ($mode -eq "fd") { 100 } else { 20 }
        & "$bin\parallel_jacobian_benchmark.exe" 128 $threads $reps $mode
    }
}
```

| Mode / Jacobian threads | GNU Jacobian ms | IFX Jacobian ms | GNU BDF solve ms | IFX BDF solve ms |
|---|---:|---:|---:|---:|
| FD / 1 | 1.202 | 0.861 | 22.767 | 20.879 |
| FD / 4 | 0.415 | 0.355 | 15.664 | 19.621 |
| AD / 1 | 23.785 | 7.372 | 312.691 | 100.624 |
| AD / 4 | 6.872 | 3.267 | 110.268 | 63.368 |

The checked maximum solution error was `1.531e-7`. Small workloads or
oversubscribed machines can lose to thread overhead. The numerical Jacobian
thread option does not accelerate the analytical CSR Jacobian above.

### Kennedy--Carpenter midpoint dense output

On `stiff 128`, midpoint output adds auxiliary implicit solves. Times are
medians of three processes, each averaging five solves; errors are maximum
checked output errors.

| Solver / output | GNU ms | IFX ms | Factorizations | Maximum error |
|---|---:|---:|---:|---:|
| KC4 default | 29.654 | 40.329 | 75 | 1.5802e-7 |
| KC4 midpoint | 56.880 | 83.854 | 149 | 9.4490e-8 |
| KC5 default | 22.014 | 31.008 | 46 | 6.6245e-7 |
| KC5 midpoint | 43.187 | 58.303 | 88 | 3.8447e-7 |

Run, for example, `& "$bin\dense_solver_benchmark.exe" kc5-midpoint stiff 128 5`.
On `transient 128`, the default KC5 output failed the `1e-4` check on both
compilers (`1.0571e-4` at `t = 0.005`); midpoint passed with maximum error
`5.8752e-6` in one process per compiler. These checks do not guarantee
interpolation accuracy or DAE constraint satisfaction.

### BDF matrix reuse settings

Cross-step reuse is already enabled by default; changing the limit and band is
optional tuning. On `transient 128`, the following medians use five solves per
process. More reuse reduced factorizations but did not minimize time:

| Maximum reuses / band | GNU ms | IFX ms | Factorizations | Maximum error |
|---|---:|---:|---:|---:|
| 0 / 0 | 43.217 | 67.246 | 170 | 4.7354e-7 |
| 20 / 0.3 (default) | 22.399 | 25.349 | 26 | 4.5025e-7 |
| 200 / 2.0 | 28.281 | 30.061 | 17 | 4.5851e-7 |

Run, for example, `& "$bin\dense_solver_benchmark.exe" bdf-modified transient 128 5 200 2.0`.
Defaults need not be optimal for other systems.
