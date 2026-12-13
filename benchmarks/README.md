# Benchmarks

The optional benchmarks can be built independently of the plotting examples.
For example, from the repository root with a single-configuration CMake
generator on Windows:

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_DIFFEQ_BENCHMARKS=ON
cmake --build build --config Release --target sparse_bdf_benchmark parallel_jacobian_benchmark
```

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
```

The optional arguments are grid size (4--160), maximum cross-step matrix
reuses, relative step-size reuse band, ILUT parallel work threshold, ILUT drop
tolerance, and relative GMRES tolerance. The last five default to the solver
settings; zero reuses disables cross-step reuse. Compare repeated runs with the
same optimized build, thread settings, tolerances, and error check. Fewer
factorizations need not mean a faster solve: an older iteration matrix can
increase corrector work. The reported factorization count is not a timing
breakdown; use a profiler to separate ILUT construction from GMRES and other
solver costs.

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
