# Integrator benchmarks

[Measured results](baseline.md) | [Solver settings](../src/kernel/solvers/README.md#linear-solvers-and-profiling)

The [benchmark program](variational_benchmark.f90) compares five integrators
in `integrators` mode and three BDF paths in `bdf` mode.
The `suite`, `single` and `batch` modes profile
only LINKAGE's fixed-step variational integrator, comparing dense Newton
LU and DIFFEQ reaction recovery with graph-ordered band LU for both tasks.

## Reproduce the study

Use a Release build and run each thread setting in a fresh process.
For example, from the repository root in PowerShell with Ninja and oneMKL:

```powershell
cmake -S . -B build\performance -G Ninja -DCMAKE_BUILD_TYPE=Release `
    -DCMAKE_Fortran_COMPILER=gfortran -DBUILD_TESTING=OFF `
    -DBUILD_LINKAGE_BENCHMARKS=ON -DBUILD_SHARED_LIBS=ON
cmake --build build\performance --target variational_benchmark
$exe = '.\build\performance\benchmarks\variational_benchmark.exe'
$env:OMP_DYNAMIC = 'FALSE'
$env:MKL_DYNAMIC = 'FALSE'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
& $exe integrators
& $exe bdf
& $exe suite

# One trajectory at a time: vary the library thread limit.
foreach ($n in 1,2,4) {
    $env:OMP_NUM_THREADS = "$n"
    $env:MKL_NUM_THREADS = "$n"
    & $exe single
}

# Independent trajectories: avoid nested BLAS teams.
$env:MKL_NUM_THREADS = '1'
foreach ($n in 1,2,4) {
    $env:OMP_NUM_THREADS = "$n"
    & $exe batch
}
```

Check the BLAS/LAPACK provider in the CMake cache. Other providers need
their own thread controls. A thread limit does not guarantee that a kernel
uses every thread. Keep diagnostic logging off during timed runs.

## Comparing integrators

`integrators` uses eight unit-mass, unit-inertia planar bodies with 1 m
between pins. Link $i$ starts at $0.7(i-1)$ radians from horizontal,
encoded in its mounts. Pin the first link to ground. Attach the other
seven to its tip for the wide hub, or each to its predecessor for the
narrow chain. Release from rest under gravity of 9.81 m/s² along negative
y. Both models have 24 coordinates and 16 scalar pin constraints.

Each solver returns times `0, 0.02, ..., 0.10` s. The reference uses
256 variational substeps per interval. A 128-substep run must agree to
within `1e-7`. This checks refinement, not agreement with an exact
solution. For every sample and every component of `[q,v,lambda,mu]`,
compute $\lvert\mathrm{value}-\mathrm{reference}\rvert /
\max(1,\lvert\mathrm{reference}\rvert)$. The maximum must
not exceed `1e-5`. The unit floor uses the numerical SI values to avoid
dividing by near-zero quantities. This checks instantaneous multipliers
as well as motion, not accuracy between samples.

Try equal absolute and relative tolerances from `1e-4` to `1e-11` in
decades for DIFFEQ, or 1 to 128 substeps by doubling for the variational
solver. The first passing setting is the warm-up, not a claim of optimum
tuning. Time five fresh solves using that setting, checking every history.
Report median wall time and the worst error including warm-up. Timing
includes solver setup, initial multiplier recovery, integration and copying
the result container. Model construction, reference runs, tuning, matrix
conversion and checks are excluded. Operation profiling is off.

## Joint-stop comparison

The `joint_stop_benchmark` compares BDF, dense Rosenbrock, KC4 and the
fixed-step variational solver on a unit-inertia planar rotor. It starts at
zero angle with speed 1 rad/s and hits an upper stop at 0.1 rad. Four cases
combine $k=10^4$ or $10^6$ N·m/rad with $c=0$ or $0.2\sqrt{kI}$, where
$I=1$ kg·m². The latter is a damping coefficient, not a prescribed
coefficient of restitution. Run the existing benchmark-enabled build:

```powershell
cmake --build build\performance --target joint_stop_benchmark
$env:OMP_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
& .\build\performance\benchmarks\joint_stop_benchmark.exe
```

The reference is KC4 with absolute and relative tolerances $10^{-11}$
and maximum step $2.5\times10^{-5}$ s. It is checked against KC4 at twice
that maximum step and against dense Rosenbrock at the reference settings;
the benchmark stops if either sampled state difference exceeds $10^{-6}$.
The undamped rotor also has an analytic trajectory covered by the element
tests. This is not a proof of reference accuracy for other models.

The adaptive comparisons use tolerances $10^{-6}$ and $10^{-9}$ with
maximum step 0.002 s. The variational solver uses 1, 2, 4 and 8 substeps
per output interval. All results are evaluated at 401 samples from 0 to
0.2 s, spaced 0.0005 s apart. The program reports accepted and failed
steps, elapsed time, maximum sampled angle, speed and effort differences
from the reference, sampled penetration, sampled peak effort and its time,
final mechanical energy, and maximum sampled position and velocity
constraint residuals. The peak values and time are **sampled**, not true
continuous maxima; reduce output spacing separately to assess that error.
Elapsed times are single runs, not controlled performance measurements.

For example, one single-threaded Windows run using gfortran 15.2.0,
RelWithDebInfo and oneMKL produced these results for the stiffer, damped
case ($k=10^6$, $c=200$). Errors are maximum absolute differences over
the stated samples; the reference's sampled peak torque was about
875.6 N·m and its final energy about 0.2878 J.

| Method | Tolerance or substeps | Accepted steps | Sampled torque error (N·m) | Final energy (J) |
| --- | ---: | ---: | ---: | ---: |
| BDF | $10^{-6}$ | 175 | 0.070 | 0.2878 |
| Rosenbrock | $10^{-6}$ | 141 | 0.0019 | 0.2878 |
| KC4 | $10^{-6}$ | 122 | 0.140 | 0.2878 |
| Variational | 1 | 400 | 58.37 | 0.3174 |
| Variational | 8 | 3200 | 0.634 | 0.2881 |

This example shows why constraint closure and successful steps alone do not
establish impact accuracy. It does **not** rank the methods at equal
accuracy or characterize spatial, closed-loop, multiple-stop or sustained
contact problems. The variational method has no contact-aware refinement;
its fixed step must resolve both free motion and the much shorter stop
response. All integrators need convergence checks, including sensitivity
to step settings and output sampling.

## Comparing BDF linear solvers

`bdf` uses the same two planar releases and adds the 24-body planar and
8- and 16-body spatial open zigzags described below. All use the six
output times and error metric above. Set both BDF tolerances to `1e-7`.
Check each history against 128 variational substeps per interval after
checking that 64 and 128 agree within `1e-7`. Each backend gets one
warm-up and five timed runs, rotating execution order.

- `dense`: standard GGL adapter and DIFFEQ's dense BDF.
- `direct`: [sparse BDF adapter](../src/kernel/solvers/README.md#sparse-bdf)
  with the custom solver cleared and `DIFFEQ_SPARSE_DIRECT` selected.
- `graph`: the same sparse adapter with LINKAGE's custom pivoted LU.

The sparse runs include graph construction. Comparing `direct` and
`graph` holds the Jacobian and mass representation fixed. Comparing
either against `dense` measures the whole sparse path, not LU alone.

## Variational workload and checks

Unit-mass bodies with identity inertia start at rest with alternating
half-link offsets $(0.5, \pm 0.25, 0)$ m. The first end is fixed to ground
by a revolute (2D) or spherical (3D) joint. Loop cases also pin the far
end. The zigzag avoids starting at a straight, singular closed pose.
Gravity is 9.81 m/s² along negative y (2D) or negative z (3D).

Both paths use 16 steps of 0.001 s, default Newton settings and three
stored samples including the initial state. Each run must complete all
steps and samples, return finite data and match the first dense run within
`1e-7` absolute over the entire saved matrix, including `lambda` and `mu`.
The reported gap is the largest component difference across runs, not an
estimate of physical integration error.

`suite` and `single` warm up each path once, alternate execution order and
report the median of five wall times. The phase values belong to that run,
not independent medians. `total_ms` includes validation and sample storage
but excludes model construction, copying results for comparison and checks.
The 64-bit Fortran system clock resolves short phases better than the
millisecond OpenMP timer on the baseline host.

The final five timing columns partition `other_step_ms` into inertia,
constraints, applied forces, residuals and the remainder (updates, checks,
workspace and timing overhead). See the
[profile fields](../src/kernel/solvers/README.md#linear-solvers-and-profiling).

`batch` first checks both methods against the serial reference. Each
`workers=` line measures 12 independent unprofiled solves with separate
integrators and the same read-only model. A static OpenMP loop includes
team entry and exit; result checks follow the timer. The program reports
the actual team size and median batch wall time after one warm-up and
five measured batches. Compare batch rates against the **one-worker batch**
for the same backend, not a single profiled solve.