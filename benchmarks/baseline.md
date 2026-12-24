# Integrator performance baseline

Windows, Intel Core i7-4790K at 4 GHz (4 cores, 8 logical processors),
GNU Fortran 15.2.0, Release `-O3`, shared libraries, Intel oneMKL 2026.2,
GNU OpenMP and DIFFEQ 3.7.0. Dynamic teams disabled. See the
[reproduction commands, model and checks](README.md). These are elapsed
times on one host, not performance guarantees. Each row uses five timed
runs after warm-up. Short cases are particularly sensitive to system load.

## Five integrators at the same accuracy target

**These are end-to-end solution times**, not factorization times. Each
column uses one eight-body planar mechanism, released from rest under
gravity. All five integrators return six samples from 0 to 0.10 s on one
thread. Each run must stay within `1e-5` scaled error over all saved
positions, velocities and both multiplier blocks. See the
[accuracy test and refinement procedure](README.md#comparing-integrators).

| Integrator | Wide hub (ms) | Narrow chain (ms) |
| --- | ---: | ---: |
| DIFFEQ BDF | 23.234 | 27.046 |
| DIFFEQ Rosenbrock | 41.663 | 41.238 |
| DIFFEQ Kennedy–Carpenter 4 | 33.246 | 26.756 |
| DIFFEQ Kennedy–Carpenter 5 | 60.416 | 38.882 |
| LINKAGE fixed-step variational | 1.023 | 0.504 |

The hub has a wide band, not a fully populated matrix. The variational
integrator selected dense LU for the hub (`N=40`, `w=34`) and banded LU
for the chain (`N=40`, `w=11`). All four DIFFEQ integrators used their
native dense GGL paths on **both** models. The columns change the physical
connectivity, not just the factorization. To isolate the latter, see the
[variational backend comparison](#fixed-step-variational-integrator-backend-comparison).

| Integrator | Hub setting | Steps | Max error | Chain setting | Steps | Max error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BDF | 1e-7 | 31 | 4.20e-6 | 1e-7 | 31 | 1.35e-6 |
| Rosenbrock | 1e-7 | 26 | 6.93e-6 | 1e-8 | 26 | 2.22e-6 |
| Kennedy–Carpenter 4 | 1e-6 | 16 | 6.70e-6 | 1e-6 | 13 | 5.06e-6 |
| Kennedy–Carpenter 5 | 1e-7 | 26 | 2.95e-6 | 1e-7 | 19 | 2.67e-6 |
| Variational | 2 substeps | 10 | 2.71e-6 | 2 substeps | 10 | 2.93e-6 |

Settings are equal absolute and relative tolerances for DIFFEQ or steps
per output interval for the variational method. Steps count accepted
internal steps. Doubling the reference resolution from 128 to 256 substeps
changed the hub and chain histories by `4.96e-10` and `5.38e-10`,
respectively, under the same metric.

The variational method met the target with just ten 0.01 s steps. BDF
was the fastest adaptive method on the hub. On the chain, BDF and
Kennedy–Carpenter 4 were within about 1% of each other. These short,
smooth releases include startup costs; they do not establish rankings
for stiff drives, long trajectories or tighter error targets.

## BDF: dense and sparse Newton solves

All three columns use **DIFFEQ BDF** with absolute and relative tolerances
of `1e-7`. Times are single-thread median milliseconds for six samples
through 0.10 s, including setup and initial reactions. The two sparse
columns use the same graph-colored GGL Jacobian. Only the last uses
LINKAGE's custom Newton solver. See the [BDF protocol](README.md#comparing-bdf-linear-solvers).

| Model | Bodies | Dense | Sparse direct | Custom graph | Dense / custom | Steps | Max scaled error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Planar hub | 8 | 25.79 | 44.63 | 45.82 | 0.56x | 31 | 4.20e-6 |
| Planar chain | 8 | 25.95 | 24.16 | 23.31 | 1.11x | 31 | 1.35e-6 |
| Planar zigzag | 24 | 283.17 | 106.66 | 92.08 | 3.08x | 27 | 5.00e-6 |
| Spatial zigzag | 8 | 330.29 | 323.21 | 289.85 | 1.14x | 27 | 5.69e-6 |
| Spatial zigzag | 16 | 1381.40 | 843.88 | 623.28 | 2.22x | 29 | 1.25e-6 |

Within each row all three paths took the same number of accepted steps
and matched the refined reference to the reported precision. The error
includes rates and both multiplier blocks. Dense BDF remains preferable
on the hub: shared endpoints limit which columns can be perturbed together.
On the 24-link planar chain, most of the improvement was already present
with sparse direct. Switching from sparse direct to the custom solver
reduced total time by another 14% there and 26% on the 16-link spatial
chain. These are end-to-end differences, not isolated factorization times.

## Fixed-step variational integrator: backend comparison

All tables from here onward profile **only `variational_integrator`**.
Dense and banded are two linear algebra choices for the same fixed-step
method. Dense uses DIFFEQ to initialize instantaneous multipliers, **not**
to advance time. Banded uses graph-ordered LU for both operations.

### One thread, 16 steps and three load samples

Milliseconds per solve. `N` counts coordinates plus constraints; `w` is
the reordered half-bandwidth. Speedup is dense time divided by banded time.

| Model | Bodies | N | w | Dense | Banded | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Planar open | 8 | 40 | 11 | 1.00 | 0.53 | 1.87x |
| Planar open | 16 | 80 | 11 | 3.11 | 1.79 | 1.73x |
| Planar open | 32 | 160 | 11 | 11.66 | 5.13 | 2.28x |
| Planar open | 64 | 320 | 11 | 42.16 | 10.99 | 3.84x |
| Planar open | 128 | 640 | 11 | 261.38 | 32.99 | 7.92x |
| Planar loop | 64 | 322 | 11 | 41.21 | 7.33 | 5.62x |
| Spatial open | 32 | 352 | 23 | 93.59 | 30.09 | 3.11x |
| Spatial open | 64 | 704 | 23 | 477.52 | 80.40 | 5.94x |
| Spatial loop | 32 | 355 | 23 | 92.23 | 30.25 | 3.05x |

The largest absolute difference across saved times, coordinates, rates and
both multiplier blocks was `4.441e-15`. The narrowest measured order was
40; no crossover below that was established. These chains do not establish
a speedup for wide graphs such as stars.

### Where the time went

Milliseconds from the same suite. Newton includes packing, LU and back
solution. Other step work includes force, momentum, mass, constraint and
derivative evaluation. Recovery includes both continuous GGL balances.
Validation and sample storage account for the remaining time.

| Model | Method | Setup | Newton | Other step | Recovery |
| --- | --- | ---: | ---: | ---: | ---: |
| Planar open 128 | Dense | 0.008 | 160.94 | 39.76 | 60.52 |
| Planar open 128 | Banded | 0.064 | 4.05 | 25.88 | 2.47 |
| Planar loop 64 | Dense | 0.004 | 27.21 | 5.08 | 8.76 |
| Planar loop 64 | Banded | 0.016 | 1.94 | 4.59 | 0.67 |
| Spatial open 64 | Dense | 0.009 | 308.37 | 90.76 | 77.75 |
| Spatial open 64 | Banded | 0.023 | 10.58 | 64.59 | 4.49 |
| Spatial loop 32 | Dense | 0.005 | 54.71 | 23.89 | 13.29 |
| Spatial loop 32 | Banded | 0.010 | 4.98 | 22.93 | 2.03 |

For 128 planar links, the LU array shrinks from `640*640` to `34*640`
doubles. Applying the ordering to recovery matters too: keeping the dense
initializer would leave an expensive operation at every stored time.
About 78% of the banded planar run and 80% of the banded spatial open
64-body run now fall outside Newton linear algebra and recovery, in the
other step work. Profile those operations before further tuning LU. The
current dense mass and Jacobian arrays still limit scaling.

### Inside the variational integration step

A second one-thread `suite` run with finer timers breaks down **other
step work** for `VI_BANDED`. Times are milliseconds summed over 16 steps.
The last column is the full solve from this run, including Newton linear
algebra and reaction recovery. Do not combine these measurements with
the earlier run above.

| Model | Inertia | Constraints | Forces | Residuals | Remaining step work | Full solve |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Planar open 128 | 9.44 | 4.46 | 0.024 | 6.11 | 2.63 | 29.02 |
| Planar loop 64 | 1.95 | 2.36 | 0.010 | 1.46 | 0.45 | 9.05 |
| Spatial open 64 | 14.50 | 37.07 | 0.094 | 8.25 | 3.45 | 78.74 |
| Spatial loop 32 | 2.86 | 18.47 | 0.038 | 1.99 | 0.44 | 30.57 |

For the planar chain, inertia and residual construction together consumed
54% of the full solve. The next experiment should replace dense mass
copies and products with per-body operations. In space, constraint values
and Jacobians together consumed 47% of the open-chain solve and 60% of
the loop solve. Test reusing endpoint geometry and assembling only the
affected body blocks there. These timings do not separate differentiation
from assembly. Force evaluation is cheap here because these models have
gravity but no dampers or motor callbacks.

### One trajectory, varying library threads

Separate `single` runs, median milliseconds. oneMKL verbose diagnostics
confirmed a four-thread limit for dense LU in a separate diagnostic run.
The integration steps themselves are sequential.

| Model | Method | 1 thread | 2 threads | 4 threads |
| --- | --- | ---: | ---: | ---: |
| Planar open 128 | Dense | 269.48 | 207.82 | 199.60 |
| Planar open 128 | Banded | 35.86 | 30.94 | 37.09 |
| Spatial open 64 | Dense | 443.03 | 350.98 | 348.02 |
| Spatial open 64 | Banded | 96.19 | 87.92 | 114.06 |

Four threads sped up dense solves by 1.35x and 1.27x. Both banded cases
were fastest with two threads in this run, but four were slower than one.
There is little factorization work left to distribute. Start with one
thread and measure before increasing it.

### Independent simulations

Twelve planar 64-body open chains per batch, one MKL thread per solve.
Batch timer resolution was 1 ms. Efficiency is speedup divided by workers.

| Method | Workers | Batch ms | Solves/s | Speedup | Efficiency |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dense | 1 | 520 | 23.08 | 1.00x | 100% |
| Dense | 2 | 286 | 41.96 | 1.82x | 91% |
| Dense | 4 | 169 | 71.01 | 3.08x | 77% |
| Banded | 1 | 92 | 130.43 | 1.00x | 100% |
| Banded | 2 | 48 | 250.00 | 1.92x | 96% |
| Banded | 4 | 30 | 400.00 | 3.07x | 77% |

All concurrent histories agreed with the serial dense reference within
`1.776e-15`. For sweeps, distribute trajectories first. These numbers do
not measure BDF or Rosenbrock thread scaling.