# LINKAGE

LINKAGE is a Fortran 2018 library for the **kinematics and dynamics of
rigid-body mechanisms**. Describe the links, where they connect and what
drives them. You can then trace a four-bar coupler path, predict how an arm
responds to a motor torque, or calculate the torque and bearing loads needed
to follow a prescribed motion.

**New here?** [Run a first simulation](#your-first-simulation) ·
[Watt linkage example](#watt-six-bar-linkage) ·
[Build and install](#build-test-and-install) ·
[Use LINKAGE in another project](#use-linkage-in-another-project)

**Modeling:** [Supported problems](#what-can-i-model) ·
[Architecture and API](#architecture-and-api) ·
[Examples with plots](#examples)

**Numerics:** [Choosing a solver](#choosing-a-solver) ·
[Solver limitations](#setting-up-and-checking-a-solve) ·
[Performance](#solver-performance) · [Threading](#openmp-and-threading) ·
[Benchmarks](benchmarks/baseline.md)

## Build Status
[![CMake](https://github.com/jchristopherson/linkage/actions/workflows/cmake.yml/badge.svg)](https://github.com/jchristopherson/linkage/actions/workflows/cmake.yml)

## What can I model?

| If you know… | You can find… | Start with |
| --- | --- | --- |
| Joint displacements in a serial chain | Where the next body or tool is | [Arm with a slider](src/kernel/README.md#serial-example-a-rotating-arm-with-a-slider) |
| A crank angle and an initial assembly configuration | The remaining planar positions and a coupler path | [Four-bar linkage](#planar-four-bar-linkage) |
| Initial positions, speeds and applied loads | How a mechanism moves and what its joints carry | [Spatial pendulum](#spatial-conical-pendulum) |
| A desired length or angle over time | Required actuator effort and the response of unpowered joints | [Driven arm](#two-link-arm-with-a-driven-shoulder-and-a-spring-damped-elbow) |

Build **serial chains, branches, parallel linkages and closed loops** by
connecting bodies to each other or to ground. The model identifies joints
that close loops. A closed graph does not guarantee independent equations:
avoid redundant constraints and check for singular configurations.

- **Robotics:** Describe a fixed-base serial chain with
  [standard or modified Denavit-Hartenberg parameters](src/application/robotics/README.md),
  compute tool poses, and build a physical mechanism for dynamics.
- **Planar (2D):** Motion is in the xy plane with revolute pins about z and
  prismatic sliders along an in-plane axis. Use this reduction for four-bars
  and slider-cranks. It supports position closure and time integration.
- **Spatial (3D):** Use fixed, revolute, prismatic, cylindrical, universal,
  spherical or planar joints. A planar *joint* allows two translations and
  one rotation in a spatial model. It does not select the 2D solver. See the
  [local axes and allowed motions](src/kernel/README.md#joint-conventions).

### Loads, motors and prescribed motion

The distinction is **which quantity you supply**. Apply a torque to predict
rotation; prescribe rotation to calculate the required torque.

| Input | How to define it |
| --- | --- |
| Gravity | Supply a world acceleration vector, e.g. `[0.0d0,-9.81d0,0.0d0]`. |
| Linear spring, damper or motor | Connect two attachment frames, or mount on a prismatic joint with `joint_id`. |
| Torsional spring, damper or rotary motor | Set `hinge` to the index of a revolute joint. Torque acts about its local z axis. |
| Constant or controlled effort | Use an `effort_motor` law; set its `command(t,position,speed)` callback for a time history or feedback law. |
| Compliant joint stops | Attach a `compliant_stop` to a revolute or prismatic joint, with separate elements for the lower and upper stops. |
| Prescribed motion | Supply a `motion_constraint` with a `profile` returning `[position,speed,acceleration]` for a frame separation, revolute angle or signed prismatic translation. |

Use separate elements on the same mount for spring, damper and motor terms.
The [force law and feedback example](src/kernel/dynamics/README.md#force-elements)
and [prescribed drive example](src/kernel/solvers/README.md#prescribed-motion)
show both approaches. The [compliant arm](#two-link-arm-with-a-driven-shoulder-and-a-spring-damped-elbow)
uses a smooth quintic move followed by a hold.

Joint stops have finite stiffness and damping, so penetration is expected;
they are not hard constraints. Spatial revolute stops use a principal-angle
branch and cannot track multiple turns. See
[stop definitions and limitations](src/kernel/dynamics/README.md#compliant-joint-stops).

## Your first simulation

Save this complete program as `main.f90`. It needs no plotting library.
If LINKAGE is not installed yet, follow the [build instructions](#build-test-and-install)
and then [compile this program](#use-linkage-in-another-project).

A rotor turns about a pin through its mass center. A torsional spring
pulls it back toward zero. The default body has unit mass, its mass
center at the body origin and unit inertia about z. Release it from
one radian with no initial speed, gravity or damping.

```fortran
program rotor
    use iso_fortran_env, only : real64
    use linkage
    implicit none
    real(real64), parameter :: zero(3) = 0.0d0
    type(rigid_body) :: body(1)
    type(mechanism) :: assembly
    type(planar_mechanism) :: model
    type(linkage_results) :: history
    type(linkage_solve_status) :: result
    type(linkage_newton_solver) :: solver
    real(real64), allocatable :: q(:), v(:)
    integer :: status

    ! Pin the mass center to ground. Joint 1 has a 4 N m/rad spring.
    body(1)%frames = [rigid_pose()]
    call assembly%initialize(body, [joint(revolute_joint,0,1)], &
        [rigid_pose()], zero, &
        [force_element(hinge=1, law=linear_spring(stiffness=4.0d0))])
    ! One joint: release at 1 radian with zero speed.
    call solver%assemble(assembly, model, [1.0d0], [1], &
        [1.0d0], [0.0d0], q, v, status)
    if (status /= SOLVE_SUCCESS) error stop "initialization failed"
    call solve_linkage(model, [0.0d0,0.5d0,1.0d0], q, v, history, result)
    if (result%code /= SOLVE_SUCCESS) then
        print *, "Solve status and backend code:", result%code, result%backend_code
        error stop "integration failed"
    end if
    print *, history%time()
    print *, history%joint_angle(1)
end program
```

The first line prints times `0.0, 0.5, 1.0` seconds. The second prints
angles of approximately `1.0000, 0.5403, -0.4161` radians. The negative
angle means the rotor has swung past equilibrium. The exact angle here
is $\cos(2t)$. `solve_linkage` uses adaptive BDF by default. It checks
the initial state and computes the required multipliers. For fixed-step
variational integration and additional options, see the
[simple solver guide](src/kernel/solvers/README.md#simple-solver-and-joint-space-initialization).

## Architecture and API

Start with `use linkage`. The [umbrella module](src/linkage.f90) exposes
the modeling, simple solver and results types. The advanced adaptive
interface also uses solver and DAE types from `diffeq`. You do not need to
assemble matrices or implement joint equations to get started.

| Step | Types and calls to look for | What they do |
| --- | --- | --- |
| 1. Describe the hardware | `rigid_body`, `rigid_pose`, `joint`, `force_element` | Set mass properties, attachment frames, connections and loads. |
| 2. Assemble it | `mechanism%initialize` | Copy the physical definition, including ground frames and gravity, and identify loops. |
| 3. Prepare the state | `nonlinear_solver%assemble`, for example `linkage_newton_solver` | Build a model and obtain consistent positions and rates from joint-space inputs, with an explicit base pose and velocity for floating components. |
| 4. Advance time | `solve_linkage` | Return mechanical history and solver statistics. The [solver guide](src/kernel/solvers/README.md) also shows advanced solver configuration. |
| 5. Ask physical questions | `linkage_results` | Query positions, velocities, accelerations, forces, moments, energy and constraint errors by body, joint or element ID. |

### Conventions to know before changing the example

- **Indices:** Ground is body `0`. Moving bodies, joints, elements and
  frames start at `1`. In `joint(kind,body_a,body_b,frame_a,frame_b)`,
  each frame number belongs to its own body and defaults to `1`.
- **Frames and units:** Body attachments are relative to the body origin;
  ground attachments are in world coordinates. Specify inertia about the
  mass center. Use radians and consistent units, for example meters,
  kilograms and seconds. See [frames and joints](src/kernel/README.md)
  and [rotations and quaternions](src/kernel/kinematics/README.md).
- **Initial state:** The joint-space initializers can construct `q` and `v`
  from joint coordinates and speeds. When supplying body states directly, give
  positions and rates in body order. Each planar body contributes
  `[x_cm,y_cm,theta]`. Each
  spatial body contributes `[x_cm,y_cm,z_cm,qw,qx,qy,qz]` and matching
  rates, **not** three angular velocities. Start with closed joints,
  unit quaternions and rates consistent with the constraints and drives.
  See [spatial initialization](src/kernel/solvers/README.md#spatial-dynamics).
- **Results:** Each row is a requested output time. Try
  `history%body_position(1)`, `history%joint_force_history(1)` or
  `history%element_effort(1)`. A joint reaction defaults to the load
  on body B at the attachment in world axes. Use `on_a=.true.` for the
  other side. Actuator effort is separate from the ideal bearing load.
  See the [results query table](src/kernel/solvers/README.md#mechanical-results).
- **Ownership:** Reinitialize the assembly and analysis model after
  changing their inputs. Keep callbacks and the data they refer to alive
  while using the model or querying results.

For the implementation behind these types, see the [source directory guide](src/README.md).

## Documentation
- [Fortran API documentation](https://jchristopherson.github.io/linkage/)

## Build, test and install

### Dependencies

Use **CMake 3.24 or newer**, a Fortran 2018 compiler with OpenMP support,
and a C compiler. The commands below use Ninja. Git and network access
are needed when CMake fetches missing dependencies.

| Dependency | Purpose | How it is obtained |
| --- | --- | --- |
| OpenMP for Fortran | Parallel runtime and threading support | Required from the compiler toolchain, even for one thread. |
| [LINALG](https://github.com/jchristopherson/linalg) | Linear algebra and sparse matrices | CMake requests 4.2.1, otherwise fetches `v4.2.1`. LINALG locates BLAS, LAPACK and ARPACK-NG or fetches reference implementations. |
| [autodiff](https://github.com/jchristopherson/autodiff) | Derivatives of spatial constraints | CMake requests 1.1, otherwise fetches `main`. |
| [DIFFEQ](https://github.com/jchristopherson/diffeq) | Differential-algebraic equation (DAE) integration and numerical results | CMake requests 3.7.0, otherwise fetches `v3.7.0`. Rebuild dependent binaries when upgrading from 3.6.x. |
| [nonlin](https://github.com/jchristopherson/nonlin) | Nonlinear equation solving | CMake requests 3.3.0, otherwise fetches `v3.3.0`. |
| [FPLOT](https://github.com/jchristopherson/fplot) and [Gnuplot](https://gnuplot.info/) | Example plots only | CMake requests FPLOT 1.11 or fetches `v1.12.0`. Install Gnuplot separately with PNG support. |

### Build from source

From the repository root, using a single-configuration generator:

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build -R "^linkage[.]" --output-on-failure
cmake --install build --prefix "$HOME/linkage-install"
```

Choose a writable prefix outside the source tree. The install includes
the library, Fortran module files and CMake package. The test filter
selects LINKAGE tests; omit `-R "^linkage[.]"` to include tests discovered
from dependencies. The `gfortran-debug-static`, `gfortran-debug-shared`,
`ifx-debug-static` and `ifx-debug-shared` configure presets also enable tests.

Add these options to the configure command as needed:

| Option | Effect |
| --- | --- |
| `-DBUILD_SHARED_LIBS=ON` | Build shared libraries instead of static libraries. |
| `-DBUILD_LINKAGE_EXAMPLES=ON` | Build the [plotting programs](#reproducing-the-plots). |
| `-DBUILD_LINKAGE_BENCHMARKS=ON` | Build the [timing and profiling program](benchmarks/README.md). |
| `-DCMAKE_PREFIX_PATH=...` | Search existing installation prefixes for dependency packages. |

### Use LINKAGE in another project

In a separate directory, put the [rotor program](#your-first-simulation)
in `main.f90` and create this `CMakeLists.txt` beside it:

```cmake
cmake_minimum_required(VERSION 3.24)
project(first_linkage LANGUAGES Fortran C)
find_package(linkage CONFIG REQUIRED)
add_executable(rotor main.f90)
target_link_libraries(rotor PRIVATE linkage::linkage)
```

Use the same Fortran compiler and compatible version as the library:
compiled `.mod` files are compiler-specific. The imported target supplies
module search paths and transitive link dependencies.

```sh
cmake -S . -B out -G Ninja -DCMAKE_PREFIX_PATH="$HOME/linkage-install"
cmake --build out
./out/rotor
```

If dependencies were installed elsewhere, include their prefixes in the
quoted, semicolon-separated `CMAKE_PREFIX_PATH` list. The installed package
looks them up; it does not download them. For shared builds, make the
runtime libraries discoverable as well. For example, on Windows PowerShell
run `$env:PATH = "$HOME\linkage-install\bin;$env:PATH"` before `.\out\rotor.exe`.

## OpenMP and threading

Start with one thread for a single simulation. The time steps depend on
each other; increasing the thread count does not run them concurrently.
A threaded BLAS may accelerate large dense factorizations, but small or
banded solves may be faster with one thread.

For a parameter sweep, parallelize **independent simulations**. Give
each worker its own solver, DAE container, working state and results.
Share only immutable inputs. Callbacks must be deterministic and
thread-safe: they can run at repeated trial times and during result queries.
Limit the inner math library to one thread to avoid creating a team
inside every worker.

For example, to run an OpenMP sweep with four workers and Intel oneMKL
in PowerShell:

```powershell
$env:OMP_NUM_THREADS = '4'
$env:OMP_DYNAMIC = 'FALSE'
$env:MKL_NUM_THREADS = '1'
```

`MKL_NUM_THREADS` is specific to oneMKL. Use the equivalent control for
your BLAS provider. These settings do not create a sweep by themselves;
see the [OpenMP batch example](benchmarks/variational_benchmark.f90)
and [thread scaling measurements](benchmarks/baseline.md#independent-simulations).

## Choosing a solver

**If you know the input motion and only need positions**, use a
[nonlinear solver](src/kernel/solvers/README.md#nonlinear-solvers), such
as `linkage_newton_solver%solve`. It holds the specified coordinates fixed
and solves for the remaining coordinates that close a planar or spatial
linkage. Use the previous solution as the next starting guess to follow
the same assembly branch, as in the
[four-bar sweep](#planar-four-bar-linkage). It does not compute forces.
If you need the torque required to produce a known motion, use
[prescribed motion](src/kernel/solvers/README.md#prescribed-motion) with a
dynamic solver instead.

**For dynamics, start with `bdf` if you are unsure.** All five integrators
below work with planar and spatial models. The first four are adaptive
DIFFEQ methods. The last uses a fixed step chosen by the user.

| Fortran type | Method | When to use it |
| --- | --- | --- |
| `bdf` | Variable-order backward differentiation (orders 1–5) | A good starting point for stiff springs, strong damping or widely separated time scales. It reuses previous steps, so it is particularly useful on long, smooth stretches of motion. |
| `rosenbrock` | Fourth-order, linearly implicit | Try this for stiff systems when repeated nonlinear iterations are expensive. Its stages reuse a linear system rather than performing a Newton solve at each stage. |
| `kennedy_carpenter_4` | Fourth-order, diagonally implicit Runge–Kutta | A good choice for short transients or simulations that restart frequently. It needs no multistep history. The [compliant arm](examples/compliant_arm.f90) uses it to capture braking and elbow oscillations. |
| `kennedy_carpenter_5` | Fifth-order, diagonally implicit Runge–Kutta | Try this for smooth motion at tight tolerances. It uses more stages than the fourth-order method, so compare cost at the accuracy you need. |
| `variational_integrator` | Second-order, fixed-step constrained integration | Choose this for long, lightly damped or conservative motion when you want to study energy and momentum over many cycles. Resolve the fastest motion with a sufficiently small step and check for accumulated phase error. |

**Joint stops:** KC4 and dense Rosenbrock are worth comparing with BDF for
short stop transients; select tolerances and maximum steps by convergence,
not by solver name. The fixed-step variational solver also supports stops,
but a stiff stop can require far smaller steps than free motion. It does not
automatically detect contact or refine steps, and its implicit damping does
not make the elastic position update unconditionally stable. Compare
penetration, rebound and stop loads under refinement and use sufficiently
dense output: sampled peaks can miss the true peak. Our
[four-case stop comparison](benchmarks/README.md#joint-stop-comparison)
is illustrative, not evidence of general solver superiority.

### Setting up and checking a solve

**Rosenbrock limitation (DIFFEQ 3.7.0):** Use dense Rosenbrock for spatial
linkages. Its sparse path requires a mass matrix constant in both time and
state, whereas the spatial quaternion mass matrix changes with orientation.
The planar mass matrix is constant and meets this requirement. Sparse
Rosenbrock also lacks the dense solver's rank-revealing QR fallback.
Installing a custom linear solver does not remove these restrictions.

- **DIFFEQ:** Use `configure_planar_dae` or `configure_spatial_dae`, then
  initialize the multipliers and check the initial state. The stabilized
  GGL formulation has a singular mass matrix, so explicit Runge–Kutta
  methods and `adams` are not suitable. To switch between the four adaptive
  methods, change the imported solver type and its declaration, not the
  mechanism.   See the [planar](src/kernel/solvers/README.md#planar-dynamics) and
  [spatial](src/kernel/solvers/README.md#spatial-dynamics) examples.
- **Variational:** Pass the model and consistent `[q,v]` directly to
  `solve`. Use [uniform output times](#fixed-steps-with-a-coarser-output-grid)
  and increase `substeps` to refine the solution. The Newton tolerance
  controls how closely each step satisfies its equations, not the accuracy
  of the trajectory.
- **Check the design:** `constraint_analysis` reports the rank, mobility and
  redundant joints of a model, and `get_last_estimate` recovers the
  coordinates of a failed solve. See
  [constraint diagnostics](src/kernel/solvers/README.md#constraint-diagnostics).
- **Either approach:** Repeat the solve with tighter adaptive tolerances
  or twice as many fixed substeps. Compare the quantities that matter at
  matching times, such as peak joint loads or the timing of a swing.
  [Small constraint residuals do not guarantee accurate timing](#constraint-drift-and-phase-drift).

### Solver performance

See the [five-integrator timing comparison](benchmarks/baseline.md#five-integrators-at-the-same-accuracy-target)
for a wide hub and a narrow chain at the same sampled accuracy target.

**BDF:** For long planar or spatial chains, try the opt-in
[sparse BDF adapter](src/kernel/solvers/README.md#sparse-bdf). It groups Jacobian
evaluations by connectivity and reorders the Newton system. In the
[BDF comparison](benchmarks/baseline.md#bdf-dense-and-sparse-newton-solves),
it was 3.08 times as fast as dense BDF on a 24-link planar chain and
2.22 times as fast on a 16-link spatial chain. Dense BDF was faster on
the eight-body hub. The standard DAE adapters still default to dense BDF.

**Variational:** The default `VI_AUTO` uses graph-ordered banded LU when the Newton system
has at least 40 unknowns and the band factors take less space than dense
LU. Long chains and narrow loops benefit most. Use `VI_DENSE` to check a
solution against dense LU and DIFFEQ reaction recovery, or `VI_BANDED`
to force the graph path. This changes the linear algebra, not the step size.

On the [benchmark host](benchmarks/baseline.md), a 128-link planar chain
took 33 ms instead of 261 ms, including instantaneous loads. For parameter
sweeps, four independent OpenMP workers delivered about three times the
throughput of one. Four BLAS threads did **not** improve a single banded
trajectory. See [profiling a solve](src/kernel/solvers/README.md#linear-solvers-and-profiling)
and [running the benchmarks](benchmarks/README.md) to check your model.

## Examples

| Program | What to look for |
| --- | --- |
| [Watt six-bar](#watt-six-bar-linkage) | Initialize a two-loop mechanism in joint space and solve with the simple interface. |
| [Stewart platform](#stewart-platform) | Drive six linear actuators and observe the platform's six-component motion. |
| [Planar four-bar](#planar-four-bar-linkage) | Follow one assembly branch through a crank revolution and plot the coupler path. |
| [Planar slider-crank](#planar-slider-crank) | Close a mixed revolute-prismatic loop and plot slider position through one revolution. |
| [Conical pendulum](#spatial-conical-pendulum) | Recover the support force of a spherical joint in three dimensions. |
| [Compliant arm](#two-link-arm-with-a-driven-shoulder-and-a-spring-damped-elbow) | Separate drive torque, spring torque, damping and bearing loads. |
| [Pendulum solver comparison](#one-pendulum-two-integrators-bdf-and-variational) | Solve one model twice and distinguish phase error from constraint drift. |

[Build the examples and reproduce the plots](#reproducing-the-plots).

### Watt six-bar linkage

The [Watt linkage example](examples/watt_linkage.f90) uses the simple
interface for five moving links and two closed loops. Joint-angle guesses
select the assembly shown below; one independent joint angle and speed
determine its initial state. The example plots joint angles and the path of
point F, and reports a pivot force and constraint drift.

![Initial configuration of the Watt six-bar linkage](examples/images/watt_linkage.svg)

Build and run the [examples](#reproducing-the-plots) to generate
`watt_angles.png` and `watt_path.png`. The schematic shows the initial
configuration, not the entire motion.

![Watt linkage input and coupler angles](examples/images/watt_angles.png)
![Watt linkage coupler midpoint path](examples/images/watt_path.png)

### Stewart platform

The [Stewart platform example](examples/stewart_platform.f90) drives a
2 m diameter rigid platform using six ideal, massless linear actuators.
The base has the same diameter; the platform starts 0.8 m above it, with
each actuator approximately 1.053 m long. In the top view, the base mounts
form pairs (1, 4), (3, 6), and (2, 5), while the platform mounts form
pairs (1, 2), (3, 4), and (5, 6). Actuator numbers match the plots.

![Stewart platform attachment layout and initial geometry](examples/images/stewart_platform.svg)

Each actuator follows $L(t) = L_0 + 0.01(1 - \cos(2\pi f t))$ m, with
frequencies of 0.11, 0.14, 0.18, 0.22, 0.26 and 0.30 Hz, respectively.
The profiles start at rest and have a 20 mm peak-to-peak stroke. Over
20 seconds they produce motion in all six coordinates. The example checks
actuator tracking, constraint drift and the six-DOF actuator Jacobian at
every output sample. The legs impose prescribed distance constraints;
their inertia, actuator dynamics and physical collisions are not modeled.

The first plot shows world position of the platform center of mass and
roll, pitch and yaw of the platform relative to world axes, using an
intrinsic z-y-x (yaw-pitch-roll) convention. The second shows actuator
lengths measured from the computed poses, not just the input commands.

![Stewart platform center-of-mass position and orientation](examples/images/stewart_motion.png)
![Stewart platform actuator lengths](examples/images/stewart_actuators.png)

### One pendulum, two integrators: BDF and variational

The [solver comparison](examples/solver_comparison.f90) builds **one planar
model** and releases it twice from the same initial state. A uniform 1 m,
2 kg rod swings about a fixed pin under gravity (9.81 m/s²). It starts at
rest 60° from the downward vertical. There is no motor or damping, so each
solver predicts the swing and the force needed to keep the pivot fixed.

![Pendulum at release, showing the angle from vertical, mass center, gravity and vertical pivot reaction](examples/images/solver_pendulum.svg)

Both solvers report 301 samples over six seconds. DIFFEQ's BDF solver
chooses its internal steps using absolute and relative tolerances of
`1e-9`. The variational solver takes one fixed 0.02 s step per output
interval. The key is to keep the initial coordinates `q` and velocities
`v` separate from BDF's working state:

```fortran
! Build the planar equations once. Both solves below use this same model.
call model%initialize(assembly)

! BDF also needs the algebraic multipliers in its initial state.
call configure_planar_dae(model, dae)
allocate(state(dae%get_state_count()))
state = 0.0d0
state(1:6) = [q,v]
call dae%initialize_multipliers(time(1), state, args=model, err=err)
if (err%error_flag /= 0) error stop "Multiplier initialization failed"
call adaptive%set_absolute_tolerance(1.0d-9)
call adaptive%set_relative_tolerance(1.0d-9)
call adaptive%solve(dae, time, state, args=model, err=err)
if (err%error_flag /= 0) error stop "BDF solve failed"
call bdf_history%initialize(model, adaptive%get_ode_results())

! The variational solver starts directly from the original physical state.
fixed%substeps = 1
call fixed%solve(model, time, [q,v], status)
if (status /= VI_SUCCESS) error stop "Variational solve failed"
call vi_history%initialize(model, fixed%get_ode_results())
```

#### Motion and pivot reaction

![BDF and variational histories of angle, angular velocity and upward pivot force on the rod](examples/images/solver_comparison.png)

The dashed orange curves nearly cover the solid blue curves. Both solvers
show the rod moving fastest at the bottom of the swing. The upward pivot
force peaks there at about 34 N, well above the rod's 19.62 N weight,
because the pivot must also accelerate the mass center upward. The rod
passes through the bottom twice per cycle, so the force peaks twice.

#### Where the solutions differ

Both histories expose the same queries. For example, the signed angle
difference in degrees is $(\theta_{\mathrm{VI}}-\theta_{\mathrm{BDF}})180/\pi$,
using `joint_angle(1)` from each history. The example checks that the stored
times match before subtracting.

![Variational minus BDF at matching times for angle, angular velocity and vertical pivot force](examples/images/solver_differences.png)

#### Constraint drift and phase drift

**Keeping the pivot fixed does not guarantee the correct swing period.**
The pin constrains the position and velocity of the top of the rod, but
leaves the rod free to rotate. Two solutions can satisfy the pin constraints
and still reach the bottom at slightly different times.

The BDF run uses DIFFEQ's stabilized index-1 formulation inspired by
Gear–Gupta–Leimkuhler (GGL). For this fixed pivot, let $g(q)$ be the
two-component pin separation, $G$ its coordinate Jacobian, and $v$ the
physical velocity vector. Rather than projecting each output sample onto
$g = 0$ and $Gv = 0$, this formulation imposes evolution equations for
the residuals:

$$
\frac{d g}{dt} = -\alpha g, \qquad
\frac{d(Gv)}{dt} = -\beta Gv.
$$

With positive gains, these equations damp **constraint violations**, not
the pendulum's physical swing. Consistent initial data stay consistent in
the exact equations, but numerical stepping and interpolation can leave
small residuals. The variational method instead solves for a closed position
and a compatible velocity at each step, to its Newton tolerance.

The example reports both diagnostics. In the plotted run, the largest
absolute pin residuals across the x and y components at stored times were:

| Solver | Position (m) | Velocity (m/s) |
| --- | ---: | ---: |
| BDF with stabilized GGL | 2.33 × 10⁻⁹ | 1.84 × 10⁻⁸ |
| Variational, 0.020 s step | 3.15 × 10⁻¹² | 1.90 × 10⁻¹⁶ |

Despite its smaller pin residuals, the variational solution crossed vertical
about **0.21 ms earlier** than BDF on the first right-to-left swing and
**2.73 ms earlier** on the fourth. These estimates use linear interpolation
between samples. At the bottom, the rod turns at about 3.84 rad/s, so a
2.73 ms lead corresponds to roughly **0.60°** of angular separation.
That accounts for the growing peaks in the angle difference plot without
requiring a growing gap at the pin. Near a turning point the same timing
offset produces much less angular separation.

The plotted values are **differences between numerical solutions**, not
errors against an exact solution. The program also reports each solver's
change in mechanical energy, which should be zero for the continuous,
undamped pendulum.

To check the effect of step size, change `fixed%substeps` from `1` to `2`.
The BDF run and output times stay the same. In this example, halving the
variational step reduced each peak absolute difference by about four:

| Variational step | Angle | Angular velocity | Vertical pivot force |
| --- | ---: | ---: | ---: |
| 0.020 s (plotted) | 0.602° | 0.0346 rad/s | 0.3025 N |
| 0.010 s | 0.150° | 0.00863 rad/s | 0.0756 N |

### Fixed steps with a coarser output grid

For an initialized planar or spatial `model`, supply consistent coordinates
`q` and rates `v`. Here each 0.05 s output interval contains ten 0.005 s
steps. Increasing `substeps` refines the integration without adding rows
to the result.

```fortran
type(variational_integrator) :: solver
type(linkage_results) :: history
integer :: status

solver%substeps = 10
call solver%solve(model, [0.0d0,0.05d0,0.1d0], [q,v], status)
if (status /= VI_SUCCESS) error stop "Variational solve failed"
call history%initialize(model, solver%get_ode_results())
print *, maxval(history%constraint_error(), dim=1)
```

The [solver guide](src/kernel/solvers/README.md#fixed-step-variational-integration)
includes a complete torsional oscillator and explains step-size selection.

### Two-link arm with a driven shoulder and a spring-damped elbow

The [compliant arm example](examples/compliant_arm.f90) shows why stopping
a motor does not necessarily stop the end effector. The arm moves in a
horizontal plane, so gravity has no in-plane component. It starts at rest,
fully extended along +x. The shoulder turns 60° in one second and then
holds that angle for three seconds. The elbow has no motor.

![Top view of the arm showing the fixed shoulder, relative elbow angle, spring and damper, tool point, and dashed starting position](examples/images/arm_layout.svg)

The shoulder angle $\theta_1$ is measured from +x. The elbow angle $\theta_2$ is measured
from the extension of the first link, so the second link points along
$\theta_1 + \theta_2$. Counterclockwise rotation is positive. The spring is relaxed when
the links are straight, and the damper resists their relative rotation.

The `sweep` callback supplies the shoulder angle, speed and acceleration.
It uses a quintic polynomial so speed and acceleration are zero at both
ends of the move. Defining the spring and damper separately lets us inspect
each torque after integration:

```fortran
drive_motion(1)%hinge = 1
drive_motion(1)%profile => sweep
elements(1) = force_element(hinge=2, law=linear_spring(stiffness=10.0d0))
elements(2) = force_element(hinge=2, law=viscous_damper(damping=0.9d0))
call assembly%initialize(bodies, pins, [rigid_pose()], 0.0d0*x, &
    elements, drive_motion)
call model%initialize(assembly)

! After solving the DAE and initializing the results container:
drive = history%element_effort(3)
spring = history%element_effort(1)
damper = history%element_effort(2)
base = history%joint_force_history(1)
pin = history%joint_force_history(2)
```

#### Joint and end-effector motion

![Shoulder and relative elbow angles above the tool's x and y positions over four seconds](examples/images/arm_motion.png)

The elbow initially lags by 22.1°, then swings ahead by 30.3° as the
shoulder slows. At the one-second mark the tool is at (0.508, 1.666) m.
It continues to oscillate after the shoulder stops. By four seconds the
tool is at (0.899, 1.559) m, close to the straight arm's equilibrium
position of (0.900, 1.559) m.

#### Drive, spring and damper torques

![Required shoulder torque and separate elbow spring and damper torques versus time](examples/images/arm_torques.png)

The largest drive torque is **−22.7 N·m** during braking. The drive still
has to supply torque while holding the shoulder fixed because the outer
link is moving. The spring torque opposes elbow displacement (10 N·m/rad),
while the damper torque opposes relative speed (0.9 N·m·s/rad). At each
elbow reversal the damper torque passes through zero while the spring
torque reaches a local maximum or minimum.

#### Joint reaction forces

![World x and y bearing forces at the shoulder and elbow versus time](examples/images/arm_reactions.png)

The top row shows the force of the shoulder on link 1; the bottom row
shows the force of the elbow on link 2. Peak resultant loads are **19.1 N**
and **13.1 N**, respectively. Both decay toward zero as the arm settles.
The ideal pins transmit no couple at their centers. The torques above
come from the drive, spring and damper, not from the pin bearings.

### Applied torque or prescribed rotation

To let the solver determine how fast a hinge turns, apply a motor torque.
For example, this motor supplies 2 N·m against a torsional spring and damper
at revolute joint 1. The spring is relaxed at zero relative angle.

```fortran
type(force_element) :: loads(3)

loads(1) = force_element(hinge=1, law=effort_motor(motor=2.0d0))
loads(2) = force_element(hinge=1, law=linear_spring(stiffness=3.0d0))
loads(3) = force_element(hinge=1, law=viscous_damper(damping=0.2d0))
call assembly%initialize(bodies, joints, ground, gravity, elements=loads)
call model%initialize(assembly)
```

If the rotation is known instead, prescribe its time history and solve for
the required torque. The [driven rotor example](src/kernel/solvers/README.md#prescribed-motion)
demonstrates how to recover that torque separately from the bearing loads.

### Spatial conical pendulum

The [conical pendulum example](examples/conical_pendulum.f90) suspends a
1 kg rigid body from a spherical joint at the origin. Its mass center starts
at (0.6, 0, -0.8) m, one meter from the pivot. The body has a central moment
of inertia of 1 kg·m² about each principal axis. With gravity set to 9.81 m/s²
along −z, an initial velocity of 1.2 m/s along +y and no spin about the
pivot-to-center line, the body precesses while its inclination oscillates.
No motor drives the motion.

![Initial spatial pendulum geometry, world axes, gravity and initial velocity](examples/images/conical_pendulum_layout.svg)

The inclination is measured from the downward vertical; azimuth is measured
in the horizontal plane from +x toward +y. Initially they are approximately
36.9° and 0°, respectively. The line in the diagram indicates the
pivot-to-center direction, not a modeled rod.

After [initializing the spatial DAE](src/kernel/solvers/README.md#spatial-dynamics),
the example integrates for $2\pi$ seconds with DIFFEQ's BDF solver. Ground is
side A of the joint, so `on_a=.true.` selects the force **on the support**
in world axes:

```fortran
call solver%solve(dae, time, state, args=model, err=err)
if (err%error_flag /= 0) error stop "Pendulum integration failed"
call history%initialize(model, solver%get_ode_results())
force = history%joint_force_history(1, on_a=.true.)
```

![Inclination and unwrapped azimuth of the pendulum](examples/images/pendulum_angles.png)
![World x, y and z components of the force on the pendulum support](examples/images/pendulum_reactions.png)

The inclination varies between approximately 29.6° and 36.9°, while the
azimuth advances by more than two revolutions. The horizontal support loads
rotate with the motion, and the vertical load varies from about −10.4 N to
−9.2 N as the mass center accelerates vertically. The ideal spherical joint
transmits no moment at the pivot.

### Planar four-bar linkage

The [four-bar example](examples/planar_four_bar.f90) models a crank-rocker
with fixed pivots at (0, 0) and (4, 0) meters. A 1 m crank turns
counterclockwise at 30 rpm, driving a 3 m coupler and a 3 m rocker. This is
a kinematic analysis: the crank speed is prescribed, not computed from loads.
The example defines two frames per link and two ground pivots, connects
them with four revolute joints, then calls `model%initialize(assembly)` to
obtain the planar equations.

![Four-bar linkage at zero crank angle, with the fixed pivots, link lengths, crank direction and dashed path of the coupler midpoint P](examples/images/four_bar_layout.svg)

The fixed span between the pivots is the fourth bar. Point **P** is the
coupler midpoint, not a joint. Its coordinates `q(4:5)` trace the dashed
curve over one crank revolution.

Starting with the crank pointing right and the coupler above the ground
line, the example solves for the other eight coordinates at each degree of
crank rotation. Each solution becomes the starting estimate for the next:

```fortran
do i = 1, n
    time(i) = period * (i - 1) / (n - 1)
    q(3) = 2.0d0 * pi * time(i) / period
    call solver%solve(model, q, free, status)
    if (status /= SOLVE_SUCCESS) error stop "Four-bar closure failed"
    point(i,:) = q(4:5)
end do
```

![Coupler midpoint tracing a tilted closed loop in the xy plane](examples/images/coupler_curve.png)

The coupler midpoint starts near (1.75, 1.30) m. After one second the crank
points left and the midpoint is near (0.25, 0.83) m. It returns along a
different path, closing the loop after two seconds.

![Four signed relative joint angles over the two-second cycle](examples/images/joint_angles.png)

The four panels share the same time interval but use independent vertical
scales. Each angle is the second named body's orientation minus the first's.
The ground-to-crank angle rises uniformly from 0 to 360 degrees. The
crank-to-coupler angle falls from 60 to -300 degrees, the same physical
orientation one turn later. Leaving the angles unwrapped shows that motion
without a discontinuity. The other two joints reverse direction and return
to their initial angles.

### Planar slider-crank

The [slider-crank example](examples/planar_slider_crank.f90) connects a
1 m crank and a 2 m connecting rod to a slider on a horizontal guide. Three
revolute joints and one prismatic joint form the closed loop. The diagram
shows the configuration at a crank angle of 45 degrees.

![Slider-crank with a one-meter crank, two-meter connecting rod, and horizontal slider guide](examples/images/slider_crank_layout.svg)

The example specifies the crank angle and solves for the remaining body
coordinates at 5-degree intervals, reusing each solution as the next guess.
This is a kinematic sweep, not a dynamic simulation. For this assembly
branch, the slider's position is

$$
x(\theta) = \cos\theta + \sqrt{4-\sin^2\theta}\quad\mathrm{m}.
$$

![Slider position falls from three meters to one meter and returns over a full revolution](examples/images/slider_crank.png)

The slider moves from 3 m to 1 m and back as the crank makes one revolution.
The example checks every computed position against the equation above.

### Reproducing the plots

Install [Gnuplot](https://gnuplot.info/) with PNG support and put `gnuplot`
on your `PATH`. Only the examples build needs
[FPLOT](https://github.com/jchristopherson/fplot); CMake looks for an
installed package and otherwise fetches it. From the repository root,
using a single-configuration generator such as Ninja:

```sh
cmake -S . -B build -G Ninja -DBUILD_LINKAGE_EXAMPLES=ON
cmake --build build --target solver_comparison compliant_arm conical_pendulum planar_four_bar planar_slider_crank watt_linkage stewart_platform
cd examples/images
../../build/examples/solver_comparison
../../build/examples/compliant_arm
../../build/examples/conical_pendulum
../../build/examples/planar_four_bar
../../build/examples/planar_slider_crank
../../build/examples/watt_linkage
../../build/examples/stewart_platform
```

Each program writes PNGs in its working directory. The solver comparison
produces `solver_comparison.png` and `solver_differences.png`. The arm produces
`arm_motion.png`, `arm_torques.png` and `arm_reactions.png`. On Windows,
the executables have the `.exe` extension. The Watt example produces
`watt_angles.png` and `watt_path.png`.
The Stewart example produces `stewart_motion.png` and `stewart_actuators.png`.
The slider-crank example produces `slider_crank.png`.
