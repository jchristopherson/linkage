# linkage
A modern Fortran linkage modeling library for the analysis and study of the kinematics and dynamics of serial and parallel mechanisms.

The [mechanism model](src/kernel/README.md) connects rigid bodies through
reusable attachment frames. It supports seven spatial joint definitions and
identifies closed loops. Planar revolute mechanisms can be reduced to an
xy model for configuration solves and diffeq-based dynamics. The
[results container](src/solvers/README.md#mechanical-results) provides
motion histories, energy, constraint drift and [joint loads](src/dynamics/README.md).
The [spatial DAE adapter](src/solvers/README.md#spatial-dynamics) uses
quaternions and all seven joint types for open or closed mechanisms with
independent constraints. Both adapters support gravity, ideal joint reactions,
[linear and torsional springs, dampers and motors](src/dynamics/README.md#force-elements),
and [prescribed lengths and angles](src/solvers/README.md#prescribed-motion).

For either model, choose a DIFFEQ integrator or the
[fixed-step variational integrator](src/solvers/README.md#fixed-step-variational-integration).
The latter advances constrained positions and momenta directly. It returns
the same `ode_results` layout, including solver statistics and instantaneous
reaction loads at the requested output times.

The Fortran GGL adapter requires DIFFEQ 3.7.0 or later. If CMake cannot
find a compatible installation, it fetches [DIFFEQ v3.7.0](https://github.com/jchristopherson/diffeq/releases/tag/v3.7.0).
Rebuild dependent binaries when upgrading from 3.6.x.

## Choosing a solver

**If you know the input motion and only need planar positions**, use
`planar_mechanism%solve_configuration`. This damped Newton solver holds
the specified coordinates fixed and solves for the remaining coordinates
that close the linkage. Use the previous solution as the next starting
guess to follow the same assembly branch, as in the
[four-bar sweep](#planar-four-bar-linkage). It does not compute forces.
If you need the torque required to produce a known motion, use
[prescribed motion](src/solvers/README.md#prescribed-motion) with a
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
  mechanism. See the [planar](src/solvers/README.md#planar-dynamics) and
  [spatial](src/solvers/README.md#spatial-dynamics) examples.
- **Variational:** Pass the model and consistent `[q,v]` directly to
  `solve`. Use [uniform output times](#fixed-steps-with-a-coarser-output-grid)
  and increase `substeps` to refine the solution. The Newton tolerance
  controls how closely each step satisfies its equations, not the accuracy
  of the trajectory.
- **Either approach:** Repeat the solve with tighter adaptive tolerances
  or twice as many fixed substeps. Compare the quantities that matter at
  matching times, such as peak joint loads or the timing of a swing.
  [Small constraint residuals do not guarantee accurate timing](#constraint-drift-and-phase-drift).

### Solver performance

See the [five-integrator timing comparison](benchmarks/baseline.md#five-integrators-at-the-same-accuracy-target)
for a wide hub and a narrow chain at the same sampled accuracy target.

**BDF:** For long planar or spatial chains, try the opt-in
[sparse BDF adapter](src/solvers/README.md#sparse-bdf). It groups Jacobian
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
trajectory. See [profiling a solve](src/solvers/README.md#linear-solvers-and-profiling)
and [running the benchmarks](benchmarks/README.md) to check your model.

## Examples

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
difference in degrees is
`(vi_history%joint_angle(1) - bdf_history%joint_angle(1))*180/pi`.
The example checks that the stored times match before subtracting.

![Variational minus BDF at matching times for angle, angular velocity and vertical pivot force](examples/images/solver_differences.png)

#### Constraint drift and phase drift

**Keeping the pivot fixed does not guarantee the correct swing period.**
The pin constrains the position and velocity of the top of the rod, but
leaves the rod free to rotate. Two solutions can satisfy the pin constraints
and still reach the bottom at slightly different times.

The BDF run uses DIFFEQ's stabilized index-1 formulation inspired by
Gear–Gupta–Leimkuhler (GGL). For this fixed pivot, let `g(q)` be the
two-component pin separation, `G` its coordinate Jacobian, and `v` the
physical velocity vector. Rather than projecting each output sample onto
`g = 0` and `Gv = 0`, this formulation imposes evolution equations for
the residuals:

```text
d(g)/dt  = -alpha * g
d(Gv)/dt = -beta  * Gv
```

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

The [solver guide](src/solvers/README.md#fixed-step-variational-integration)
includes a complete torsional oscillator and explains step-size selection.

### Two-link arm with a driven shoulder and a spring-damped elbow

The [compliant arm example](examples/compliant_arm.f90) shows why stopping
a motor does not necessarily stop the end effector. The arm moves in a
horizontal plane, so gravity has no in-plane component. It starts at rest,
fully extended along +x. The shoulder turns 60° in one second and then
holds that angle for three seconds. The elbow has no motor.

![Top view of the arm showing the fixed shoulder, relative elbow angle, spring and damper, tool point, and dashed starting position](examples/images/arm_layout.svg)

The shoulder angle θ₁ is measured from +x. The elbow angle θ₂ is measured
from the extension of the first link, so the second link points along
θ₁ + θ₂. Counterclockwise rotation is positive. The spring is relaxed when
the links are straight, and the damper resists their relative rotation.

The `sweep` callback supplies the shoulder angle, speed and acceleration.
It uses a quintic polynomial so speed and acceleration are zero at both
ends of the move. Defining the spring and damper separately lets us inspect
each torque after integration:

```fortran
elements(1)%hinge = 1
elements(1)%motion => sweep
elements(2) = force_element(hinge=2, stiffness=10.0d0)
elements(3) = force_element(hinge=2, damping=0.9d0)
call assembly%initialize(bodies, pins, [rigid_pose()], 0.0d0*x, elements)
call model%initialize(assembly)

! After solving the DAE and initializing the results container:
drive = history%element_effort(1)
spring = history%element_effort(2)
damper = history%element_effort(3)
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
type(force_element) :: drive

drive = force_element(hinge=1, motor=2.0d0, stiffness=3.0d0, damping=0.2d0)
call assembly%initialize(bodies, joints, ground, gravity, elements=[drive])
call model%initialize(assembly)
```

If the rotation is known instead, prescribe its time history and solve for
the required torque. The [driven rotor example](src/solvers/README.md#prescribed-motion)
demonstrates how to recover that torque separately from the bearing loads.

### Spatial conical pendulum

The [conical pendulum example](examples/conical_pendulum.f90) suspends a
1 kg rigid body from a spherical joint at the origin. Its mass center starts
at (0.6, 0, -0.8) m, one meter from the pivot. The body has a central moment
of inertia of 1 kg·m² about each principal axis. With gravity set to 6.4 m/s²
along −z, an initial velocity of 1.2 m/s along +y and no spin about the
pivot-to-center line produce steady precession. No motor drives the motion.

After [initializing the spatial DAE](src/solvers/README.md#spatial-dynamics),
the example integrates two revolutions with DIFFEQ's BDF solver. Ground is
side A of the joint, so `on_a=.true.` selects the force **on the support**
in world axes:

```fortran
call solver%solve(dae, time, state, args=model, err=err)
if (err%error_flag /= 0) error stop "Pendulum integration failed"
call history%initialize(model, solver%get_ode_results())
force = history%joint_force_history(1, on_a=.true.)
```

![World x, y and z components of the force on the pendulum support](examples/images/pendulum_reactions.png)

The mass center traces a horizontal circle of radius 0.6 m at 2 rad/s.
The horizontal components peak at 2.4 N a quarter turn apart. Together they
form a rotating outward load equal and opposite to the centripetal force on
the body. The vertical load stays at −6.4 N because the mass center does not
accelerate vertically. The ideal spherical joint transmits no moment at the
pivot.

### Planar four-bar linkage

The [four-bar example](examples/planar_four_bar.f90) models a crank-rocker
with fixed pivots at (0, 0) and (4, 0) meters. A 1 m crank turns
counterclockwise at 30 rpm, driving a 3 m coupler and a 3 m rocker. This is
a kinematic analysis: the crank speed is prescribed, not computed from loads.
The example defines two frames per link and two ground pivots, connects
them with four revolute joints, then calls `model%initialize(assembly)` to
obtain the planar equations.

Starting with the crank pointing right and the coupler above the ground
line, the example solves for the other eight coordinates at each degree of
crank rotation. Each solution becomes the starting estimate for the next:

```fortran
do i = 1, n
    time(i) = period * (i - 1) / (n - 1)
    q(3) = 2.0d0 * pi * time(i) / period
    call model%solve_configuration(q, free, 1.0d-12, 30, status)
    if (status /= PLANAR_SOLVE_SUCCESS) error stop "Four-bar closure failed"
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

### Reproducing the plots

Install [Gnuplot](https://gnuplot.info/) with PNG support and put `gnuplot`
on your `PATH`. Only the examples build needs
[FPLOT](https://github.com/jchristopherson/fplot); CMake looks for an
installed package and otherwise fetches it. From the repository root,
using a single-configuration generator such as Ninja:

```sh
cmake -S . -B build -G Ninja -DBUILD_LINKAGE_EXAMPLES=ON
cmake --build build --target solver_comparison compliant_arm conical_pendulum planar_four_bar
cd examples/images
../../build/examples/solver_comparison
../../build/examples/compliant_arm
../../build/examples/conical_pendulum
../../build/examples/planar_four_bar
```

Each program writes PNGs in its working directory. The solver comparison
produces `solver_comparison.png` and `solver_differences.png`. The arm produces
`arm_motion.png`, `arm_torques.png` and `arm_reactions.png`. On Windows,
the executables have the `.exe` extension.

## Testing

Configure and build with CMake, a Fortran compiler, and the project's
dependencies, then run the linkage tests with CTest:

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build -R ^linkage[.] --output-on-failure
```

The `gfortran-debug-static`, `gfortran-debug-shared`, `ifx-debug-static`, and
`ifx-debug-shared` configure presets also enable testing. CTest may additionally
discover tests from dependencies; omit `-R` to run all discovered tests.
Add new test programs to `test/CMakeLists.txt` and use `test_support` for
finite-aware numerical comparisons.
