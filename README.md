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

The Fortran GGL adapter requires DIFFEQ 3.7.0 or later. Until a release is
available, CMake falls back to the tested commit from
[DIFFEQ PR 39](https://github.com/jchristopherson/diffeq/pull/39).
Rebuild dependent binaries when upgrading from 3.6.x.

## Examples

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
cmake --build build --target conical_pendulum planar_four_bar
cd examples/images
../../build/examples/conical_pendulum
../../build/examples/planar_four_bar
```

Both programs write PNGs in their working directory. The plots shown above
are `pendulum_reactions.png` for the pendulum and
`coupler_curve.png` and `joint_angles.png` for the four-bar. On Windows, the executables
have the `.exe` extension.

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
