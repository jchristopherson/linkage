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
independent constraints. Both adapters currently model gravity and ideal
joint reactions.

## Examples

### Spatial conical pendulum

The [complete Fortran example](src/solvers/README.md#spatial-dynamics)
uses a spherical joint and a consistent initial angular velocity to produce
a circular mass-center trajectory in 3D. It shows how to initialize
quaternion rates, integrate with DIFFEQ's BDF solver, and recover the
support force. Unlike the prescribed crank motion below, the trajectory
is a result of the equations of motion.

### Planar four-bar linkage

The [four-bar example](examples/planar_four_bar.f90) models a crank-rocker
with fixed pivots at (0, 0) and (4, 0) metres. A 1 m crank turns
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

#### Reproducing the plots

Install [Gnuplot](https://gnuplot.info/) with PNG support and put `gnuplot`
on your `PATH`. Only the examples build needs
[FPLOT](https://github.com/jchristopherson/fplot); CMake looks for an
installed package and otherwise fetches it. From the repository root,
using a single-configuration generator such as Ninja:

```sh
cmake -S . -B build -G Ninja -DBUILD_LINKAGE_EXAMPLES=ON
cmake --build build --target planar_four_bar
cd examples/images
../../build/examples/planar_four_bar
```

The program writes `coupler_curve.png` and `joint_angles.png` in its working
directory. On Windows, the executable is `planar_four_bar.exe`.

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
