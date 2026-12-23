# linkage
A modern Fortran linkage modeling library for the analysis and study of the kinematics and dynamics of serial and parallel mechanisms.

The current implementation provides spatial rotation and body-property
utilities, planar revolute-mechanism closure, and a diffeq-based planar DAE
adapter. See [source documentation](src/README.md) for examples and current
limitations.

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
