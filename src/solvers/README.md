# Planar DAE adapter

`configure_planar_dae` connects a `planar_mechanism` to diffeq's
`ggl_container`. This is a stabilized index-1 formulation for autonomous
holonomic constraints, with state `[q, v, lambda, mu]`. Each revolute joint
contributes two constraints. Constraints must be independent and the supplied
initial `q` and `v` must satisfy both position and velocity constraints.
Multipliers must be initialized before integration. Stabilization does not
project output onto the constraint manifold.

Continuing the four-bar example in [kernel](../kernel/README.md), add these
declarations alongside the earlier `use` and declaration statements:

```fortran
use diffeq, only : bdf, ggl_container, ode_results, ode_callback_error
type(ggl_container) :: dae
type(bdf) :: integrator
type(ode_results) :: results
type(ode_callback_error) :: err
real(real64) :: state(34)
```

Then use a consistent initial configuration and velocity:

```fortran
q = [0.0d0, 0.5d0, pi/2.0d0, 1.0d0, 1.0d0, 0.0d0, &
    2.0d0, 0.5d0, pi/2.0d0]
state = 0.0d0
state(1:9) = q
state(10:18) = [-0.1d0, 0.0d0, 0.2d0, -0.2d0, 0.0d0, 0.0d0, &
    -0.1d0, 0.0d0, 0.2d0]
call configure_planar_dae(model, dae)
call dae%initialize_multipliers(0.0d0, state, args=model, err=err)
if (err%error_flag /= 0) error stop "multiplier initialization failed"
if (.not.dae%validate_initial_conditions(0.0d0, state, 1.0d-10, &
    args=model)) error stop "inconsistent initial conditions"
call integrator%set_absolute_tolerance(1.0d-9)
call integrator%set_relative_tolerance(1.0d-9)
call integrator%solve(dae, [0.0d0, 0.05d0, 0.1d0], state, &
    args=model, err=err)
if (err%error_flag /= 0) error stop "integration failed"
results = integrator%get_ode_results()
print *, results%count(), results%statistics%successful_steps
```

The model must remain unchanged and be passed as `args` on every call.
`configure_planar_dae` resets prior container settings. Use a diffeq integrator
that supports singular mass matrices, such as BDF. `ode_results` also exposes
solution points and rejected-step, evaluation, and factorization statistics.
Inspect solver status and verify constraint drift for the intended application.
The adapter supplies analytic constraint derivatives; diffeq's GGL container
does not accept its AD force callbacks and uses finite differences for the
augmented Jacobian unless a complete Jacobian is supplied. A variational solver
and adaptive variational stepping remain future work.