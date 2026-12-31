# Linkage construction

Two builders create planar linkages from points, links and joints:

- `planar_drawn_builder` takes the points as the exact assembled pose.
- `planar_dimension_builder` treats the points as a rough sketch and moves them
  to satisfy dimensions.

Body frames, attachment frames, joint axes and the initial coordinates are
derived from the final point positions.

## Slider-crank example

```fortran
use iso_fortran_env, only : real64
use linkage

type(planar_drawn_builder) :: builder
type(mechanism) :: assembly
type(planar_mechanism) :: model
real(real64), allocatable :: q(:), v(:)
integer :: o, a, b, crank, rod, block, drive, pin, slide, status

o = builder%add_point([0.0d0, 0.0d0])
a = builder%add_point([0.0d0, 1.0d0])
b = builder%add_point([sqrt(3.0d0), 0.0d0])

crank = builder%add_link([o, a], mass=1.0d0)
rod = builder%add_link([a, b], mass=1.0d0)
block = builder%add_link([b], mass=1.0d0, inertia=0.1d0)

drive = builder%add_revolute(PLANAR_GROUND, crank, o)
pin = builder%add_revolute(crank, rod, a)
pin = builder%add_revolute(rod, block, b)
slide = builder%add_slider(PLANAR_GROUND, block, b, angle=0.0d0)

! Start with the crank turning at 1 rad/s.
call builder%build(assembly, model, q, v, status, [drive], [1.0d0])
if (status /= SOLVE_SUCCESS) error stop "build failed"
```

The results are ordinary kernel objects, ready for `solve_linkage`, reaction
recovery and `constraint_analysis`.

## Dimensioned four-bar example

```fortran
type(planar_dimension_builder) :: builder
integer :: o, a, b, c, id

! Rough locations.
o = builder%add_point([0.0d0, 0.0d0])
a = builder%add_point([0.5d0, 0.9d0])
b = builder%add_point([2.4d0, 1.1d0])
c = builder%add_point([2.0d0, 0.0d0])

call builder%fix_point(o)
call builder%fix_point(c)
id = builder%add_distance(o, a, 1.0d0)
id = builder%add_distance(a, b, 2.0d0)
id = builder%add_distance(c, b, 1.0d0)
id = builder%add_angle(o, a, acos(0.6d0))   ! crank position
```

Links, joints, loads and `build` are then used exactly as for the as-drawn
builder. `resolve_points` returns the solved positions.

### Dimensions

Angles are in radians, counterclockwise positive.

| Procedure | Meaning |
| --- | --- |
| `fix_point(p, position)` | World location; default is the sketched one |
| `add_distance(a, b, length)` | $\lVert p_b - p_a \rVert = L$ |
| `add_x_distance(a, b, offset)` | $x_b - x_a = d$ |
| `add_y_distance(a, b, offset)` | $y_b - y_a = d$ |
| `add_angle(a, b, angle)` | Direction from $a$ to $b$ from world x |
| `add_included_angle(a, v, b, angle)` | Angle from ray $va$ to ray $vb$ |
| `add_offset(p, a, b, offset)` | Distance of $p$ left of line $ab$ |

`set_dimension` changes a value for the next build.

### Solving

- The sketch selects the assembly branch, so draw each point nearer its wanted
  location than the alternatives. Avoid degenerate sketches, such as a triangle
  drawn as a straight line.
- Dimension the input position (the crank angle above) to choose the initial
  pose. Anything left undetermined stays near the sketch;
  `remaining_freedom` counts those independent motions.
- Redundant dimensions are accepted if they agree. If they do not, the status
  is `SOLVE_INCONSISTENT`.
- Dimensions describe geometry only. They do not add joints or links.

## Builder API

Both builders share the planar topology methods on `planar_builder`:

| Procedure | Purpose |
| --- | --- |
| `add_point(position)` | Add a world xy point and return its one-based ID. |
| `set_point(id,position)` | Replace a point location before the next build. |
| `get_points()` | Copy all specified point positions as a 2-by-N array. |
| `add_link(points,mass,inertia,center_of_mass,local_center)` | Add a moving body and return its body ID. |
| `add_revolute(link_a,link_b,point)` | Add a pin; `PLANAR_GROUND` selects fixed world ground. |
| `add_slider(link_a,link_b,point,angle,from_link)` | Add a prismatic joint along a world or link-relative axis. |
| `set_gravity(gravity)` | Set the world xy acceleration; it defaults to zero. |
| `build(assembly,model,q,v,status,joints,speeds)` | Resolve and compile the mechanism and initial state. |

The link overloads require positive mass and, except for a two-point link,
an inertia about z at the mass center. A two-point link defaults to a uniform
slender bar and uses the midpoint as its default mass center.

### Loads and prescribed motion

| Procedure | Purpose |
| --- | --- |
| `add_spring(link_a,point_a,link_b,point_b,stiffness,rest)` | Linear point-to-point spring; omitted `rest` is the built distance. |
| `add_force(link_a,point_a,link_b,point_b,law)` | Custom or built-in distance force law. |
| `add_joint_force(joint_id,law)` | Spring, damper or motor law mounted on a revolute or slider coordinate. |
| `add_driver(joint_id,profile)` | Prescribe a relative joint angle or slide. |
| `add_actuator(link_a,point_a,link_b,point_b,profile)` | Prescribe a distance between point mounts. |

The `profile` callbacks return position, speed and acceleration as a three-
component array. They must remain allocated and deterministic for the lifetime
of the built mechanism. `driver_element(driver)` converts a driver ID into the
element index used by `linkage_results`; applied forces precede drivers in that
output order.

On a sketched link, prefer `local_center` in `add_link` over `center_of_mass`,
and `from_link=.true.` in `add_slider`. Both are measured in link axes, so they
do not depend on how accurately the link was sketched.

## Conventions

- Link IDs are body indices and joint IDs are joint indices of the mechanism.
  `PLANAR_GROUND` is the fixed frame.
- Joint angles and slides are zero in the built pose. For a pin, the angle is
  $\theta = (\phi_B - \phi_B^0) - (\phi_A - \phi_A^0)$, where $\phi$ is a link
  orientation and the superscript marks the built pose.
- `q` holds $[x, y, \phi]$ of each link's mass center. $\phi$ is the direction
  from the link's first point to its second, or zero for one point.
- A link with two points defaults to a uniform slender bar,
  $I_{zz} = m L^2 / 12$, with its mass center midway. Links with any other
  number of points require `inertia`. The default mass center is the mean of
  the points.
- A slider `angle` is the world direction in the built pose. With
  `from_link=.true.` it is measured from the guide link's x axis instead.
- `add_spring` without `rest` has no preload in the built pose.
- Drivers are listed after all force elements in results; use
  `driver_element` to find one.

## Initial state

Without drivers or joint rates, `q` is the drawn pose and `v` is zero.
Otherwise `build` solves for the state, holding the listed joints at zero.
The listed joints and drivers together must determine the motion. A driver
whose initial value differs from the drawn value moves the linkage.

Rates for a linkage with no connection to ground are not supported by `build`.
Use the built `assembly` with `linkage_newton_solver%assemble` and a floating
base instead.

## Extending

`planar_builder` holds the topology and compiles the mechanism. A derived type
only implements `resolve_points`, which supplies the final point positions.
The as-drawn builder returns them unchanged; the dimension-based builder solves
for them.
