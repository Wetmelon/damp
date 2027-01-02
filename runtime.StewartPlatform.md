# StewartPlatform

Maps a Stewart platform's pose to its six leg lengths, and back.

Header <damp/kinematics/stewart.hpp>, Category Robot kinematics

## Description

```cpp
constexpr auto kRig = design::stewart_symmetric(kinematics::SymmetricStewartGeometry{
    .base_radius = 1.0, .platform_radius = 0.5, .base_half_angle = 0.25, .platform_half_angle = 0.55,
    .home_height = 1.2, .limits = {.lower = 0.8, .upper = 1.8}});
constexpr kinematics::StewartPlatform rig{kRig};

if (const auto legs = rig.inverse({.translation = {0.05, 0.0, 1.25}})) { drive(legs.values); } // each tick
```

`forward(lengths, guess)` gives the pose from the legs' encoders, from the pose of the tick before.

## Designs

| Design | What it does |
| --- | --- |
| `stewart` | Designs a Stewart platform (a hexapod) from its twelve anchors, checked to stand at its home pose. |
| `stewart_symmetric` | Designs a Stewart platform of the common symmetric hexagonal kind, its anchors placed from two radii and two half-angles. |

## Construction

- `StewartPlatform();`: Constructs a platform with no geometry, which is not `valid()`.

```cpp
constexpr StewartPlatform();
```

- `StewartPlatform(result);`: Constructs it from its design. A failed one does not compile when constant-evaluated, and is not `valid()` at run time.

```cpp
constexpr StewartPlatform(const design::StewartResult<T>& result);
```

## Object functions

- `valid();`: Returns true when the platform was built from a successful design. Checked once, at construction.

```cpp
constexpr bool valid() const;
```

- `geometry();`: Returns the geometry.

```cpp
constexpr const StewartGeometry<T>& geometry() const;
```

- `limits();`: Returns every leg's shortest and longest installed length.

```cpp
constexpr const Bounds<1, T>& limits() const;
```

- `inverse(pose);`: Returns the six leg lengths at a pose.

```cpp
constexpr JointSolution<kStewartLegs, T> inverse(const Pose<T>& pose) const;
```

Returns: The lengths. `outside_limits`: a leg is shorter or longer than its limits. `invalid`: not `valid()`, or `pose` is not finite.

- `inverse(motion);`: Returns the length, the speed, and the acceleration of each leg while the platform moves.

```cpp
constexpr Solution<damp::array<TrajectoryState<T>, kStewartLegs>, T> inverse(
    const PlatformMotion<T>& motion) const;
```

The lengths go to the legs' position loops, and the speeds and the accelerations to their feedforward. They are in closed form, so no leg's setpoint is differenced.

```cpp
const auto legs = rig.inverse(motion); // each tick, from the motion that the cueing asks for
if (legs) { drive(legs.values[0].position, legs.values[0].velocity, legs.values[0].acceleration); }
```

Returns: A `TrajectoryState` for each leg, its jerk 0, with the statuses of the inverse of a pose. `invalid` also names a motion that is not finite, and a leg of no length.

#### Algorithm

Leg i's upper anchor moves at $\dot r = v + \omega \times R p_i$ and accelerates at $\ddot r = a + \alpha \times R p_i + \omega \times (\omega \times R p_i)$. With u the leg's direction, $\dot L = u \cdot \dot r$ and $\ddot L = u \cdot \ddot r + (\|\dot r\|^2 - \dot L^2)/L$, whose last term is the leg's own turning.

- `jacobian(pose);`: Returns the Jacobian at a pose: the platform's velocity to the legs' rates.

```cpp
constexpr Matrix<kStewartLegs, kStewartLegs, T> jacobian(const Pose<T>& pose) const;
```

Maps a spatial platform twist `[v; ω]` (world frame) to leg-length rates `L̇ = J·[v; ω]`. The first three columns of each row are `ûᵢ`; the last three are `(R·pᵢ) × ûᵢ`. Used by `forward` and for singularity checks. Zero for a platform that is not `valid()`.

Its transpose maps the legs' forces to the force and the moment that they put on the platform at its origin, so the legs that hold `w = [F; M]` push with `mat::solve(rig.jacobian(pose).transpose(), w)`.

- `forward(lengths, guess, iters, tolerance);`: Returns the pose at six measured leg lengths, by Newton's method from a seed.

```cpp
constexpr Solution<Pose<T>, T> forward(const damp::array<T, kStewartLegs>& lengths,
                                       const Pose<T>& guess,
                                       size_t iters = 30,
                                       T tolerance = T{0}) const;
```

Solves `L(pose) = lengths` from a seed pose (the previous solved pose in a real loop), on a fixed iteration budget.

| Argument | Meaning |
| --- | --- |
| `lengths` | Measured leg lengths, limits not read. |
| `guess` | Seed pose (warm start). |
| `iters` | Maximum Newton iterations. |
| `tolerance` | Convergence tolerance on `‖L(pose) − lengths‖`, ≥ 0; 0 (default) takes 64·ε times the longest leg, the precision of T at the rig's scale. With a non-singular Jacobian the residual converges quadratically to machine precision in a handful of iterations. |

Returns: The pose, and in `residual` the length error it leaves. `not_converged`: the iterations ran out or the Jacobian was singular, with the best pose found. `invalid`: not `valid()`, or an input is not finite.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |

## Algorithm

Leg i goes from its base anchor $b_i$ to its platform anchor $p_i$, so its length at the pose (t, R) is $L_i = \|t + R\,p_i - b_i\|$. `forward` runs Newton's method on the 6×6 Jacobian of those lengths.

## References

- "A Platform with Six Degrees of Freedom" (Stewart, 1965), https://doi.org/10.1243/PIME_PROC_1965_180_029_02
- "Parallel Robots" (Merlet, 2006), 2nd ed., on the forward kinematics and singularities
- "The Stewart Platform Manipulator: A Review" (Dasgupta & Mruthyunjaya, 2000), https://doi.org/10.1016/S0094-114X(99)00006-3
