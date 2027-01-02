# FiveBar

Maps a five-bar linkage's two motor angles to its end-effector, and back.

Header <damp/kinematics/five_bar.hpp>, Category Robot kinematics

## Description

`FiveBarElbows` picks each elbow's side in `inverse`, and Assembly the end-effector's side in `forward`: by default the elbows are outward and the end-effector is above them. `near_singular` says when the last two links line up, where the motors no longer hold the end-effector.

```cpp
constexpr kinematics::FiveBar bar{design::five_bar(
    kinematics::FiveBarGeometry{.base_separation = 0.2, .proximal = 0.15, .distal = 0.2})};
if (const auto motors = bar.inverse({0.02, 0.22})) { drive(motors.values); }
```

## Designs

| Design | What it does |
| --- | --- |
| `five_bar` | Designs a five-bar linkage from its link lengths, checked to have points that both arms reach. |

## Construction

- `FiveBar();`: Constructs a linkage with no geometry, which is not `valid()`.

```cpp
constexpr FiveBar();
```

- `FiveBar(result);`: Constructs it from its design. A failed one does not compile when constant-evaluated, and is not `valid()` at run time.

```cpp
constexpr FiveBar(const design::FiveBarResult<T>& result);
```

## Object functions

- `valid();`: Returns true when the linkage was built from a successful design. Checked once, at construction.

```cpp
constexpr bool valid() const;
```

- `geometry();`: Returns the geometry.

```cpp
constexpr const FiveBarGeometry<T>& geometry() const;
```

- `limits();`: Returns the motors' limits {left, right} [rad].

```cpp
constexpr const Bounds<2, T>& limits() const;
```

- `base_left();`: Returns the left motor's pivot.

```cpp
constexpr Vec2<T> base_left() const;
```

- `base_right();`: Returns the right motor's pivot.

```cpp
constexpr Vec2<T> base_right() const;
```

- `inverse(p, elbows);`: Returns the two motor angles {left, right} [rad] that put the end-effector at a point.

```cpp
constexpr JointSolution<2, T> inverse(const Vec2<T>& p, const FiveBarElbows& elbows = {}) const;
```

Each arm independently intersects its proximal circle (radius `proximal`, centered at the motor) with the distal circle (radius `distal`, centered at the target). An angle is in [−π, π], or, for a motor with both limits, the one within half a turn of their middle.

| Argument | Meaning |
| --- | --- |
| `p` | End-effector position. |
| `elbows` | Each arm's elbow side. |

Returns: The angles. `out_of_reach`: an arm does not reach `p`. `outside_limits`: an angle is outside its motor's limits. `invalid`: not `valid()`, or `p` is not finite.

- `forward(angles, assembly);`: Returns the end-effector's position at the two motor angles {left, right} [rad].

```cpp
constexpr Solution<Vec2<T>, T> forward(const damp::array<T, 2>& angles,
                                       Assembly assembly = Assembly::up) const;
```

Places the elbows from the proximal links, then intersects the two distal circles (both radius `distal`).

| Argument | Meaning |
| --- | --- |
| `angles` | Motor angles, limits not read. |
| `assembly` | Which of the two intersections. |

Returns: The end-effector. `out_of_reach`: the linkage does not close. `invalid`: not `valid()`, or an angle is not finite.

- `jacobian(angles, assembly);`: Returns the Jacobian J at two motor angles: the end-effector's velocity is J·θ̇.

```cpp
constexpr Matrix<2, 2, T> jacobian(const damp::array<T, 2>& angles,
                                   Assembly assembly = Assembly::up) const;
```

From the loop constraints `‖P − Eᵢ‖ = distal`: `A·Ṗ = B·θ̇` with rows of `A` the distal-link directions `(P − Eᵢ)ᵀ` and `B` diagonal, so `J = A⁻¹B`. A near-singular `A` (aligned distal links) is the parallel singularity: the result is then ill-conditioned, or zero where |det A| is rounding, and `near_singular` reports it. Zero where the linkage does not close, too.

- `near_singular(angles, assembly, threshold);`: Returns true near a parallel singularity, where the distal links align, or where the linkage does not close.

```cpp
constexpr bool near_singular(const damp::array<T, 2>& angles,
                             Assembly assembly = Assembly::up,
                             T threshold = damp::sqrt(damp::eps<T>())) const;
```

Tests the sine of the angle between the two distal links, |det A| / distal², against `threshold`, so it does not depend on the length unit.

| Argument | Meaning |
| --- | --- |
| `angles` | Motor angles {left, right} [rad]. |
| `assembly` | Which of the two intersections, as in forward and jacobian. |
| `threshold` | On the sine (default √ε). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |

## References

- "Parallel Robots" (Merlet, 2006), 2nd ed., on five-bar mechanisms and their singularities
