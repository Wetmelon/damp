# RotaryDelta

Maps a rotary delta's three servo angles to its platform's position, and back.

Header <damp/kinematics/delta.hpp>, Category Robot kinematics

## Description

A servo's angle is from the horizontal, positive down, and the platform is below the base (z < 0). The arms point along −90°, 30°, and 150° in the plane of the base. Of an arm's two solutions the inverse returns the one with the elbow outward, and of the forward map's two points it returns the lower.

## Designs

| Design | What it does |
| --- | --- |
| `rotary_delta` | Designs a rotary delta, three arms driven by servos, checked to have points that all three reach. |

## Construction

- `RotaryDelta();`: Constructs a robot with no geometry, which is not `valid()`.

```cpp
constexpr RotaryDelta();
```

- `RotaryDelta(result);`: Constructs it from its design. A failed one does not compile when constant-evaluated, and is not `valid()` at run time.

```cpp
constexpr RotaryDelta(const design::RotaryDeltaResult<T>& result);
```

## Object functions

- `valid();`: Returns true when the robot was built from a successful design. Checked once, at construction.

```cpp
constexpr bool valid() const;
```

- `geometry();`: Returns the geometry.

```cpp
constexpr const RotaryDeltaGeometry<T>& geometry() const;
```

- `limits();`: Returns every servo's limits [rad].

```cpp
constexpr const Bounds<1, T>& limits() const;
```

- `inverse(p);`: Returns the three servo angles [rad] that put the platform at a point.

```cpp
constexpr JointSolution<3, T> inverse(const Vec3<T>& p) const;
```

Returns: The angles. `out_of_reach`: an arm does not reach `p`. `outside_limits`: an angle is outside its servo's limits. `invalid`: not `valid()`, or `p` is not finite.

- `forward(angles);`: Returns the platform's position at three servo angles [rad].

```cpp
constexpr Solution<Vec3<T>, T> forward(const damp::array<T, 3>& angles) const;
```

Returns: The position. `out_of_reach`: the forearms do not meet, or meet in more than two points. `invalid`: not `valid()`, or an angle is not finite. The limits are not read.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |

## Algorithm

In the inverse, the elbow of arm i is at $(R_b + r_f\cos\theta)\,u_i - r_f\sin\theta\,\hat z$, with $R_b = f/(2\sqrt3)$ the base triangle's inradius and $u_i$ the arm's direction. The length of the forearm to the platform's joint gives one equation $p\cos\theta - h\sin\theta = K$ per arm. In the forward map the platform is on three spheres about the shifted elbows.

## References

- "Conception d'un robot parallèle rapide à 4 degrés de liberté" (Clavel, 1991), EPFL PhD thesis
- "The Delta Parallel Robot: Kinematics Solutions" (Williams, 2016), three-sphere intersection
