# PolarMap

Maps a polar machine's radius and angle to its tool's x and y, and back.

Header <damp/kinematics/machine_maps.hpp>, Category Robot kinematics

## Object functions

- `inverse(p);`: Returns the radius and the angle of (x, y), θ in [−π, π] rad. `invalid`: `p` is not finite.

```cpp
static constexpr JointSolution<2, T> inverse(const Vec2<T>& p);
```

- `forward(axes);`: Returns (x, y) at the radius and the angle {r, θ [rad]}.

```cpp
static constexpr Vec2<T> forward(const damp::array<T, 2>& axes);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |
