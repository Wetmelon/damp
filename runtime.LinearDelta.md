# LinearDelta

Maps a linear delta's three carriage heights to its platform's position, and back.

Header <damp/kinematics/delta.hpp>, Category Robot kinematics

## Designs

| Design | What it does |
| --- | --- |
| `linear_delta` | Designs a linear delta, three rods on vertical carriages, checked to have points that all three reach. |

## Construction

- `LinearDelta();`: Constructs a robot with no geometry, which is not `valid()`.

```cpp
constexpr LinearDelta();
```

- `LinearDelta(result);`: Constructs it from its design. A failed one does not compile when constant-evaluated, and is not `valid()` at run time.

```cpp
constexpr LinearDelta(const design::LinearDeltaResult<T>& result);
```

## Object functions

- `valid();`: Returns true when the robot was built from a successful design. Checked once, at construction.

```cpp
constexpr bool valid() const;
```

- `geometry();`: Returns the geometry.

```cpp
constexpr const LinearDeltaGeometry<T>& geometry() const;
```

- `limits();`: Returns every carriage's limits.

```cpp
constexpr const Bounds<1, T>& limits() const;
```

- `inverse(p);`: Returns the three carriage heights that put the platform at a point.

```cpp
constexpr JointSolution<3, T> inverse(const Vec3<T>& p) const;
```

Returns: The heights. `out_of_reach`: a rod does not reach `p`. `outside_limits`: a height is outside its carriage's limits. `invalid`: not `valid()`, or `p` is not finite.

- `forward(heights);`: Returns the platform's position at three carriage heights, below the carriages.

```cpp
constexpr Solution<Vec3<T>, T> forward(const damp::array<T, 3>& heights) const;
```

Returns: The position. `out_of_reach`: the rods do not meet. `invalid`: not `valid()`, or a height is not finite. The limits are not read.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |
