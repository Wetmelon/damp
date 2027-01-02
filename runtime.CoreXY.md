# CoreXY

Maps the two motors of a `CoreXY` belt machine to its head's x and y.

Header <damp/kinematics/machine_maps.hpp>, Category Robot kinematics

## Description

Both motors turning alike move the head along x, and turning against each other along y: X = (A + B)/2 and Y = (A − B)/2, with the motors' travel A and B as a length of belt.

## Object functions

- `inverse(p);`: Returns the motor positions {A, B} that put the head at (x, y). `invalid`: `p` is not finite.

```cpp
static constexpr JointSolution<2, T> inverse(const Vec2<T>& p);
```

- `forward(motors);`: Returns the head's (x, y) at the motor positions {A, B}.

```cpp
static constexpr Vec2<T> forward(const damp::array<T, 2>& motors);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |
