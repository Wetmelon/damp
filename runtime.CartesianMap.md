# CartesianMap

Maps a gantry's actuators to its axes, each by a gain and an offset of its own.

Header <damp/kinematics/machine_maps.hpp>, Category Robot kinematics

## Description

```cpp
constexpr kinematics::CartesianMap<2> gantry{{{{.gain = 0.01, .offset = 5.0}, {.gain = -2.0}}}};
```

## Construction

- `CartesianMap();`: Constructs a map with no axes, which is not `valid()`.

```cpp
constexpr CartesianMap();
```

- `CartesianMap(axes);`: Constructs the map from each axis's gain (task units per actuator unit) and offset (the task value at actuator 0).

```cpp
constexpr CartesianMap(const damp::array<AffineCal<T>, N>& axes);
```

## Object functions

- `valid();`: Returns true when every gain and offset is finite and every gain can be inverted. Checked once, at construction.

```cpp
constexpr bool valid() const;
```

- `axes();`: Returns each axis's gain and offset.

```cpp
constexpr const damp::array<AffineCal<T>, N>& axes() const;
```

- `forward(actuators);`: Returns the task coordinates at the given actuator positions.

```cpp
constexpr damp::array<T, N> forward(const damp::array<T, N>& actuators) const;
```

- `inverse(task);`: Returns the actuator positions of a task point. `invalid`: not `valid()`, or `task` is not finite.

```cpp
constexpr JointSolution<N, T> inverse(const damp::array<T, N>& task) const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr CartesianMap<N, U> as() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Number of axes. |
| `T` | Scalar type. |
