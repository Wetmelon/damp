# ElectronicGear

Follows a leader at a fixed ratio and phase, as PLCopen's MC_GearIn does.

Header <damp/trajectory/cam.hpp>, Category Trajectories

## Description

The follower's position is `follower_scale·(ratio·θ + phase) + follower_offset`, with θ the leader's.

```cpp
constexpr trajectory::ElectronicGear kGear{.ratio = 2.5};
const auto ref = kGear.follow(theta, theta_rate); // each tick
```

## Object functions

- `eval(theta);`: Returns the follower position and its derivatives in the leader.

```cpp
constexpr Jet<4, T> eval(T theta) const;
```

- `follow(theta, theta_vel, theta_acc);`: Returns the follower's command from the leader's position, velocity, and acceleration.

```cpp
constexpr TrajectoryState<T> follow(T theta, T theta_vel, T theta_acc = T{0}) const;
```

| Argument | Meaning |
| --- | --- |
| `theta` | Leader position θ. |
| `theta_vel` | Leader velocity θ̇. |
| `theta_acc` | Leader acceleration θ̈ (default 0). |

Returns: The follower's position, velocity, and acceleration, its jerk 0, as it is at a constant leader acceleration.

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr ElectronicGear<damp::remove_const_t<U>> as() const;
```

## Related functions

The functions of its header are on Cams and rise laws.

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `ratio` | `T` | Follower travel per leader travel. |
| `phase` | `T` | Added to ratio·θ. |
| `follower_scale` | `T` | Scales the result. |
| `follower_offset` | `T` | Added to the result. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |
