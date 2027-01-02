# JerkLimitedAxis

Follows a moving velocity target on one axis, under velocity, acceleration, and jerk limits.

Header <damp/trajectory/jerk_limited_axis.hpp>, Category Trajectories

## Description

```cpp
static constinit trajectory::JerkLimitedAxis axis{
    1e-3f, {.bandwidth = 5.0f}, design::VelocityLimit{1.0f}, design::AccelerationLimit{2.0f}, design::DecelerationLimit{4.0f}, design::JerkLimit{20.0f}
};
const float v = axis.step(stick); // every 1 ms: the velocity to command
```

There are three ticks, and one per period moves the axis:

| Tick | What it follows |
| --- | --- |
| `step(target)` | a target velocity, in proportion to the distance to it |
| `step_acceleration(a, target)` | the acceleration of a generator of your own, and still lands on the target |
| `step_jerk(j)` | a jerk, as it is |

The first two also take override jerks, from a virtual wall, a tip-over guard, or a fault ramp: the one that leaves the axis slowest wins over the target. All of them share the axis's one state, so none winds up.

Its limits are the options that `design::trajectory` takes, each a number. The axis stops on its target, and on ± the velocity limit, without passing it wherever the limits leave the room. The `AccelerationLimit` holds where it speeds up, and the `DecelerationLimit` where it slows down, in either direction. An axis outside a limit, which was lowered or which `reset()` put it past, comes back under it at the jerk limit.

It is kinematics alone, with no mass and no force: a friction or a dead-zone inverse (toolbox/conditioning.hpp) goes after it.

## Construction

- `JerkLimitedAxis(Ts, gains, opts...);`: Constructs an axis at rest, stepped every Ts.

```cpp
template<typename... Opts>
constexpr JerkLimitedAxis(T Ts, const AxisGains<T>& gains, const Opts&... opts);
```

What is out of range does not compile under constant evaluation; at run time it leaves the axis not `valid()`, and every step holds its state.

| Argument | Meaning |
| --- | --- |
| `Ts` | Sample period [s]. |
| `gains` | How it goes to its target. |
| `opts` | Its limits, in any order: a `design::VelocityLimit`, a `design::AccelerationLimit`, and a `design::JerkLimit`, and a `design::DecelerationLimit` where it brakes harder or softer than it speeds up. |

## Object functions

- `step(target);`: Runs one tick toward a target velocity.

```cpp
constexpr T step(T target);
```

A target beyond ± the velocity limit is taken as the limit, and one that is not finite holds the axis.

| Argument | Meaning |
| --- | --- |
| `target` | Target velocity [LU/s]. |

Returns: The velocity after the tick.

- `step(target, overrides, n);`: Runs one tick toward a target velocity, or under the override that leaves the axis slower.

```cpp
template<size_t N>
constexpr T step(T target, const damp::array<T, N>& overrides, size_t n = N);
```

An override is a jerk: a wall, a tip-over guard or a fault ramp asks for one only while it has something to say. Each is tried for this tick, and where one leaves a smaller |velocity| than the target's and the others', it moves the axis, past the target if it must. One that is not finite is passed over.

| Argument | Meaning |
| --- | --- |
| `target` | Target velocity [LU/s]. |
| `overrides` | Override jerks [LU/s³]. |
| `n` | How many of them are in use, at most N. |

Returns: The velocity after the tick.

- `valid();`: Returns true when the axis has limits, a period, and gains it can move with.

```cpp
constexpr bool valid() const;
```

- `state();`: Returns the velocity and acceleration after the last step.

```cpp
constexpr const AxisState<T>& state() const;
```

- `last_jerk();`: Returns the jerk that the last step applied [LU/s³].

```cpp
constexpr T last_jerk() const;
```

- `override_active();`: Returns true when an override won the last step.

```cpp
constexpr bool override_active() const;
```

- `sample_time();`: Returns the sample period [s].

```cpp
constexpr T sample_time() const;
```

- `velocity_limit();`: Returns the velocity limit in use.

```cpp
constexpr design::VelocityLimit<T> velocity_limit() const;
```

- `acceleration_limit();`: Returns the acceleration limit in use.

```cpp
constexpr design::AccelerationLimit<T> acceleration_limit() const;
```

- `deceleration_limit();`: Returns the deceleration limit in use, the acceleration limit where none was given.

```cpp
constexpr design::DecelerationLimit<T> deceleration_limit() const;
```

- `jerk_limit();`: Returns the jerk limit in use.

```cpp
constexpr design::JerkLimit<T> jerk_limit() const;
```

- `gains();`: Returns the gains in use.

```cpp
constexpr const AxisGains<T>& gains() const;
```

- `set_limits(opts...);`: Replaces the limits given, and keeps the others. The axis comes under a lowered one at the jerk limit.

```cpp
template<typename... Opts>
constexpr bool set_limits(const Opts&... opts);
```

An axis without a `DecelerationLimit` brakes at its `AccelerationLimit`, so a new `AccelerationLimit` is for both.

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to replace, as the constructor takes them. |

Returns: True when they are in force. False, with nothing changed, where one is not positive and finite.

- `set_gains(gains);`: Replaces the gains, false with nothing changed where they are not `valid()`.

```cpp
constexpr bool set_gains(const AxisGains<T>& gains);
```

- `reset();`: Puts the axis at rest at 0.

```cpp
constexpr void reset();
```

- `reset(state);`: Puts the axis at a state.

```cpp
constexpr bool reset(const AxisState<T>& state);
```

Returns: True when it restarted. False, with nothing changed, for a state that is not finite.

- `step_acceleration(acceleration, target);`: Runs one tick at an acceleration from a generator of your own, and lands on the target.

```cpp
constexpr T step_acceleration(T acceleration, T target);
```

The acceleration is held to the limits and to what still stops on the target, and away from it to what still stops on ± the velocity limit. Within 0.01 % of that limit of the target the axis lands whatever the acceleration is. One that is not finite, or such a target, holds the axis.

| Argument | Meaning |
| --- | --- |
| `acceleration` | Wanted acceleration [LU/s²]. |
| `target` | Target velocity [LU/s]. |

Returns: The velocity after the tick.

- `step_acceleration(acceleration, target, overrides, n);`: Runs `step_acceleration` with override jerks, as step takes them.

```cpp
template<size_t N>
constexpr T step_acceleration(T acceleration,
                              T target,
                              const damp::array<T, N>& overrides,
                              size_t n = N);
```

- `step_jerk(jerk);`: Runs one tick at a jerk, held to the limits: it stops on ± the velocity limit and on no target.

```cpp
constexpr T step_jerk(T jerk);
```

A jerk that is not finite holds the axis.

Returns: The velocity after the tick.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type. |

## References

- "On-Line Trajectory Generation in Robotic Systems" (Kröger, 2010)
- "Process Control Systems" (Shinskey, 1996), selector and override control
