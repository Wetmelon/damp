# Cascade

Runs two SISO controllers in cascade: the outer one's command is the inner one's reference.

Header <damp/controllers/composition.hpp>, Category PID and single-loop control

## Description

It is for an outer position or voltage loop around an inner velocity or current loop. Each loop has its own measurement, so a cascade is not itself a SISO controller.

```cpp
constexpr double kTs = 1e-3;
static constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 4.0, .Ki = 2.0}, kTs);
static constexpr auto kCurrent = design::pid(design::Parallel{.Kp = 1.0, .Ki = 50.0}, kTs);
static constinit Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade;
// each tick:
float u = cascade.step(speed_ref, speed, current);
```

#### Limits and anti-windup

The cascade's command is the inner law's, so its limits are too: `limits()` and `set_limits()` forward to the inner law. The outer law's limits bound the inner reference (a current command, a speed command), and are set on it, `outer().set_limits(…)`.

While the inner command is clamped, the inner loop cannot follow its reference. The cascade then tells the outer law that its command was held at the last one the inner loop could follow, and the outer law holds as against a clamp of its own. This happens when the inner law is at its output limit (`limits().actuator`), when its move is at its move limit (`limits().actuator_rate` times its sample period), and when a clamp is reported with `back_calculate`. An inner law without `limits()` tells only through `back_calculate`.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, r, y_outer, y_inner)` in place of `step`. The inner reference follows the inner measurement, as in the manual mode of a process cascade: the outer law tracks `y_inner`, and the inner law tracks u. The next `step` at the same readings returns u where both laws have an integral to preload and stay inside their limits. An outer law with nothing to preload starts from its own command.

## Other names

| Name | What it is |
| --- | --- |
| `CascadePPI` | Names a `Cascade`, of two PI controllers or of any two SISO controllers. |

## Construction

- `Cascade();`: Constructs a cascade of two default-constructed laws.

```cpp
constexpr Cascade();
```

- `Cascade(outer, inner);`: Runs the outer law `outer` around the inner law `inner`.

```cpp
constexpr Cascade(const Outer& outer, const Inner& inner);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y_outer, y_inner)` | One tick: the outer law, then the inner law on its command. |
| `track(u, r, y_outer, y_inner)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the cascade clamped the command. |
| `limits(), set_limits(lim)` | The inner law's limits; changes them at run time. |
| `last_command(), valid(), reset()` | The last command; whether both laws run; resets both. |
| `outer(), inner()` | The two laws. |

### Declarations

- `step(r, y_outer, y_inner);`: Runs one tick, the outer law and then the inner law on its command, and returns the command.

```cpp
constexpr T step(T r, T y_outer, T y_inner);
```

| Argument | Meaning |
| --- | --- |
| `r` | Reference of the outer loop. |
| `y_outer` | Measurement of the outer loop, such as a position or a voltage. |
| `y_inner` | Measurement of the inner loop, such as a velocity or a current. |

Returns: The inner law's command

- `track(u, r, y_outer, y_inner);`: Takes the place of `step` while another source drives the plant, so that the next command starts from `u`.

```cpp
constexpr void track(T u, T r, T y_outer, T y_inner);
```

The outer law tracks `y_inner` at (`r`, `y_outer`), and the inner law tracks `u` at (`y_inner`, `y_inner`).

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference of the outer loop. |
| `y_outer` | Measurement of the outer loop. |
| `y_inner` | Measurement of the inner loop. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that neither law winds up against a clamp after the cascade.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The inner law takes it. Where the clamp cut the command off, the outer law holds too, as against the inner law's own limit.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the command before the clamp. |

- `limits();`: Returns the inner law's limits, which are the cascade's: its command is the inner law's.

```cpp
constexpr auto limits() const;
```

- `set_limits(lim);`: Changes the inner law's limits, from the next tick on.

```cpp
template<typename Limits>
    requires HoldsLimits<Inner> && requires(Inner& in, const Limits& l) { in.set_limits(l); }
constexpr bool set_limits(const Limits& lim);
```

Refused (false, nothing changed) as the inner law refuses them. The outer law's are set with `outer().set_limits(…)`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `valid();`: Returns whether both laws run: each one's `valid()`, with a law that has none counted as running.

```cpp
constexpr bool valid() const;
```

- `reset();`: Resets both laws and the last command.

```cpp
constexpr void reset();
```

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `outer();`: Returns the outer law, to retune it or to read its state.

```cpp
constexpr Outer& outer();
```

- `inner();`: Returns the inner law, to retune it or to read its state.

```cpp
constexpr Inner& inner();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Outer` | The outer controller, a SISO controller. |
| `Inner` | The inner controller, a SISO controller. |
| `T` | Scalar type (default: float). |

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: anti-windup by conditional integration and by tracking, and bumpless transfer
