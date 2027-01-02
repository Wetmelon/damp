# Feedforward

Runs a controller and a feedforward from its references to its commands, inside the limits of the actuators.

Header <damp/controllers/feedforward.hpp>, Category Cascade control

## Description

Call it as you call the law: `step(r, …)` with the arguments of the law's own `step`, `step(r, x)` on an LQI and `step(r, y)` on an LQG.

```cpp
static constinit Law<kForward, float> law; // kForward = design::feedforward(kLqi, Matrix{{2.0, 0.0}, {0.1, 1.5}}, design::ActuatorLimits{…})
const ColVec<2, float> u = law.step({r0, r1}, x); // each period: the inputs for the plant, inside the limits
```

#### Anti-windup

The law learns once a tick what the clamps cut off, at the start of the next `step` or with `back_calculate`: of each channel, no more than takes its own command to 0, or to the operating point's u, as the rest is the gain's (`design::feedforward`, Algorithm).

#### About an operating point

r is absolute, as the law takes it, and the gain works on r less the references at the point, so at the point the plant gets the point's u.

## Construction

- `Feedforward();`: Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`.

```cpp
constexpr Feedforward();
```

- `Feedforward(result);`: Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`.

```cpp
template<class R>
constexpr Feedforward(const R& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, …)` | One tick: the law, the gain on r, then the limits on their sum. |
| `track(u, r, …)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the limits changed it. |
| `actuator_limits()``actuator_rate_limits()` | The limits on the sum; the law's own are `law().actuator_limits()`. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `last_command()` | The last input returned. |
| `saturated()` | Whether that input is at a limit, on it or on its rate, on one of its channels. |
| `last_status()` | What the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one. |
| `operating_point()``set_operating_point(op)` | The law's point, and moves it, and the references at it with it. |
| `valid()``sample_time()` | Whether the law runs; its sample period. |
| `reset()` | The law at rest. |
| `set_gains(res)` | Installs another design of the same sizes, or nothing. |
| `law()` | The law, with its own functions. |

- `step(r, m...);`: Runs one tick, the law, the gain on `r`, and the limits on their sum, and returns the input for the plant.

```cpp
template<typename... M>
    requires requires(Inner& in, const Reference& ref, const M&... m) { in.step(ref, m...); }
constexpr Command step(const Reference& r, const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `r` | The references. |
| `m` | What the law's own `step` takes after them: x, or y. |

Returns: The input, inside the limits; 0 on a law that is not `valid()`.

- `track(u, r, m...);`: Takes the place of `step(r, …)` while another source drives the plant, so that the next input starts from `u`.

```cpp
template<typename... M>
    requires requires(Inner& in, Given u, const Reference& ref, const M&... m) { in.track(u, ref, m...); }
constexpr void track(Given u, const Reference& r, const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | The references. |
| `m` | What the law's own `track` takes after them: x, or y. |

- `back_calculate(u_sat, u_ff);`: Record the input the plant received, where a stage after the limits changed it: the parts learn of both clamps at once.

```cpp
constexpr void back_calculate(Given u_sat, Given u_ff = Command{});
```

- `actuator_limits();`: The limits on the input the plant gets: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::ActuatorLimits<kCommands, T> actuator_limits() const;
```

- `actuator_rate_limits();`: The limits on that input's rate, per second: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::ActuatorRateLimits<kCommands, T> actuator_rate_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, `ActuatorLimits`, `ActuatorRateLimits`, or both, from the next tick on, and keeps the others: false, nothing changed, for a limit that is not a box, or one the operator refuses (its `take_limits`). One a ::Tunable's design left out does not compile.

```cpp
template<typename... Opts>
    requires(damp::is_same_v<Fixed, void> && sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

- `last_command();`: The input of the last step, or the one the last track recorded.

```cpp
constexpr Command last_command() const;
```

- `saturated();`: Whether that input is at an end of `actuator_limits()`, or was cut by `actuator_rate_limits()`, on one of its channels. The law's own limits are `law()`.`saturated()`'s.

```cpp
constexpr bool saturated() const;
```

- `last_status();`: What the law's filter did with the last reading, on a law that runs on one.

```cpp
constexpr UpdateStatus last_status() const;
```

- `operating_point();`: The operating point the law works about, as the law's own does.

```cpp
constexpr auto operating_point() const;
```

- `set_operating_point(Point op);`: Move the law to another operating point, from the next tick on, as its own `set_operating_point` does; the other parts keep their memory, deviations from the point.

```cpp
template<typename Point>
    requires(kPoint && requires(Inner& in, const Point& op) { in.set_operating_point(op); })
constexpr bool set_operating_point(const Point& op);
```

- `set_operating_point(Point op);`: Moves the law to another operating point, and the references that the gain works about with it, from the next tick on.

```cpp
template<typename Point>
constexpr bool set_operating_point(const Point& op);
```

The gain's share moves at once, by the gain times the change of r less the references at the point.

Returns: False, nothing changed, where the law refuses the point.

- `sample_time();`: [s] The sample period.

```cpp
constexpr T sample_time() const;
```

- `reset();`: Every part's reset, and the input at rest.

```cpp
constexpr void reset();
```

- `set_gains(result);`: Install another design of the operator, from the next tick on, as CompositeCore's: the limits (`set_limits`) and the memory stay, and a law that is not `valid()` starts with the design's limits.

```cpp
template<composite_result R>
    requires requires(Core& core, const R& r) { core.set_gains(r); }
constexpr bool set_gains(const R& result);
```

- `law();`: The law, with its own functions: its gains, its limits, an estimator.

```cpp
constexpr auto law();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Store` | Where the design and the limits live, set by `Law<kRes, T>` or deduced from the design. |

## See also

- `design::feedforward`
