# Sum

Runs a controller and what `design::augment` or `design::feedforward` adds to its command, inside the limits of the actuator.

Header <damp/controllers/sum.hpp>, Category Cascade control

## Description

Call it as you call the law: `step(r, y)`. Where the law does not read y itself, as an LQ law that reads the state, y comes first and the law's own reading after it: `step(r, y, x)`. Beside a feedforward alone, which reads r and no y, the tick is the law's own: `step(r, x)`.

```cpp
static constinit Law<kDrive, float> drive; // kDrive = design::augment(kSpeed, kDob, design::ActuatorLimits{…})
float u = drive.step(r, y);                // each period: the input for the plant, inside the limits
```

#### Anti-windup

The parts learn once a tick what the clamp cut off, each its share (`design::augment`, Algorithm), at the start of the next `step` or with `back_calculate`. Between the two, `law().i_term()` still shows the integral before that.

#### Handing over

With `track(u, …)` the law tracks what the terms leave of u, so the next `step` at the same arguments starts from u. A term on the error starts from 0, and a repetitive controller then adds the correction it had learned. A disturbance observer keeps estimating while another source drives the plant. A feedforward rests at r, with its gain at DC times r.

#### About an operating point

The law alone adds the point's u. A disturbance observer runs on u and y less the point's, and a feedforward on r less the point's y, so at the point the plant gets the point's u. The limits are absolute.

`set_operating_point(op)` moves the law as its own `set_operating_point` does, a PID's command by the change of the point's u, and takes the observer and the feedforward along with no transient: the observer's estimate stays where it is, and a feedforward moves at once by its gain at DC times the change of r less the point's y. So a feedforward at the plant's inverse gain takes back a PID's move on a new point at rest on the plant, and the input stays where it is.

## Designs

| Design | What it does |
| --- | --- |
| `augment` | Adds terms that run beside a law to its command, u = `u_fb`(r, y) + Σ uᵢ, and clamps the sum. |
| `feedforward` | Adds a feedforward of the reference to a law's command, u = F(r) + `u_fb`(r, y), and clamps the sum, so that a step of the reference moves the actuator at once and the law corrects what is left. |

## Construction

- `Sum();`: Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`.

```cpp
constexpr Sum();
```

- `Sum(result);`: Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`.

```cpp
template<class R>
constexpr Sum(const R& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)``step(r, y, m)``step(r, m)` | One tick: the law, the terms, then the limits on their sum. |
| `track(u, r, y)``track(u, r, y, m)``track(u, r, m)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the limits changed it. |
| `actuator_limits()``actuator_rate_limits()` | The limits on the sum; the law's own are `law().actuator_limits()`. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `last_command()` | The last input returned. |
| `saturated()` | Whether that input is at a limit, on it or on its rate. |
| `last_status()` | What the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one. |
| `operating_point()``set_operating_point(op)` | The law's point, and moves it. |
| `valid()``sample_time()` | Whether every part runs; their sample period. |
| `reset()` | Every part at rest. |
| `set_gains(res)` | Installs another design of the same parts, or nothing; the terms move with the law's point as on `set_operating_point`. |
| `law()``part<I>()` | The law; the I-th term, from 1, with its own functions, such as an observer's estimate; a feedforward is `part<1>()`. |

- `step(r, y);`: Runs one tick, the law, the terms, and the limits on their sum, and returns the input for the plant.

```cpp
constexpr T step(T r, T y);
```

| Argument | Meaning |
| --- | --- |
| `r` | The reference. |
| `y` | The reading. |

Returns: The input, inside the limits; 0 on a law that is not `valid()`.

- `step(r, y, m);`: Runs one tick on a law that does not read y: `y` for the terms, then the law's own reading `m`, such as the state x.

```cpp
template<typename M>
    requires(kOwnReading<M> && !kForwardOnly)
constexpr T step(T r, T y, const M& m);
```

- `step(r, m);`: Runs one tick on a law that does not read y, beside a feedforward, which reads none either: the law's own reading `m`, such as the state x.

```cpp
template<typename M>
    requires(kOwnReading<M> && kForwardOnly)
constexpr T step(T r, const M& m);
```

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, so that the next input starts from `u`.

```cpp
constexpr void track(T u, T r, T y);
```

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | The reference. |
| `y` | The reading. |

- `track(u, r, y, m);`: Takes the place of `step(r, y, m)` while another source drives the plant.

```cpp
template<typename M>
    requires(kOwnReading<M> && !kForwardOnly)
constexpr void track(T u, T r, T y, const M& m);
```

- `track(u, r, m);`: Takes the place of `step(r, m)` while another source drives the plant.

```cpp
template<typename M>
    requires(kOwnReading<M> && kForwardOnly)
constexpr void track(T u, T r, const M& m);
```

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

- `set_operating_point(Point op);`: Moves the law to another operating point, from the next tick on, as the law's own `set_operating_point` does; a disturbance observer's estimate stays where it is.

```cpp
template<typename Point>
    requires requires(Core& core, const Point& op) { core.set_operating_point(op); }
constexpr bool set_operating_point(const Point& op);
```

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
| `Store` | Where the designs and the limits live, set by `Law<kRes, T>` or deduced from the design. |
| `N` | The number of parts, the law and its terms. |

## See also

- `design::augment`, `design::feedforward`
