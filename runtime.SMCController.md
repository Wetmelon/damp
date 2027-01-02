# SMCController

Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there.

Header <damp/controllers/smc.hpp>, Category Nonlinear control

## Description

On that line, the sliding surface, the error decays at the rate you choose, under any disturbance or model error that the switching gain exceeds.

```cpp
constexpr double kTs = 1e-3;
static constinit SMCController smc{design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs).as<float>()};
// each tick:
float u = smc.step(r, y);
```

`design::smc` says how to choose the gains, and when to use another law.

The error's rate is its backward difference, `(e − e_prev)/Ts`, so a noisy y puts its noise on the surface. Filter the measurement on a real sensor.

#### Limits

The command's move is clamped into `actuator_rate_limits()` times Ts, then the command into `actuator_limits()`. The law keeps only the last error, so a clamp winds nothing up. A move limit turns the jumps between `±k/b0` into ramps. The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

#### Operating point

A design about a point (an `OperatingPoint` option) gives a law whose command is `u_op` plus the relay's share, so at rest at the point it is `u_op`. The command, the limits on it, `track`'s u, `back_calculate`'s arguments, and `last_command()` are absolute. The error e = r − y has no point: `y_op` cancels in it, so the law holds `y_op` for `operating_point()` alone.

## Designs

| Design | What it does |
| --- | --- |
| `smc` | Designs a first-order sliding-mode controller for a SISO plant of relative degree two. |

## Construction

- `SMCController();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr SMCController();
```

- `SMCController(SMCResult<U, Parts> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr SMCController(const design::SMCResult<U, Parts>& result);
```

- `SMCController(SMCResult<T, Parts> result);`: Runs a design of `design::smc`, with the gains, the limits, and the sample period.

```cpp
constexpr SMCController(const design::SMCResult<T, Parts>& result);
```

A failed design, a gain out of its domain, or a limit that is not a box does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

- `SMCController(other);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr SMCController(const SMCController<U, G, Parts>& other);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)` | One tick at the design's sample period. |
| `track(u, r, y)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command. |
| `gains()``set_gains(g)` | `lambda`, `k`, `b0`, and `phi` in force (`design::SMCGains`); changes them at run time. |
| `set_gains(res)` | Installs another design of `design::smc` at the same sample period, and keeps the limits and the memory. |
| `actuator_limits()``actuator_rate_limits()` | The limits on the command and on its rate, as the design's options. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `last_command()``sample_time()` | The last command; the sample period. |
| `saturated()` | Whether the last command is at a limit, on u or on its rate. |
| `operating_point()``set_operating_point(op)` | The point the law works about, `u_op` and `y_op`, on a design about one; moves it at run time. |
| `valid()``reset()` | Whether the law runs; clears the last error and the last command. |

- `step(r, y);`: Runs one tick and returns the command.

```cpp
constexpr T step(T r, T y);
```

The error's rate is 0 on the first tick, so it has no derivative kick.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`.

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant.

```cpp
constexpr void track(T u, T r, T y);
```

The law has no memory to preload. `track` keeps the last error current, so a `step` at the same `r` and `y` has no derivative kick, and records `u`, so the first move is from it.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference. |
| `y` | Measurement. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, where a stage after the law clamped its command.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

Nothing winds up, so this only sets where the next move starts from: `u_sat − u_ff`, the law's share of what went out.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp. |

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr design::SMCGains<T> gains() const;
```

- `set_gains(g);`: Changes the gains, from the next tick on, and keeps the last error.

```cpp
constexpr bool set_gains(const design::SMCGains<T>& g);
```

Refused (false, nothing changed) for a `lambda` or a `k` that is not finite and positive, a `b0` that is 0 or not finite, a `phi` that is below 0 or not finite, or a coefficient that overflows. A `Law<kRes, T>::Tunable` also refuses a `phi > 0` on a design without a boundary layer, which `::Dense` takes. A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design of `design::smc`, in any scalar, from the next tick on.

```cpp
template<typename U>
constexpr bool set_gains(const design::SMCResult<U, Parts>& result);
```

The limits, the last error, and the last command stay. A law that is not `valid()`, such as one default-constructed, starts as one built from the design, with its limits and its sample period.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one at another sample period, or gains `set_gains(g)` refuses.

- `actuator_limits();`: Returns the limits on the command in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ActuatorLimits<1, T> actuator_limits() const;
```

- `actuator_rate_limits();`: Returns the limits on the command's rate in force, per second: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, from the next tick on, and keeps the others.

```cpp
template<typename... Opts>
    requires(kLimitsHeld && sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes the options that the design takes, `ActuatorLimits` and `ActuatorRateLimits`: one or both, in any order. An end left out is unbounded. To move one end, change it on what the getter returns: `auto lim = law.actuator_limits(); lim.upper = 0.8f;`. Refused as a whole (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to change. |

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

- `saturated();`: Returns whether the last command is at an end of `actuator_limits()`, or was cut by `actuator_rate_limits()`. A `back_calculate` does not change it, and after a `track` it says so of the input tracked.

```cpp
constexpr bool saturated() const;
```

- `operating_point();`: Returns the operating point the law works about: the loop's `u_op` and `y_op`, the design's or the last one `set_operating_point` took.

```cpp
constexpr design::OperatingPoint<0, 1, 1, T> operating_point() const;
```

Present on a law whose design is about a point. The plant's x there is not the law's: it reads none of it.

- `set_operating_point(op);`: Moves the law to another operating point, from the next tick on.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

`op` is the plant's point, as every runtime's `set_operating_point` takes it: the law takes its `.u`, 0 when left out, and its `.y`, and not its `.x`. The error's memory and the limits stay where they are, so at rest the command moves by the difference of the points' u. Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr` design's `Law<kRes, T>`, whose point is a constant of the type, and on a law whose design took no point.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then returns 0. `set_gains(g)` alone does not make it valid, since the sample period comes from a design; `set_gains(res)` does.

- `reset();`: Clears the last error and the last command, and keeps the gains and the limits. The next move is from 0.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
| `Parts` | What the law holds beyond its gains (`damp::Holds`; on its own members, a Law's design says): `Holds::point`, it works about an operating point. |

## Algorithm

With $e = r - y$, the surface and the law are

$$
s = \lambda e + \dot e,\qquad u = \frac{k}{b_0}\,\operatorname{sat}(s/\phi),
$$

where $\operatorname{sat}$ is the true sign for $\phi = 0$. On $s = 0$ the error decays as $e(t) = e(0)\,e^{-\lambda t}$. The surface is the case of relative degree 2 of Slotine's $(d/dt + \lambda)^{n-1} e$. For the plant $\ddot y = f + b_0 u$ it obeys $\dot s = -b_0 u + \ldots$, so the term above drives it to 0 in finite time while $k$ exceeds the disturbance.

## References

- "Variable Structure Systems with Sliding Modes" (Utkin, 1977), IEEE TAC 22(2), https://doi.org/10.1109/TAC.1977.1101446
- "Applied Nonlinear Control" (Slotine & Li, 1991), Prentice Hall, ch. 7: the surface and the boundary layer
