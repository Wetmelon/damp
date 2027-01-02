# STSMCController

Runs a super-twisting controller, a sliding mode with a continuous command.

Header <damp/controllers/stsmc.hpp>, Category Nonlinear control

## Description

It drives a sliding variable s to 0 in finite time against a disturbance whose rate is bounded. It is for a sliding variable of relative degree 1, `ṡ = b0·u + d`, with b0 the design's input gain. The switching term is integrated into the state v, so the command is continuous and needs no boundary layer. The output is the sliding-mode part alone: add a feedforward separately.

```cpp
constexpr double kTs = 1e-3;
static constinit STSMCController sta{design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0}, kTs).as<float>()}; // |ḋ| ≤ 2
// each tick, s your sliding variable:
float u = sta.step_sliding(s);
```

#### Ticks

- `step_sliding(s)` takes the sliding variable you form yourself.

- `step(r, y)` forms it from the error `e = r − y`, as `σ = −(λ·e + ė)` with ė the backward difference. This is the surface of an `SMCController`, signed so that `σ̇ = b0·u + d` for the plant `ÿ = b0·u + d`.

Each has its form of `track`: `track_sliding(u, s)` and `track(u, r, y)`.

#### Limits and anti-windup

The command's move is clamped into `actuator_rate_limits()` times Ts, then the command into `actuator_limits()`. Against those clamps, and one reported with `back_calculate`, v gives back what the tick added, up to what the clamp cut off (conditional integration). The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

#### Handing over

While another source drives the plant (an operator, another law), call `track` in place of the tick. It preloads v so that the next tick, at the same s or the same r and y, returns u clamped into `actuator_limits()`.

#### Operating point

A design about a point (an `OperatingPoint` option) gives a law whose command is `u_op` plus the super-twisting terms, so at rest at the point it is `u_op`. The command, the limits on it, `track`'s u, `back_calculate`'s arguments, and `last_command()` are absolute. The error e = r − y has no point: `y_op` cancels in it, so the law holds `y_op` for `operating_point()` alone.

## Designs

| Design | What it does |
| --- | --- |
| `stsmc` | Designs a super-twisting controller, a sliding mode with a continuous command. |

## Construction

- `STSMCController();`: Constructs a law with no design: `valid()` is false and both ticks return 0, until a design is assigned.

```cpp
constexpr STSMCController();
```

- `STSMCController(STSMCResult<U, Parts> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr STSMCController(const design::STSMCResult<U, Parts>& result);
```

- `STSMCController(STSMCResult<T, Parts> result);`: Runs a design of `design::stsmc`, with the gains, the limits, and the sample period.

```cpp
constexpr STSMCController(const design::STSMCResult<T, Parts>& result);
```

A failed design, a gain out of its domain, or a limit that is not a box does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and both ticks return 0.

- `STSMCController(other);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr STSMCController(const STSMCController<U, G, Parts>& other);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)``step_sliding(s)` | One tick, on the error or on your sliding variable. |
| `track(u, r, y)``track_sliding(u, s)` | In place of each while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command. |
| `gains()``set_gains(g)` | `k1`, `k2`, `b0`, `lambda`, `k_lin`, and `phi` in force (`design::STSMCGains`); changes them at run time. |
| `set_gains(res)` | Installs another design of `design::stsmc` at the same sample period, and keeps the limits and the memory. |
| `actuator_limits()``actuator_rate_limits()` | The limits on the command and on its rate, as the design's options. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `integral_state()` | The integral state v. |
| `last_command()``sample_time()` | The last command; the sample period. |
| `saturated()` | Whether the last command is at a limit, on u or on its rate. |
| `operating_point()``set_operating_point(op)` | The point the law works about, `u_op` and `y_op`, on a design about one; moves it at run time. |
| `valid()``reset()` | Whether the law runs; clears v, the last error, and the last command. |

- `step(r, y);`: Runs one tick on the sliding variable of the error r − y and returns the command.

```cpp
constexpr T step(T r, T y);
```

It forms `σ = −(λ·e + ė)` with `e = r − y` and ė the backward difference, 0 on the first tick, and calls `step_sliding(σ)`. For the plant `ÿ = b0·u + d` this surface obeys `σ̇ = b0·u + (d − λ·ė − r̈)`, the sign `step_sliding` assumes, so a positive error gives a command of the sign of b0, as on a PID. For another surface, call `step_sliding(s)` with your own.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`.

- `step_sliding(s);`: Runs one tick on the sliding variable `s` and returns the command.

```cpp
constexpr T step_sliding(T s);
```

v advances by one explicit-Euler step of the sample period. The step enters the next command, so behind a clamp v holds at most one step, `|k2/b0|·Ts`, past the limit.

| Argument | Meaning |
| --- | --- |
| `s` | The sliding variable, of relative degree 1: ṡ = b0·u + d. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`.

- `track_sliding(u, s);`: Takes the place of `step_sliding(s)` while another source drives the plant, so that the next command starts from `u`.

```cpp
constexpr void track_sliding(T u, T s);
```

It preloads v so that a `step_sliding` at the same `s` returns `u` clamped into `actuator_limits()`, and records `u`, so the first move is from it.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `s` | The sliding variable. |

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, so that the next command starts from `u`.

```cpp
constexpr void track(T u, T r, T y);
```

The last error moves as in a tick. Then v is preloaded so that a `step` at the same `r` and `y`, where ė = 0, returns `u` clamped into `actuator_limits()`.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference. |
| `y` | Measurement. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that v does not wind up against a clamp after the law.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The clamp cut off `u_sat − (u + u_ff)`, with u the command of the last tick. v gives back what that tick added, up to that excess. The next move is from `u_sat − u_ff`.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp. |

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr design::STSMCGains<T> gains() const;
```

- `set_gains(g);`: Changes the gains, from the next tick on, and keeps v.

```cpp
constexpr bool set_gains(const design::STSMCGains<T>& g);
```

Refused (false, nothing changed) for a `k1` or a `k2` that is not finite and positive, a `b0` that is 0 or not finite, a `lambda`, a `k_lin`, or a `phi` that is below 0 or not finite, or a coefficient (`k1/b0`, `k2/b0`) that overflows. A `Law<kRes, T>::Tunable` also refuses a `k_lin` or a `phi` other than 0 where its design has 0, which `::Dense` takes. A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design of `design::stsmc`, in any scalar, from the next tick on.

```cpp
template<typename U>
constexpr bool set_gains(const design::STSMCResult<U, Parts>& result);
```

The limits, v, the last error, and the last command stay. A law that is not `valid()`, such as one default-constructed, starts as one built from the design, with its limits and its sample period.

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

- `integral_state();`: Returns the integral state v, in the command's units, which settles at −d/b₀: the command that cancels the disturbance d.

```cpp
constexpr T integral_state() const;
```

- `last_command();`: Returns the command of the last tick, or the input the last `track` recorded.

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

`op` is the plant's point, as every runtime's `set_operating_point` takes it: the law takes its `.u`, 0 when left out, and its `.y`, and not its `.x`. The integral and the limits stay where they are, so at rest the command moves by the difference of the points' u. Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr` design's `Law<kRes, T>`, whose point is a constant of the type, and on a law whose design took no point.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: both ticks then return 0. `set_gains(g)` alone does not make it valid, since the sample period comes from a design; `set_gains(res)` does.

- `reset();`: Clears v, the last error, and the last command, and keeps the gains and the limits. The next move is from 0.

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

$$
u = -\frac{k_1}{b_0}\bigl(|s|^{1/2}\operatorname{sign}(s) + k_{lin}\,s\bigr) + v,\qquad
   \dot v = -\frac{k_2}{b_0}\bigl(\operatorname{sign}(s) + 3 k_{lin}\,|s|^{1/2}\operatorname{sign}(s) + 2 k_{lin}^2\,s\bigr) .
$$

With $k_{lin} = 0$ this is Levant's super-twisting algorithm. With $k_{lin} > 0$ the generalized form adds linear damping, for a noisy plant or one of higher order. The state $v$ is updated by explicit Euler.

## References

- "Strict Lyapunov Functions for the Super-Twisting Algorithm" (Moreno & Osorio, 2012), IEEE TAC, https://doi.org/10.1109/TAC.2012.2186179
