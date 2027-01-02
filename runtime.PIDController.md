# PIDController

Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it.

Header <damp/controllers/pid.hpp>, Category Single-loop control

## Description

One type runs the four laws. `Mode` picks the terms the tick computes, and the aliases `PController`, `PIController`, and `PDController` name the narrower ones. A law built from a design runs on its gains, its limits, and its sample period. `Law<kRes, float>` of a `constexpr` design is this type with its gains as constants of the type, so it holds only the terms the design uses. Use `PIDController` for a design made at start-up, from a step or relay test the target ran or from gains read from storage.

```cpp
constexpr double kTs = 0.01;
static constinit PIDController pid{design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, kTs).as<float>()};
// each tick:
float u = pid.step(r, y);
```

#### Ticks

`step(r, y)` runs at the design's sample period Ts. Its coefficients are computed when the gains and the limits are set, so it divides by nothing. `step(r, y, dt)` runs over a measured period `dt`, for a loop with jitter or a variable rate. It takes one division where the law has a derivative.

A law ticked only by `step(r, y, dt)` needs no sample period. Default-construct it, then call `set_gains` and `set_limits`. A `step(r, y)` then has no period to integrate or differentiate over: the integral and the derivative hold, and a bounded move limit allows no move.

#### Limits and anti-windup

The integral is clamped into `integral_limits()`, then the command's move into `actuator_rate_limits()` times the period, then the command into `actuator_limits()`. Against those two clamps, and one reported with `back_calculate`, the integral gives back what the tick added, up to what the clamp cut off (conditional integration). With a tracking time it unwinds instead, by `min(Ts/tracking_time, 1)` of what the clamp cut off (back-calculation).

The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0, or from the point's u on a design about an operating point.

#### Changing gains and limits

Read the gains or the limits, change them, and set them. They take effect at the next tick:

```cpp
auto g = pid.gains();
g.Kp = 2.5f;
if (!pid.set_gains(g)) { } // refused: nothing changed
if (!pid.set_limits(design::ActuatorLimits{.lower = -v_bus, .upper = v_bus})) { } // the other limits stay
```

The law holds the integral term in u's units, not the integral of the error, so a new `Ki` changes its rate and not its value. Retuning does not bump the command.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, r, y)` in place of `step(r, y)`. It preloads the integral so that the first `step` starts from u. A P or a PD has nothing to preload: `track` keeps its derivative memory current, so the first `step` has no kick. With a `design::Handover{.fade_time}` among the design's options, the first `step` is u clamped into the actuator limits, and the mismatch with the law's own command decays by `exp(−Ts/fade_time)` each tick (`exp(−dt/fade_time)` over a measured `dt`). Without one the law holds nothing for it.

#### Operating point

A design about a point (a linearization as the plant, or an `OperatingPoint` option) gives a law whose arguments, command, and limits on the command are absolute. The terms read `r − y_op` and `y − y_op`, each formed once, and the command is `u_op` plus the terms, so at the point it is `u_op`. `i_term()` and `d_term()` are the terms, without `u_op`, and `IntegralLimits` bound that I term. Without a point the law holds none and does no work for one.

#### Angles

On an angle axis, pass the reference nearest to the measurement, `pid.step(y + wrap_pi(r - y), y)`, so that the P and the I terms see the error the short way round. With `c` other than 1 the D term also reads y, so unwrap y first with a `PhaseUnwrapper`. Keep `b = 1`: otherwise the P term holds `−Kp·(1 − b)·y`, which depends on the absolute angle and not on the error.

#### A design that failed

A failed design does not compile when it is constant-evaluated. The same goes for one with a gain its mode does not compute, such as a `Kd` on a PI, a gain or a filter time out of its domain, a sample period that is not positive, or a limit that is not a box. At run time it leaves `valid()` false, and `step()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `pid` | Designs a PID controller from what you know of the plant, or from gains you already have, deployed at `Ts`. |

## Construction

- `PIDController();`: Constructs a law with no gains: `valid()` is false and `step()` returns 0, until a design is assigned or `set_gains` takes gains.

```cpp
constexpr PIDController();
```

It has no sample period, so after `set_gains` it is ticked with `step(r, y, dt)`.

- `PIDController(PIDResult<U, Parts> r);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr PIDController(const design::PIDResult<U, Parts>& r);
```

- `PIDController(PIDResult<T, Parts> r);`: Runs a design of `design::pid`, with its gains, its limits, and its sample period.

```cpp
constexpr PIDController(const design::PIDResult<T, Parts>& r);
```

A design can be assigned too: `PIController c = design::pid(model, kTs, rule).as<float>();`. One the law refuses does not compile when it is constant-evaluated, and at run time leaves `valid()` false.

- `PIDController(o);`: Copies a law, with its live state, from another scalar, from a `Law<kRes, T>`, or into a mode with more terms.

```cpp
template<typename U, PIDMode M, typename G, Holds P>
constexpr PIDController(const PIDController<U, M, G, P>& o);
```

A term `o` does not compute starts at rest. A PI copied into a PID keeps its integral, and its derivative starts on the next tick with no kick. The terms `o` does not have get a gain of 0.

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)` | One tick at the design's sample period. |
| `step(r, y, dt)` | One tick over a measured period `dt` [s]. |
| `track(u, r, y)``track(u, r, y, dt)` | In place of each `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command. |
| `gains()``set_gains(g)` | The gains in force (`design::PIDGains`); changes them at run time. |
| `set_gains(res)` | Installs another design of `design::pid`, such as one on a relay test's point, at the same sample period. |
| `actuator_limits()``actuator_rate_limits()``integral_limits()` | The limits on the command, on its rate, and on the integral term. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `operating_point()``set_operating_point(op)` | The point the law works about, `u_op` and `y_op`, on a design about one; moves it at run time. |
| `i_term()``d_term()``set_i_term(value)` | The integral and the derivative terms, in u's units; sets the integral term. |
| `last_command()``sample_time()` | The last command; the sample period. |
| `saturated()` | Whether the last command is at a limit, on u or on its rate. |
| `valid()``reset()` | Whether the law runs; clears the integral, the derivative, and the last command. |

- `step(r, y);`: Runs one tick at the design's sample period and returns the command.

```cpp
constexpr T step(T r, T y);
```

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`.

- `step(r, y, dt);`: Runs one tick over the measured period `dt` and returns the command.

```cpp
constexpr T step(T r, T y, T dt);
```

The move limit is `actuator_rate_limits()` times `dt`. A `back_calculate` after it counts with that `dt` too. A `dt` that is not finite and positive holds the state and returns the last command, and a `back_calculate` after it leaves the integral as it is.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |
| `dt` | Time since the last tick [s], finite and positive. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`.

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, so that the next command starts from `u`.

```cpp
constexpr void track(T u, T r, T y);
```

The derivative's memory moves as in a tick. Then the integral is preloaded so that a `step` at the same `r` and `y` returns `u` clamped into the actuator limits. The integral limits clamp it last, and leave the command short of `u` by what they took. With `Ki = 0` the integral stays as it is. `u` is recorded as the command applied, so the first move is from it.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference. |
| `y` | Measurement. |

- `track(u, r, y, dt);`: Takes the place of `step(r, y, dt)` while another source drives the plant.

```cpp
constexpr void track(T u, T r, T y, T dt);
```

It is `track(u, r, y)` over the measured period `dt`. The preload is exact where the next tick has the same `dt`. A `dt` that is not finite and positive holds the state and records `u`.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference. |
| `y` | Measurement. |
| `dt` | Time since the last tick [s], finite and positive. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that the integral does not wind up against a clamp after the law.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

Call it in the same tick as `step()`, after the stage that clamps. The clamp cut off `u_sat − (u + u_ff)`, with u the command `step()` returned. The integral gives back what the last tick added, up to that excess. With a tracking time it unwinds by `min(dt/tracking_time, 1)` of the excess instead, with dt the period of that tick. The next move is from `u_sat − u_ff`. A P or a PD has nothing to wind up, and records only that.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp. |

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr design::PIDGains<T> gains() const;
```

A term the mode does not compute reads at its default: `Ki = 0` and `tracking_time = 0` on a P or a PD, and `Kd = 0`, `Tf = 0`, and `c = 1` on a P or a PI. A term a `Law<kRes, T>` leaves out reads at the value its design gave it.

- `set_gains(g);`: Changes the gains, from the next tick on.

```cpp
constexpr bool set_gains(const design::PIDGains<T>& g);
```

The integral term keeps its value, so the command does not jump. A law default-constructed, or built from a refused design, is `valid()` after gains it takes, where its sample period is finite and not negative and its limits are boxes.

Refused (false, nothing changed) for:

- a gain that is not finite, or a `Tf` or a `tracking_time` below 0;

- a gain the mode does not compute, such as a `Kd` on a PI;

- a coefficient that overflows at the sample period;

- on a `Law<kRes, T>::Tunable`, a term its design left out, such as a `Tf` on a design without a derivative filter, or a `b` other than 1 on one at `b = 1`. `::Dense` takes it.

A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design of `design::pid`, in any scalar: its gains, and its operating point and handover where the law has them.

```cpp
template<typename U>
constexpr bool set_gains(const design::PIDResult<U, Parts>& result);
```

The limits, the integral, and the last command stay, so the command does not jump; a design about another operating point moves it by the difference of their u, as `set_operating_point` does. A law that is not `valid()`, such as one default-constructed, starts as one built from the design, with its limits and its sample period. A relay test's design goes in this way:

```cpp
if (out.status == RelayAutotuneStatus::Done) {
const auto res = design::pid(
    design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, kTs, design::LoopShape{.phase_margin = 45.0});

if (!pid.set_gains(res)) { } // refused: the loop keeps its gains
}
```

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one at another sample period, or gains `set_gains(g)` refuses.

- `actuator_limits();`: Returns the limits on the command in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ActuatorLimits<1, T> actuator_limits() const;
```

- `actuator_rate_limits();`: Returns the limits on the command's rate in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const;
```

- `integral_limits();`: Returns the limits on the integral term in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`. About an operating point they bound the term alone, without `u_op`.

```cpp
constexpr design::IntegralLimits<1, T> integral_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, from the next tick on, and keeps the others.

```cpp
template<typename... Opts>
    requires(kLimitsHeld && sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes `ActuatorLimits`, `ActuatorRateLimits`, and `IntegralLimits`: one or more, in any order. The integral is clamped into its new limits at once. An end left out is unbounded. To move one end, change it on what the getter returns: `auto lim = pid.actuator_limits(); lim.upper = 0.8f;`. Refused as a whole (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, nor do `IntegralLimits` on a P or a PD, and `::Dense` takes them all. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to change. |

- `operating_point();`: Returns the operating point the law works about: the loop's `u_op` and `y_op`, the design's or the last one `set_operating_point` took.

```cpp
constexpr design::OperatingPoint<0, 1, 1, T> operating_point() const;
```

Present on a law whose design is about a point (a linearization as the plant, or an `OperatingPoint` option). The plant's x there is not the law's: a PID reads none of it.

- `set_operating_point(op);`: Moves the law to another operating point, from the next tick on.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

`op` is the plant's point, as every runtime's `set_operating_point` takes it: the law reads its `.u`, 0 when left out, and its `.y`, which it needs, and not its `.x`. The integral, the derivative, and the limits stay where they are, so at rest the command moves by the difference of the points' u. Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr` design's `Law<kRes, T>`, whose point is a constant of the type, and on a law whose design took no point.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `i_term();`: Returns the integral term, in u's units: 0 on a P or a PD.

```cpp
constexpr T i_term() const;
```

- `set_i_term(value);`: Sets the integral term to `value`, clamped into its limits: a preload, or a leak an outer loop applies. One that is NaN or ±Inf changes nothing.

```cpp
constexpr void set_i_term(T value);
```

- `d_term();`: Returns the filtered derivative term, in u's units: 0 on a P or a PI.

```cpp
constexpr T d_term() const;
```

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `sample_time();`: Returns the sample period Ts [s]: 0 for a law with no fixed period.

```cpp
constexpr T sample_time() const;
```

- `saturated();`: Returns whether the last command is at an end of `actuator_limits()`, or was cut by `actuator_rate_limits()`. A `back_calculate` does not change it, and after a `track` it says so of the input tracked.

```cpp
constexpr bool saturated() const;
```

- `valid();`: Returns whether the law runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, until a design is assigned or `set_gains` takes gains, and when built from a design it refuses. `step()` then returns 0.

- `reset();`: Clears the integral, the derivative, and the last command, and keeps the gains and the limits. The next move is from 0, or from the point's u about an operating point.

```cpp
constexpr void reset();
```

## Returned types

### `PIDGains`

Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time.

The gains a design hands its runtime (`PIDResult::gains`), and the ones the runtime takes at run time (`PIDController::gains`, `set_gains`), with the analysis maps of the continuous law: `to_continuous_transfer_function`, `to_continuous_transfer_function_ff`, `eval_fb`, `eval_ff`, `to_continuous_state_space`, and to_continuous_state_space_2dof. An aggregate: every field has a safe default (no back-calculation, b = c = 1, unfiltered derivative), so name only the knobs you set — `design::PIDGains{.Kp = 4.0, .Ki = 8.0}`. A design is `design::pid`'s: a rule on a model, or the gains you have, `design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`, whose options set the rest (`DerivativeFilter`, `SetpointWeights`, `AntiWindup`) and the limits (`ActuatorLimits`), which are not gains. An output limit is enough for anti-windup: with `tracking_time` = 0 the integral holds against the clamp (conditional integration), its own or one reported with `back_calculate`. A `tracking_time` T_t > 0 unwinds it by back-calculation instead, a share min(T_s/T_t, 1) of the clamp's excess each tick.

Special cases:

- b=1, c=1: Standard PID (P and D on error)

- b=1, c=0: PI-D (D on measurement - no derivative kick)

- b=0, c=0: I-PD (P and D on measurement - no setpoint kick)

| Field | Type | Meaning |
| --- | --- | --- |
| `Kp` | `T` |  |
| `Ki` | `T` |  |
| `Kd` | `T` |  |
| `tracking_time` | `T` | [s] Back-calculation tracking time T_t: a clamp's excess unwinds the integral by min(T_s/T_t, 1) of it each tick. 0 (default): no unwinding, I holds against a clamp (conditional integration). T_t = T_i = Kp/Ki is the usual choice. |
| `b` | `T` | Proportional setpoint weight (0=I-PD, 1=standard PID). |
| `c` | `T` | Derivative setpoint weight (0=PI-D, 1=standard PID). |
| `Tf` | `T` | Derivative filter time constant (0 = unfiltered). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar. |
| `Mode` | The terms the tick computes. |
| `Gains` | Where the gains live: in the object, every term held (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it, which hold the terms of their design. |
| `Parts` | What the law holds beyond its gains (`damp::Holds`; on its own members, a Law's design says): `Holds::point`, it works about an operating point; `Holds::handover`, the command after a `track` fades from the input tracked (`design::Handover`). |

## Algorithm

At the sample period $T_s$, or at `dt` in its place,

$$
I \leftarrow I + K_i T_s\,e,\quad
   D \leftarrow \tfrac{T_f}{T_s + T_f} D + \tfrac{K_d}{T_s + T_f}\,\Delta(c r - y),\quad
   u = \mathrm{sat}\big(K_p(b r - y) + I + D\big) ,
$$

with $e = r - y$. The first tick takes $\Delta = 0$, so the derivative has no kick.

## Compare with MATLAB®

Compare with MATLAB®'s `pid(…)` then `c2d` (`matlab::pid`, `matlab::c2d`), which design the discrete law this runs.

## Other names

| Name | What it is |
| --- | --- |
| `PController` | Names the proportional controller, a `PIDController` without an integral or a derivative. |
| `PDController` | Names the PD controller, a `PIDController` without an integral. |
| `PIController` | Names the PI controller, a `PIDController` without a derivative. |

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.3 to §4.4 (the PID's forms), and §3.5 (anti-windup and bumpless transfer)
