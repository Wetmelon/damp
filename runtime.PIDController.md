# PIDController

Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it.

Header <damp/controllers/pid.hpp>, Category PID and single-loop control

## Description

One type runs the four laws. `Mode` picks the terms the tick computes, and the aliases `PController`, `PIController`, and `PDController` name the narrower ones. A law built from a design runs on its gains, its limits, and its sample period.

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

The integral is clamped into `limits().integral`, then the command's move into `limits().actuator_rate` times the period, then the command into `limits().actuator`. Against those two clamps, and one reported with `back_calculate`, the integral gives back what the tick added, up to what the clamp cut off (conditional integration). With a tracking time it unwinds instead, by `min(Ts/tracking_time, 1)` of what the clamp cut off (back-calculation).

The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

#### Changing gains and limits

Read the gains or the limits, change them, and set them. They take effect at the next tick:

```cpp
auto g = pid.gains();
g.Kp = 2.5f;
if (!pid.set_gains(g)) { } // refused: nothing changed
auto lim = pid.limits();
lim.actuator = {.lower = -v_bus, .upper = v_bus};
if (!pid.set_limits(lim)) { }
```

The law holds the integral term in u's units, not the integral of the error, so a new `Ki` changes its rate and not its value. Retuning does not bump the command.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, r, y)` in place of `step(r, y)`. It preloads the integral so that the first `step` starts from u. A P or a PD has nothing to preload: `track` keeps its derivative memory current, so the first `step` has no kick.

#### Angles

On an angle axis, pass the reference nearest to the measurement, `pid.step(y + wrap_pi(r - y), y)`, so that the P and the I terms see the error the short way round. With `c` other than 1 the D term also reads y, so unwrap y first with a `PhaseUnwrapper`. Keep `b = 1`: otherwise the P term holds `−Kp·(1 − b)·y`, which depends on the absolute angle and not on the error.

#### A design that failed

A failed design does not compile when it is constant-evaluated. The same goes for one with a gain its mode does not compute, such as a `Kd` on a PI, a gain or a filter time out of its domain, a sample period that is not positive, or a limit that is not a box. At run time it leaves `valid()` false, and `step()` returns 0.

## Other names

| Name | What it is |
| --- | --- |
| `PController` | Names the proportional controller, a `PIDController` without an integral or a derivative. |
| `PDController` | Names the PD controller, a `PIDController` without an integral. |
| `PIController` | Names the PI controller, a `PIDController` without a derivative. |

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

- `PIDController(r);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr PIDController(const design::PIDResult<U>& r);
```

- `PIDController(r);`: Runs a design of `design::pid`, with its gains, its limits, and its sample period.

```cpp
constexpr PIDController(const design::PIDResult<T>& r);
```

A design can be assigned too: `PIController c = design::pid(model, kTs, rule).as<float>();`. One the law refuses does not compile when it is constant-evaluated, and at run time leaves `valid()` false.

- `PIDController(o);`: Copies a law, with its live state, from another scalar, from a `Law<kRes, T>`, or into a mode with more terms.

```cpp
template<typename U, PIDMode M, typename G>
    requires(kHeld && detail::pid_mode_covers(Mode, M))
constexpr PIDController(const PIDController<U, M, G>& o);
```

A term `o` does not compute starts at rest. A PI copied into a PID keeps its integral, and its derivative starts on the next tick with no kick. The terms `o` does not have get a gain of 0.

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)` | One tick at the design's sample period. |
| `step(r, y, dt)` | One tick over a measured period `dt` [s]. |
| `track(u, r, y), track(u, r, y, dt)` | In place of each `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command. |
| `gains(), set_gains(g)` | The gains in force (`design::PIDGains`); changes them at run time. |
| `limits(), set_limits(lim)` | The limits on the command, its move, and the integral (`design::PIDLimits`); changes them at run time. |
| `actuator_move()` | The limits on one tick's move. |
| `i_term(), d_term(), set_i_term(value)` | The integral and the derivative terms, in u's units; sets the integral term. |
| `last_command(), sample_time()` | The last command; the sample period. |
| `valid(), reset()` | Whether the law runs; clears the integral, the derivative, and the last command. |

### Declarations

- `valid();`: Returns whether the law runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, until a design is assigned or `set_gains` takes gains, and when built from a design it refuses. `step()` then returns 0.

- `step(r, y);`: Runs one tick at the design's sample period and returns the command.

```cpp
constexpr T step(T r, T y);
```

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`

- `step(r, y, dt);`: Runs one tick over the measured period `dt` and returns the command.

```cpp
constexpr T step(T r, T y, T dt);
```

The move limit is `limits().actuator_rate` times `dt`. A `back_calculate` after it counts with that `dt` too. A `dt` that is not finite and positive holds the state and returns the last command, and a `back_calculate` after it leaves the integral as it is.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |
| `dt` | Time since the last tick [s], finite and positive. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`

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

Call it in the same tick as `step()`, after the stage that clamps. The clamp cut off `u_sat − (u + u_ff)`, with u the command `step()` returned. The integral gives back what the last tick added, up to that excess. With a tracking time it unwinds by `min(h/tracking_time, 1)` of the excess instead, with h the period of that tick. The next move is from `u_sat − u_ff`. A P or a PD has nothing to wind up, and records only that.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp. |

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `reset();`: Clears the integral, the derivative, and the last command, and keeps the gains and the limits. The next move is from 0.

```cpp
constexpr void reset();
```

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

- `limits();`: Returns the limits in force: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::PIDLimits<T> limits() const;
```

A limit the law does not hold reads unbounded, as does the integral's on a P or a PD.

- `set_limits(lim);`: Changes the limits, from the next tick on.

```cpp
constexpr bool set_limits(const design::PIDLimits<T>& lim);
```

The integral is clamped into its new limits at once. A P or a PD checks the integral's limits and does not keep them. Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded, which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `actuator_move();`: Returns the limits on one tick's move, `limits().actuator_rate` times Ts: unbounded where the law holds none.

```cpp
constexpr Bounds<1, T> actuator_move() const;
```

- `i_term();`: Returns the integral term, in u's units: 0 on a P or a PD.

```cpp
constexpr T i_term() const;
```

- `set_i_term(value);`: Sets the integral term to `value`, clamped into its limits: a preload, or a leak an outer loop applies.

```cpp
constexpr void set_i_term(T value);
```

- `d_term();`: Returns the filtered derivative term, in u's units: 0 on a P or a PI.

```cpp
constexpr T d_term() const;
```

- `sample_time();`: Returns the sample period Ts [s]: 0 for a law with no fixed period.

```cpp
constexpr T sample_time() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar. |
| `Mode` | The terms the tick computes. |
| `Gains` | Where the gains live: in the object, every term held (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it, which hold the terms of their design. |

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

## References

- Åström & Hägglund, "Advanced PID Control" (2006), Sec. 3.3–4.4, §3.5 (anti-windup, bumpless transfer)
