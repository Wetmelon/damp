# ExtremumSeekingController

Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model.

Header <damp/controllers/esc.hpp>, Category Nonlinear control

## Description

Each tick takes the objective measured at the last input, and returns the next input: the estimate û of the optimum plus a small sinusoidal dither.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kEsc = design::esc({.dither_amplitude = 0.05, .dither_omega = 251.0, .gain = 60.0}, kTs);
static constinit ExtremumSeekingController seek{kEsc.as<float>()};
float u = seek.input(); // the first input, û₀ at the dither's phase 0
// each tick:
u = seek.step(measure_objective(u));
// the extremum's input, without the dither:
const float u_opt = seek.optimum();
```

#### A bad measurement

`step(J, false)` ignores a measurement you flag as bad. û and the filters hold, and the dither keeps running.

#### Changing gains and limits

Read the gains, change them, and set them. They take effect at the next tick:

```cpp
auto g = seek.gains();
g.dither_amplitude = 0.01f; // a smaller ripple once converged
if (!seek.set_gains(g)) {
    // refused, and nothing changed: a field out of its range, or a dither under 8 samples a period
}
```

#### Handing over

While another source drives the plant (an operator, another law), call `track(u)` in place of `step(J)`. It takes no objective and no reference: û follows u inside the limits, and the gradient's filters restart, so no stale gradient moves û afterward. The dither holds its phase. The next `step` returns u plus the dither, and seeks from there.

#### A design that failed

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` holds û.

## Designs

| Design | What it does |
| --- | --- |
| `esc` | Designs an extremum-seeking controller, which drives an input û toward the extremum of an unknown input-to-objective map $J(u)$. |
| `esc_mppt` | Designs a maximum-power-point tracker (MPPT): `design::esc` with two defaults of its own. |

## Construction

- `ExtremumSeekingController();`: Constructs a law with no design: `valid()` is false and `step()` holds û at 0, until a design is assigned.

```cpp
constexpr ExtremumSeekingController();
```

- `ExtremumSeekingController(ESCResult<U> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr ExtremumSeekingController(const design::ESCResult<U>& result);
```

- `ExtremumSeekingController(ESCResult<T> result);`: Runs a design of `design::esc` or `design::esc_mppt`.

```cpp
constexpr ExtremumSeekingController(const design::ESCResult<T>& result);
```

A failed design, or a limit that is not a box, does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` holds û.

- `ExtremumSeekingController(o);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr ExtremumSeekingController(const ExtremumSeekingController<U, G>& o);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(objective, measurement_valid)` | One tick: takes the objective measured at the last input, returns the next input. |
| `track(u)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Moves û by what a stage after the law cut off the input. |
| `gains()``set_gains(g)` | The dither, the adaptation gain, and the filter corners (`design::ESCGains`); changes them at run time. |
| `set_gains(res)` | Installs another design of `design::esc` at the same sample period, and keeps û, the limits, and the memory. |
| `actuator_limits()``optimum_limits()` | The limits on the input applied and on û, as the design's options. |
| `set_limits(opts...)` | Changes the limits given, and keeps the other. |
| `input()``optimum()``gradient()` | The input to apply; û; the gradient estimate. |
| `last_command()``sample_time()` | The last input; the sample period. |
| `saturated()` | Whether the last input is at an end of its limits. |
| `valid()``reset()` | Whether the law runs; returns to û₀ with the filters cleared. |

- `step(objective, measurement_valid);`: Runs one tick on the measured objective and returns the next input to apply.

```cpp
constexpr T step(T objective, bool measurement_valid = true);
```

| Argument | Meaning |
| --- | --- |
| `objective` | The objective J, measured at the input applied last. |
| `measurement_valid` | False to ignore `objective`: û and the filters hold, and only the dither moves. |

Returns: The next input, inside the limits; û on a law that is not `valid()`.

- `track(u);`: Takes the place of `step(J)` while another source drives the plant at `u`.

```cpp
constexpr void track(T u);
```

û becomes `u`, inside the limits, and the gradient's filters restart: the high-pass starts from the next objective, and the low-pass from 0. The dither holds its phase. `u` is recorded as the last command.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that û does not integrate on behind a clamp after the law.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

û moves by what the clamp cut off, `u_sat − (u + u_ff)` with u the last command, then into the limits. An input applied as commanded changes nothing.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the input before the clamp. |

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr design::ESCGains<T> gains() const;
```

The high-pass corner is the one in use: a 0 in the spec reads as `dither_omega / 5`.

- `set_gains(g);`: Changes the gains, from the next tick on.

```cpp
constexpr bool set_gains(const design::ESCGains<T>& g);
```

û, the dither's phase, and the filters' memory stay, so û does not jump. The input does: the dither takes its new amplitude at once, a step of at most the change in amplitude. The low-pass settles from the gradient it had at the old amplitude to the new one. A high-pass corner of 0 selects `dither_omega / 5`, as in `design::esc`. The direction, the demodulation phase, and û₀ stay the design's.

Refused (false, nothing changed) for:

- a dither amplitude, a dither frequency, or a gain that is not finite and positive;

- a filter corner that is below 0 or not finite;

- a dither with fewer than 8 samples per period;

- a coefficient that overflows;

- on a `Law<kRes, T>::Tunable`, a low-pass corner other than 0 on a design without a low-pass, which `::Dense` takes.

A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design of `design::esc` or `design::esc_mppt`, in any scalar, from the next tick on: its gains, its direction, its demodulation phase, and the û₀ that `reset()` returns to.

```cpp
template<typename U>
constexpr bool set_gains(const design::ESCResult<U>& result);
```

The limits, û, the dither's phase, and the filters' memory stay, so û does not jump. A law that is not `valid()`, such as one default-constructed, starts as one built from the design, with its limits and its sample period.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one at another sample period, or gains `set_gains(g)` refuses.

- `actuator_limits();`: Returns the limits on the input applied in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ActuatorLimits<1, T> actuator_limits() const;
```

- `optimum_limits();`: Returns the limits on the estimate û of the optimum in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::OptimumLimits<1, T> optimum_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, from the next tick on, and keeps the others.

```cpp
template<typename... Opts>
    requires(kLimitsHeld && sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes the options that the design takes, `ActuatorLimits` and `OptimumLimits`: one or both, in any order. û moves inside them at once. An end left out is unbounded. To move one end, change it on what the getter returns: `auto lim = esc.optimum_limits(); lim.upper = 16.0f;`. Refused as a whole (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to change. |

- `input();`: Returns the input to apply, û plus the dither at its present phase.

```cpp
constexpr T input() const;
```

It is clamped into `actuator_limits()`. Near a bound the clamp cuts one side of the dither, which puts a small bias on the gradient. Limits on û inside the actuator's by the dither's amplitude (`optimum_limits()`) keep the dither whole.

- `optimum();`: Returns the estimate û of the optimum, the input at the extremum, without the dither.

```cpp
constexpr T optimum() const;
```

- `gradient();`: Returns the gradient estimate the last `step` integrated, after the low-pass.

```cpp
constexpr T gradient() const;
```

- `last_command();`: Returns the input of the last `step()`, or the one the last `track()` recorded. Before the first `step` it is `input()`.

```cpp
constexpr T last_command() const;
```

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

- `saturated();`: Returns whether the last input is at an end of `actuator_limits()`: the dither is cut there, so the gradient reads low. After a `track` it says so of the input tracked.

```cpp
constexpr bool saturated() const;
```

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then holds û. `set_gains(g)` alone does not make it valid, since the sample period comes from a design; `set_gains(res)` does.

- `reset();`: Returns û to û₀, inside the limits in force, and clears the dither's phase and the filters.

```cpp
constexpr void reset();
```

## Returned types

### `ESCGains`

Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time.

The high-pass corner is the one in force: `design::esc` resolves a spec's 0 to `dither_omega`/5, and `set_gains` does the same.

| Field | Type | Meaning |
| --- | --- | --- |
| `dither_amplitude` | `T` | a, the dither's amplitude in input units (> 0). |
| `dither_omega` | `T` | [rad/s] ω, the dither's frequency (> 0, at least 8 samples per period: ω·Ts ≤ π/4). |
| `gain` | `T` | k, the adaptation (integrator) gain (> 0). |
| `highpass_omega` | `T` | [rad/s] The high-pass corner, normally below the dither (≥ 0; 0 = `dither_omega`/5). |
| `lowpass_omega` | `T` | [rad/s] The gradient low-pass corner (≥ 0; 0 = no low-pass). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
