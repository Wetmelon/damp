# RepetitiveController

Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error.

Header <damp/controllers/repetitive.hpp>, Category Single-loop control

## Description

It keeps one period of the error in a buffer. `step(e)` returns the correction to add to the base controller's command.

```cpp
constexpr double kTs = 1e-4;
static constexpr auto kRep = design::repetitive({.frequency = 50.0}, kTs); // at 10 kHz: N = 200
static constinit Law<kRep, float> rep;
// each tick, beside base, the loop's own law (a PI, a PR):
const float base_u = base.step(r, y);
const float u = clamp(base_u + rep.step(r - y), lo, hi);
rep.back_calculate(u, base_u); // what the plant received, and the base's command
```

#### The buffer

`MaxPeriod` is the size of the buffer. It has to hold the design's period N and the half-width of its robustness filter. `Law<kRes, T>` of a `constexpr` design sizes it, from its period or from the `MaxPeriod` its design call names where that is larger. The `::Dense` of a design made at start-up has the `MaxPeriod` its design call names. A constructor does not deduce it: name it, or take the `Law`'s. Beside the buffer, each sample costs one byte, which records how a clamp cut its command.

#### Changing gains and frequency

Read them, change them, and set them. They take effect at the next tick, and the buffer keeps what it learned. `set_frequency(f)` moves the period to a fundamental that drifts, a PLL's estimate of the grid's, in whole samples; a longer period needs a buffer that holds it:

```cpp
static constexpr auto kRep = design::repetitive<220>({.frequency = 50.0}, kTs, design::BinomialFilter{});
static constinit Law<kRep, float>::Tunable rep; // room for 45 Hz and up at 10 kHz
if (!rep.set_frequency(pll.frequency())) { } // in Hz: refused past the buffer, nothing changed
```

#### Clamping

It has no limits of its own, since it is clamped with the command it adds to. Report that clamp with `back_calculate(u_sat, u_ff)`, where `u_ff` is the base controller's command. The buffer then does not learn from a sample the actuator could not follow.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, e)` in place of `step(e)`. The buffer keeps what it learned and its place in the period.

#### A design that failed

A failed design, or one that does not fit in `MaxPeriod`, does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `repetitive` | Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all its harmonics with one delay loop. |

## Construction

- `RepetitiveController();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr RepetitiveController();
```

- `RepetitiveController(RepetitiveResult<U, M, P> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U, size_t M, size_t P>
    requires(!damp::is_same_v<U, T>)
constexpr RepetitiveController(const design::RepetitiveResult<U, M, P>& result);
```

- `RepetitiveController(RepetitiveResult<T, M, P> result);`: Runs a design of `design::repetitive` whose period and filter fit the buffer and whose filter's half-width fits `MaxQHalf`.

```cpp
template<size_t M, size_t P>
constexpr RepetitiveController(const design::RepetitiveResult<T, M, P>& result);
```

Any `MaxPeriod` the design named is accepted, and any largest half-width its `BinomialFilter` named. A failed design, or one that does not fit, does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

- `RepetitiveController(other);`: Copies a controller, with what it has learned, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr RepetitiveController(const RepetitiveController<MaxPeriod, U, MaxQHalf, G>& other);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(e)` | One tick on the error e = r − y: the correction. |
| `track(u, e)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, `u_ff` the base controller's command. |
| `gains()``set_gains(g)` | The period, the learning gain, the filter's taps, and the lead (`design::RepetitiveGains`); changes them at run time. |
| `set_gains(res)` | Installs another design that fits the buffer, at the same sample period, and keeps what was learned. |
| `set_frequency(f)` | Moves the period to the fundamental f [Hz]. |
| `last_command()``sample_time()` | The last correction; the sample period. |
| `valid()``reset()` | Whether it runs a design; clears what was learned. |

- `step(e);`: Runs one tick on the tracking error and returns the correction to add to the base controller's command.

```cpp
constexpr T step(T e);
```

| Argument | Meaning |
| --- | --- |
| `e` | The error, r − y. |

Returns: The correction; 0 on a controller that is not `valid()`.

- `track(u, e);`: Takes the place of `step(e)` while another source drives the plant, and keeps what was learned in phase.

```cpp
constexpr void track(T u, T e);
```

The buffer moves on by one sample and does not learn `e`, since the correction is not acting on the plant. The first `step` after it returns the correction for its point of the period. `u` is recorded as the last command, so a `back_calculate` of it finds no clamp.

| Argument | Meaning |
| --- | --- |
| `u` | The correction applied, 0 for none. |
| `e` | The error, which is not learned. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that the buffer does not learn from a clamp.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The error of a tick answers the command sent `m` ticks before it, where `m` is the phase lead, set to the plant's delay. Where a clamp cut that command off, and the error would push the next period's command further past the limit, the sample is stored without the error. An error that pulls the command back from the limit is learned as usual. Without this call, and with `Q = 1`, the buffer grows for as long as the clamp lasts.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to this correction before the clamp: the base controller's command. |

- `gains();`: Returns the gains in force: the period, the learning gain, the filter's taps, and the phase lead.

```cpp
constexpr auto& gains() const;
```

- `set_gains(g);`: Changes the gains, from the next tick on, and keeps what was learned.

```cpp
constexpr bool set_gains(const design::RepetitiveGains<T, MaxQHalf>& g);
```

The buffer holds the last `MaxPeriod` samples, so a new period reads the memory one period back as it is. Refused (false, nothing changed) for gains that do not run (`RepetitiveGains::valid()`), a period and filter longer than the buffer, or a law that runs no design. A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design of `design::repetitive`, in any scalar, from the next tick on, and keeps what was learned.

```cpp
template<typename U, size_t M, size_t P>
constexpr bool set_gains(const design::RepetitiveResult<U, M, P>& result);
```

Its period and filter have to fit this buffer, whatever `MaxPeriod` and largest half-width the design named. The buffer holds the last `MaxPeriod` samples, so a new period reads the memory one period back as it is. A controller that is not `valid()`, such as one default-constructed, starts on the design.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one at another sample period, or one that does not fit the buffer.

- `set_frequency(frequency);`: Moves the period to the fundamental `frequency` [Hz], for a grid frequency that drifts.

```cpp
constexpr bool set_frequency(scalar frequency);
```

The period is N = round(1/(f·Ts)), and the gain, the filter, and the lead in samples stay. The internal model moves in whole samples: a drift of less than half a sample changes nothing. It is `set_gains` with the period alone changed, and refused as it is, also for a `frequency` that is not finite and positive. A longer period needs a buffer to hold it: name one, `design::repetitive<MaxPeriod>(spec, kTs)`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `frequency` | The new fundamental [Hz], such as a PLL's `frequency()`. |

Returns: Whether the period moved to it.

- `last_command();`: Returns the correction of the last `step()`, or the one the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `sample_time();`: Returns the sample period the design was made at [s].

```cpp
constexpr scalar sample_time() const;
```

- `reset();`: Clears what was learned, and keeps the gains.

```cpp
constexpr void reset();
```

- `valid();`: Returns whether the controller runs a design.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a failed design or one that does not fit the buffer: `step()` then returns 0.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxPeriod` | Size of the buffer [samples]: at least N plus the filter's half-width. |
| `T` | Scalar type (default: float). |
| `MaxQHalf` | Largest half-width of the zero-phase FIR robustness filter (0: a scalar Q). |
| `Gains` | Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
