# design::encoder_tracker

Designs an encoder tracker, which gives position and smoothed speed from absolute counts. Speed comes from a second-order tracking loop on the reading, the encoder PLL, critically damped at its natural frequency. Position is the last reading, extrapolated by the speed estimate between readings, or the loop's own estimate with `InterpolatePosition`. Deploy the result as `EncoderTracker tracker{res.as<float>()}` or `Law<kRes, float>`. Call `tracker.predict(dt)` each tick, with dt the time since the last tick, and `tracker.update(counts, dt)` on a reading, with dt the time since the last reading.

Header <damp/encoder/tracker.hpp>, Category Kalman filters and observers

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr auto kTracker = design::encoder_tracker({.natural_frequency = 1000.0}, kTs);
static constinit EncoderTracker tracker{kTracker.as<float>()}; // EncoderTracker<float>; a failed design does not compile
// each tick, dt after the last: tracker.predict(dt); on a reading, dt_read after the last: tracker.update(counts, dt_read);
```

## Description

- `design::encoder_tracker(spec, Ts, opts...);`: Designs an encoder PLL's gains from its natural frequency, and certifies the loop stable at the period between readings.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr EncoderTrackerResult<T> design::encoder_tracker(
    const EncoderTrackerSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

The gains are $k_p = 2\omega_n$ and $k_i = \omega_n^2$. The loop is type 2, so it has no lag at constant speed. The speed estimate is the shaft speed through $\omega_n^2 / (s + \omega_n)^2$, a delay of about $2 / \omega_n$. Run once per reading at `Ts`, the loop is stable while $\omega_n T_s < 2\sqrt{2} - 2 \approx 0.83$. A natural frequency of at most 0.5/Ts keeps it well damped.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `EncoderTrackerSpec<T>` | Tracking-loop natural frequency ωn [rad/s]. |
| `Ts` | `T` | Period between encoder readings [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::encoder_tracker

Two entries, the state the tracker starts from: its position in counts, then its speed in counts/s, which `reset()` with no argument returns to. Another number of entries does not compile.

Read more about InitialEstimate →

### More

- `InterpolatePosition`: Makes an encoder tracker's `position()` return the loop's sub-count estimate, in place of the last reading extrapolated by the speed.
Read more about InterpolatePosition →

## Output arguments

Design result (`EncoderTrackerResult`) holding kₚ, kᵢ, the starting state, and status.

| Member | Meaning |
| --- | --- |
| `gains` | Loop natural frequency ωn. |
| `kp` | Position correction gain 2·ωn [1/s]. |
| `ki` | Speed correction gain ωn² [1/s²]. |
| `Ts` | Period between readings, at which the loop is certified stable [s]. |
| `x0` | Initial state [position (counts), speed (counts/s)] from `InitialEstimate` (0 if omitted). |
| `interpolate_position` | True when `InterpolatePosition` was passed. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr EncoderTrackerResult<U> as() const;
```

The result runs as `EncoderTracker`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `natural_frequency` is not finite and positive, or an `InitialEstimate` entry is not finite. |
| `not_stabilizable` | The loop is unstable at this natural frequency, `ω_n·Ts ≥ 2√2 − 2`. |

## Algorithm

The tracker predicts, then updates, every Ts. With `x = ω_n·Ts`, the error in position and speed evolves by

$$
\begin{bmatrix} 1 - 2x & (1 - 2x) T_s \\ -x^2/T_s & 1 - x^2 \end{bmatrix},
$$

whose characteristic polynomial is $P(z) = z^2 - (2 - 2x - x^2) z + (1 - 2x)$. Jury's test gives three conditions: $P(1) = x^2 > 0$, which always holds, $|1 - 2x| < 1$, which holds for $0 < x < 1$, and $P(-1) = 4 - 4x - x^2 > 0$, which holds for $x < 2\sqrt{2} - 2$. The last is the tightest.

## References

- ODrive's encoder PLL (fw-v0.5.6): the same gains; it refuses Ts·kₚ ≥ 1.

## Examples

encoder_velocity

Encoder velocity — the nameplate and the tracker designs the firmware deploys (single source of truth)
