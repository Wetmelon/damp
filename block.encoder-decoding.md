# Encoder decoding

Decodes the A and B channels of an incremental encoder into a position, and takes the difference of two counter readings across a wrap. Decodes the sine and cosine channels of a resolver, a sin/cos encoder, or a linear scale into a position. Unwraps the readings of a single-turn or single-period absolute sensor into an exact position over any number of periods. Rejects bad encoder readings before they reach an `EncoderTracker`. Represents the position of a rotary or linear axis as an exact count with its own scale.

Header <damp/encoder/quadrature.hpp>, Header <damp/encoder/sincos.hpp>, Header <damp/encoder/unwrap.hpp>, Header <damp/encoder/gate.hpp>, Header <damp/encoder/axis_position.hpp>, Category Embedded toolbox

## Overview

These blocks turn an encoder's signals into a position, exact over any number of turns. Which one for which sensor:

- an incremental (A/B) encoder on a hardware timer in encoder mode: read the timer each tick, and `wrapped_delta` gives the counts moved across the timer's wrap; on two GPIO pins: `QuadratureDecoder`;

- a resolver, a sin/cos encoder, or a sin/cos scale: `decode_sincos` for the phase in the period, then `combine_quadrature` with a hardware counter for the period, or a `PhaseUnwrapper` without one;

- a single-turn absolute encoder (a magnetic or an SPI one): `PhaseUnwrapper` counts the turns;

- readings that can be bad (a failed CRC, a glitch): `EncoderGate` drops them before they reach a tracker;

- a position with its scale, in turns, metres, or commutation angle: `AxisPosition`.

The result is a measurement. `EncoderTracker` turns it into a smooth position and a speed between readings. Every block is `constexpr` and allocation-free.

#### Example

```cpp
// A 2000-line encoder on a 16-bit hardware timer, 8000 counts a turn, read every tick
constexpr double                kTs = 1e-4; // [s]
static constinit EncoderTracker tracker{design::encoder_tracker({.bandwidth = 500.0}, kTs).as<float>()};
uint16_t                        last_count = 0;
int64_t                         counts = 0;

float speed_rpm(uint16_t timer_count) { // each tick
    counts += wrapped_delta(last_count, timer_count); // right across the timer's wrap
    last_count = timer_count;
    tracker.predict(static_cast<float>(kTs));
    tracker.update(SplitReal<float>{counts, 0.0f}, static_cast<float>(kTs));
    return tracker.velocity() * 60.0f / 8000.0f; // counts/s → rpm
}
```

Resolvers, analog (1 Vpp) sin/cos encoders, and sin/cos linear scales all deliver two quadrature channels $(\sin\phi,\ \cos\phi)$ whose phase $\phi$ is the position within one signal period (one turn of a 1-speed resolver, one line of an encoder, one pitch of a scale). Decoding takes two steps:

- the fine phase: `decode_sincos` trims the channels and takes $\operatorname{atan2}$, which gives the fraction of a period and the signal's amplitude, to detect a lost signal. It keeps no state.

- the period count, which period the axis is in, kept exact as a `SplitReal`. `combine_quadrature` merges a hardware quadrature counter (the comparator square waves on a timer, 4 counts per period) with the fine phase, at any speed: the usual choice for an encoder or a scale of many periods. A `PhaseUnwrapper` counts periods from successive phases alone, while the axis moves less than half a period between samples: right for a resolver, with one period per turn, and wrong for a 2048-line encoder at speed.

The result is a measurement. Pass it to an `EncoderTracker`, or a Kalman filter, for a smooth angle and speed between samples.

#### Example

```cpp
// A 1-speed resolver, its carrier demodulated into two ADC readings, counted in turns
constexpr SinCosCalibration<float> kTrim{.sin_gain = 1.02f, .sin_offset = 0.01f};
PhaseUnwrapper<float>              turns;
bool                               signal_lost = false;

SplitReal<float> resolver_turns(float adc_sin, float adc_cos) { // each tick
    const auto s = decode_sincos(adc_sin, adc_cos, kTrim);
    signal_lost = s.amplitude < 0.5f; // about 1 on a good signal
    return signal_lost ? turns.position() : turns.update(s.frac);
}
```

A resolver's excitation carrier is demodulated before this header, by synchronous rectification or by sampling at the carrier's peak, as a resolver-to-digital converter's front end does. Sin/cos encoders and scales are at baseband already.

An absolute angle sensor (magnetic encoder, resolver, sin/cos) reports a value that wraps every period, and the difference of two readings across the wrap is a full-scale jump. `PhaseUnwrapper` folds each per-sample change onto the shortest arc and keeps the result as a `SplitReal`, so it stays exact however many periods accumulate. Feed it the phase as a fraction of a period: divide radians by 2π, a raw single-turn count by the counts per turn, or give an n-bit count as a `TurnPhase`.

`EncoderTracker` is the core algorithm and assumes good readings. `EncoderGate` decides which readings are good: it drops readings the interface flags as bad (CRC, frame error) or that are not finite, drops jumps further from the prediction than the axis can move, raises a stale fault when no reading has been accepted for too long, and re-locks onto a new position once it has held for a few consecutive readings. A dropped reading never reaches the tracker.

## QuadratureDecoder

Decodes the A and B channels of an incremental encoder into a signed position, in software.

Call `update` with the levels of A and B at every sample, often enough that at most one of them changes between two samples. B leading A (AB: 00, 01, 11, 10) counts up, and A leading B counts down. Swap the two arguments to reverse the direction. A transition where both channels change is a missed sample, and is ignored.

The position is an `int32_t` and wraps modulo 2³², without signed overflow. Take its rate with `wrapped_delta`, or the position and speed of a shaft with `EncoderTracker`. The count is exact, so `update` returns the position and there is no `last_status()`.

In mode X1 a forward step counts on the rising edge of A and a reverse step on its falling edge. These are the same physical edge, so a shaft that dithers across it accumulates no counts.

```cpp
QuadratureDecoder dec{QuadMode::X4};
// each sample:
dec.update(a_pin, b_pin);
int32_t pos = dec.position();
```

- `QuadratureDecoder();`: Constructs a decoder in mode X4, at position 0.

```cpp
constexpr QuadratureDecoder();
```

- `QuadratureDecoder(mode);`: Constructs a decoder in the given mode, at position 0.

```cpp
constexpr QuadratureDecoder(QuadMode mode);
```

- `update(a, b);`: Takes one sample of the A and B channels and returns the new position.

```cpp
constexpr int32_t update(bool a, bool b);
```

The first sample after construction or `reset()` counts nothing: it gives the levels that the next one is compared with.

- `index(z);`: Sets the position to 0 when the index (zero) mark `z` is true.

```cpp
constexpr void index(bool z);
```

- `position();`: Returns the position, in counts of the mode.

```cpp
constexpr int32_t position() const;
```

- `reset();`: Sets the position to 0 and forgets the levels of A and B: the next sample counts nothing.

```cpp
constexpr void reset();
```

## SinCosCalibration

Holds the gain and offset trims of a sine and cosine channel pair.

Each channel has its DC offset subtracted and is then scaled by its gain, so that the trimmed pair traces a unit circle. Fit them once on a slow move over a full period: the offsets to the midpoints of the channels, and the gains to the reciprocals of their amplitudes.

| Field | Type | Meaning |
| --- | --- | --- |
| `sin_gain` | `T` | Gain of the sine channel, the reciprocal of its amplitude (default 1). |
| `cos_gain` | `T` | Gain of the cosine channel, the reciprocal of its amplitude (default 1). |
| `sin_offset` | `T` | DC offset of the sine channel, subtracted before the gain (default 0). |
| `cos_offset` | `T` | DC offset of the cosine channel, subtracted before the gain (default 0). |

## SinCosSample

Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude.

| Field | Type | Meaning |
| --- | --- | --- |
| `frac` | `T` | Phase within the current period [periods], from −0.5 to below 0.5. |
| `amplitude` | `T` | Amplitude √(sin² + cos²) of the trimmed channels: about 1 on a good signal, near 0 when the signal is lost. |

## PhaseUnwrapper

Counts whole periods from successive phase readings, without a hardware counter.

Each `update` takes the shortest step from the previous phase and adds it to the position, which is a `SplitReal`, exact over any number of periods. The count is right only while the axis moves less than half a period between samples. Use it for a resolver or a single-turn encoder, whose period is a whole turn, and `combine_quadrature` for an encoder or a scale with many periods.

The phase is a fraction of a period: divide an angle in radians by 2π, or a single-turn count by the counts per turn, or give an n-bit count as a `TurnPhase`. Every reading is taken as it is, and there is no `last_status()`. Check the readings first (`EncoderGate`): a bad one can be counted as a turn.

```cpp
PhaseUnwrapper<float> unwrap{};
// each reading of an encoder of kCountsPerTurn counts:
const SplitReal<float> turns = unwrap.update(static_cast<float>(raw) / kCountsPerTurn);
```

- `PhaseUnwrapper();`: Constructs an unwrapper at position 0.

```cpp
constexpr PhaseUnwrapper();
```

- `PhaseUnwrapper(start);`: Constructs an unwrapper at a known absolute position, such as one after homing.

```cpp
constexpr PhaseUnwrapper(SplitReal<T> start);
```

- `update(frac);`: Advances by the shortest step to the phase `frac` [periods] and returns the position.

```cpp
constexpr SplitReal<T> update(T frac);
```

Any representative of the phase gives the same position, to rounding: 0.75 is the phase −0.25. A phase that is not finite holds the position.

- `update(phase);`: Advances by the shortest step to the angle `phase` and returns the position.

```cpp
constexpr SplitReal<T> update(TurnPhase<T> phase);
```

The reading of an n-bit encoder is `TurnPhase<T>::from_count(raw << (32 - n))`.

- `position();`: Returns the position, in periods.

```cpp
constexpr SplitReal<T> position() const;
```

- `reset();`: Sets the position to 0.

```cpp
constexpr void reset();
```

- `reset(start);`: Sets the position to `start`: false, with nothing changed, for one that is not finite.

```cpp
constexpr bool reset(SplitReal<T> start);
```

## EncoderGateSpec

Sets how far a reading may be from the prediction, and when an `EncoderGate` reports a fault or locks onto a new position.

Positions are in counts, as the tracker's.

| Field | Type | Meaning |
| --- | --- | --- |
| `tolerance` | `T` | Sets the deviation from the prediction that is always allowed [counts]: quantization, noise, and the error of the velocity estimate over a reading interval. A value that is not positive (0 is the default) or not finite turns the jump check off. |
| `max_accel` | `T` | Sets the largest acceleration of the axis [counts/s²]. The window widens by ½·a·t² with the time t since the last accepted reading, so it opens across dropped readings. A value that is not positive (0 is the default) or not finite does not widen it. |
| `stale_time` | `T` | Sets the longest time without an accepted reading [s] (default 0.01). Past it the gate raises the stale fault and unlocks. A value that is not positive or not finite turns the fault off. |
| `resync_count` | `uint16_t` | Sets how many readings in a row, each consistent with the last, confirm a new position (default 4): at start-up, after a jump that persists, and after the stale fault. 1 takes the first reading. |

- `as<U>();`: Converts the spec to scalar type U.

```cpp
template<typename U>
constexpr EncoderGateSpec<U> as() const;
```

## EncoderGate

Checks encoder readings before they reach the tracker, and drops the bad ones.

Call `update(tracker, reading, dt, valid)` once per expected reading, with `dt` the time since the previous call. Pass `valid = false` when the frame failed its CRC or did not arrive, so that the time still counts towards the stale fault. Each reading is compared with the prediction $\hat p = p_{last} + \omega t$ from the last accepted reading, with $t$ the time since it and $\omega$ the tracker's velocity estimate:

$$
|p - \hat p| \le \text{tolerance} + \tfrac12\,a_{max}\,t^2 .
$$

- Accepted: the reading is inside the window, and updates the tracker.

- Invalid or Jump: the reading is dropped. A jump starts or extends a candidate track, a run of readings that agree with each other under the same window and velocity.

- Resync: a candidate track reached `EncoderGateSpec::resync_count` readings, so the position did move (a slipped count, or an encoder set to a new zero). The tracker restarts at the reading with its velocity kept.

The gate starts unlocked and locks with a Resync, so the first readings are confirmed too, and report Jump until then. When no reading has been accepted for `EncoderGateSpec::stale_time`, `stale()` is true and the gate unlocks. The fault clears at the next Resync.

Put the gate before anything that keeps a state: a `PhaseUnwrapper` would count a bad reading as a turn. For a single-turn sensor, first place the reading on the turn nearest the prediction.

```cpp
EncoderGate<float> gate{{.tolerance = 4.0F, .max_accel = 2e9F, .stale_time = 1e-3F}};
// each encoder frame:
gate.update(tracker, SplitReal<float>{count, 0.0F}, dt, crc_ok);
if (gate.stale()) { fault(); }
```

- `EncoderGate();`: Constructs a gate with the default spec, whose jump check is off.

```cpp
constexpr EncoderGate();
```

- `EncoderGate(spec);`: Constructs an unlocked gate from its spec.

```cpp
constexpr EncoderGate(const EncoderGateSpec<T>& spec);
```

- `check(reading, velocity, dt, valid);`: Judges a reading against a velocity estimate you give, without a tracker.

```cpp
constexpr EncoderVerdict check(const SplitReal<T>& reading, T velocity, T dt, bool valid = true);
```

Use it with an estimator other than `EncoderTracker`. On Accepted, pass the reading to the estimator with `interval()` as its dt. On Resync, restart the estimator at the reading and keep its velocity, since an offset in position leaves the velocity as it was.

| Argument | Meaning |
| --- | --- |
| `reading` | Absolute position [counts]. |
| `velocity` | Velocity estimate the prediction uses [counts/s]. One that is not finite is taken as 0. |
| `dt` | Time since the previous call [s]. One that is negative or not finite is taken as 0. |
| `valid` | False when the interface flags the frame as bad (CRC, timeout). |

Returns: The verdict on the reading.

- `update(tracker, reading, dt, valid);`: Judges a reading against the tracker's velocity and passes it to the tracker when it is good.

```cpp
constexpr EncoderVerdict update(EncoderTracker<T>& tracker,
                                const SplitReal<T>& reading,
                                T dt,
                                bool valid = true);
```

An accepted reading updates the tracker, a Resync restarts it at the reading with its velocity, and a dropped reading does not reach it. Call the tracker's `predict` yourself.

| Argument | Meaning |
| --- | --- |
| `tracker` | Tracker that takes the readings. |
| `reading` | Absolute position [counts]. |
| `dt` | Time since the previous call [s]. |
| `valid` | False when the interface flags the frame as bad (CRC, timeout). |

Returns: The verdict on the reading, as `check` gives it.

- `locked();`: Returns true when a position is confirmed and readings are being accepted.

```cpp
constexpr bool locked() const;
```

- `stale();`: Returns the stale fault: no reading was accepted for `stale_time`. It clears at the next Resync.

```cpp
constexpr bool stale() const;
```

- `interval();`: Returns the time between the last two accepted readings [s], which is the tracker's dt, or 0 after a Resync.

```cpp
constexpr T interval() const;
```

- `last();`: Returns the last accepted reading [counts].

```cpp
constexpr const SplitReal<T>& last() const;
```

- `reset();`: Forgets the position and the fault; the gate is unlocked, and the next readings must confirm a position.

```cpp
constexpr void reset();
```

## AxisPosition

Holds the position of a rotary or linear axis as an exact count together with its scale.

The count is exact, an integer count plus a fractional one (a `SplitReal`). The scale is a period: `counts_per_period` counts make one period, and one period is `period_length` in the axis's units. The same type covers every axis:

| Axis | Period | counts_per_period | period_length |
| --- | --- | --- | --- |
| motor shaft, in turns | a turn | 2²³ | 1 |
| the same shaft as belt travel | a turn | 2²³ | 0.040 (m, the pulley lead) |
| glass scale, 50 nm counts | a count | 1 | 50e-9 (m) |
| glass scale by grating line | a 20 µm line | 400 | 20e-6 (m) |
| linear motor | a pole pitch | counts per pitch | the pitch (m) |

Every other quantity is computed on the call: `phase()`, where in the period the axis is, such as the commutation angle; `periods()`, the whole periods and the rest; and `distance_to()`, an exact displacement in the axis's units. The scale travels with the value, so the code that reads it needs no encoder configuration of its own.

The position is in counts because a float holds 24 significant bits. An encoder of 40M counts per turn needs 25.3 bits for a turn, so a float position in turns cannot resolve every count near half a turn, and a tracker that adds corrections below a count there loses them to rounding. In counts, the float part never exceeds half a count. Differences stay exact, and a single absolute number (`value()`) cannot.

| Field | Type | Meaning |
| --- | --- | --- |
| `counts` | `SplitReal<T>` | Exact position [counts]. |
| `counts_per_period` | `int64_t` | Counts in one period, > 0 (default 1). |
| `period_length` | `T` | Length of one period in the axis's units, such as 1 turn or 0.04 m of belt (default 1). |

- `phase();`: Returns where in the period the axis is, as a fraction from −0.5 to below 0.5.

```cpp
constexpr T phase() const;
```

On a rotary or linear motor it is the commutation angle. Whole periods are removed exactly, in integers, before the conversion to T.

- `periods();`: Returns the position in periods, with the whole periods exact.

```cpp
constexpr SplitReal<T> periods() const;
```

These are the turns of a rotary axis, which make a `MultiTurn`: `MultiTurn{axis.periods()}`. The result is 0 when `counts_per_period` is not positive.

- `distance_to(target);`: Returns the displacement from here to `target`, in the axis's units.

```cpp
constexpr T distance_to(const SplitReal<T>& target) const;
```

The difference is taken exactly in counts, then scaled.

| Argument | Meaning |
| --- | --- |
| `target` | Position to measure to [counts]. |

- `distance_to(target, wrap_counts);`: Returns the shortest displacement from here to `target` on a circular axis, in the axis's units.

```cpp
constexpr T distance_to(const SplitReal<T>& target, int64_t wrap_counts) const;
```

Whole wraps are removed exactly, in integers.

| Argument | Meaning |
| --- | --- |
| `target` | Position to measure to [counts]. |
| `wrap_counts` | Counts in one wrap of the axis, > 0. |

Returns: The displacement, from −½ to below ½ of a wrap.

- `value();`: Returns the position as one number in the axis's units.

```cpp
constexpr T value() const;
```

It rounds far from zero: a float holds about 7 significant digits. Use `distance_to()` for a difference.

## QuadMode

Selects how many edges of the A and B channels a decoder counts per cycle.

| Value | Meaning |
| --- | --- |
| `X1` | One count per cycle, on one edge of A. |
| `X2` | Two counts per cycle, on both edges of A. |
| `X4` | Four counts per cycle, on every edge of A and B (full resolution). |

## EncoderVerdict

Says what an `EncoderGate` did with a reading.

| Value | Meaning |
| --- | --- |
| `Accepted` | The reading agrees with the prediction. Pass it to the tracker. |
| `Invalid` | The interface flagged the reading (CRC, frame), or it is not finite. Drop it. |
| `Jump` | The reading is further from the prediction than the axis can move. Drop it. |
| `Resync` | A new position has held for `resync_count` readings. Restart the tracker there. |

## Functions

- `wrapped_delta(prev, curr);`: Computes the signed difference between two readings of an unsigned counter, correct when the counter wraps between them.

```cpp
template<typename U>
constexpr damp::make_signed_t<U> wrapped_delta(U prev, U curr);
```

`curr − prev` is taken in modular (unsigned) arithmetic and read as signed, so a counter that rolls over gives the small signed difference and no jump. It is right while the true motion between the two readings is less than half the counter's range.

| Argument | Meaning |
| --- | --- |
| `prev` | Previous reading. |
| `curr` | Current reading. |

Returns: The change from the previous reading to the current one, in the signed type of the same width.

- `decode_sincos(sin_raw, cos_raw, cal);`: Decodes a sine and cosine pair into its phase and its amplitude.

```cpp
template<typename T>
constexpr SinCosSample<T> decode_sincos(T sin_raw, T cos_raw, const SinCosCalibration<T>& cal = {});
```

The phase is the position within one signal period: one turn of a 1-speed resolver, one line of an encoder, or one pitch of a scale. Check the amplitude for a lost signal. For the period the axis is in, pass the phase to `combine_quadrature` with a hardware counter, or to `PhaseUnwrapper` without one. The carrier of a resolver is demodulated before this function, for example by sampling at the carrier's peak.

```cpp
// A sin/cos encoder whose zero crossings clock a hardware counter, 4 counts a period, at 10 kHz
constexpr double                   kTs = 1e-4; // [s]
constexpr SinCosCalibration<float> kTrim{.cos_gain = 0.98f};
static constinit EncoderTracker    tracker{design::encoder_tracker({.bandwidth = 500.0}, kTs).as<float>()};

float speed(float adc_sin, float adc_cos, int64_t timer_count) { // each tick, in periods a second
    const auto s = decode_sincos(adc_sin, adc_cos, kTrim);        // the phase in the period
    const auto pos = combine_quadrature(timer_count, s.frac);     // the absolute position, in periods
    tracker.predict(static_cast<float>(kTs));
    tracker.update(pos, static_cast<float>(kTs));
    return tracker.velocity();
}
```

| Argument | Meaning |
| --- | --- |
| `sin_raw` | Reading of the sine channel. |
| `cos_raw` | Reading of the cosine channel. |
| `cal` | Gain and offset trims of the channels (none by default). |

Returns: The phase atan2(sin, cos) / 2π of the trimmed channels [periods], from −0.5 to below 0.5, and their amplitude.

- `combine_quadrature(quarter_count, frac);`: Combines a quadrature counter with the phase inside the period into an absolute position.

```cpp
template<typename T>
constexpr SplitReal<T> combine_quadrature(int64_t quarter_count, T frac);
```

The comparator square waves of the sine and cosine channels clock a quadrature counter, four counts per period, at any speed. The counter resolves a quarter of a period, and the phase does not say which period it is in. Rounding $\lfloor q/4 \rfloor + (q \bmod 4)/4 + 1/8 - \phi$ to an integer gives the period, and the phase gives the position inside it. The 1/8 is the mean lag of q/4 behind the position. The rounding absorbs comparator edges that switch early or late relative to the ADC sample, up to ±3/8 of a period.

Zero the counter so that a count q means a position of about q/4 periods, at a phase of 0. Reset it on the index pulse or at commissioning.

| Argument | Meaning |
| --- | --- |
| `quarter_count` | Value of the quadrature counter, 4 counts per period, sign-extended. |
| `frac` | Phase from `decode_sincos` [periods], from −0.5 to below 0.5. |

Returns: The absolute position, in periods.

## References

- Analog Devices AN-263 / the AD2S resolver-to-digital converter tracking loop.
- "Interfaces of HEIDENHAIN Encoders" (Heidenhain): the 1 Vpp sine and cosine signals, and their interpolation

## See also

- `EncoderTracker`, `TurnPhase`
- `wrapped_delta`, which takes the difference of two integer counts.
