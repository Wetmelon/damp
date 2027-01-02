# EncoderTracker

Tracks an encoder's position and smoothed velocity from absolute counts.

Header <damp/encoder/tracker.hpp>, Category Kalman filters and observers

## Description

Call `predict(dt)` every control tick, and `update(counts, dt)` when a reading arrives, with `dt` the time since the previous reading. `position()` and `velocity()` read the estimate at any time.

The position is the last reading, extrapolated by the velocity estimate between readings, $\theta = \theta_{meas} + \omega\,t_{since}$. The velocity comes from a second-order tracking loop (the encoder PLL) on the reading, critically damped at the design's $\omega_n$. Choose $\omega_n$ above the bandwidth of the speed loop by the usual cascade ratio, and at most 0.5/Ts, which leaves room for a late reading.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, kTs);
static constinit EncoderTracker tracker{kTracker.as<float>()};
// each control tick, dt after the last one:
tracker.predict(dt);
// on a reading, dt_reading after the last one:
tracker.update(counts, dt_reading);
const float velocity = tracker.velocity(); // counts/s
```

Readings are absolute counts in a `SplitReal`, which keeps a resolution below one count at any travel. Unwrap a single-turn reading first (`PhaseUnwrapper`), check it (`EncoderGate`), and convert the position to the axis's units afterwards (`AxisPosition`). A quadrature count n means that the shaft is between n and n + 1, so the position has a constant offset of −½ count. A calibration taken through the same tracker (encoder offset, homing) absorbs it.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false, every `predict` and `update` is refused, and the state stays as it is.

## Designs

| Design | What it does |
| --- | --- |
| `encoder_tracker` | Designs an encoder tracker, which gives position and smoothed velocity from absolute counts. |

## Construction

- `EncoderTracker();`: Constructs a tracker with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr EncoderTracker();
```

- `EncoderTracker(EncoderTrackerResult<U> result);`: Constructs the tracker from a design in another scalar.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr EncoderTracker(const design::EncoderTrackerResult<U>& result);
```

- `EncoderTracker(EncoderTrackerResult<T> result);`: Constructs the tracker from its design, at the design's `InitialEstimate`.

```cpp
constexpr EncoderTracker(const design::EncoderTrackerResult<T>& result);
```

## Object functions

- `predict(dt);`: Advances the estimate by `dt` [s] without a reading; run it every control tick.

```cpp
constexpr void predict(T dt);
```

It is refused, with nothing changed, on a tracker that is not `valid()` and for a `dt` that is negative or not finite. `last_status()` then says so until the next update.

- `update(pos_meas, dt);`: Takes an absolute reading and corrects the position and the velocity with it.

```cpp
constexpr void update(const SplitReal<T>& pos_meas, T dt);
```

It is refused, with nothing changed, on a tracker that is not `valid()`, for a reading that is not finite, and for a `dt` that is negative or not finite. `last_status()` says which happened. With a `dt` of 0 the reading is kept as the last one, and the loop is not corrected.

| Argument | Meaning |
| --- | --- |
| `pos_meas` | The reading [counts]. |
| `dt` | Time since the previous reading [s]. |

- `position();`: Returns the position [counts]: the last reading extrapolated by the velocity since it was taken, or the loop's own estimate with `InterpolatePosition`.

```cpp
constexpr SplitReal<T> position() const;
```

- `velocity();`: Returns the smoothed velocity [counts/s].

```cpp
constexpr T velocity() const;
```

- `reset();`: Restarts the tracker from the design's `InitialEstimate`, or from 0 where it gave none.

```cpp
constexpr void reset();
```

- `reset(x0);`: Restarts the tracker from a position [counts] and a velocity [counts/s].

```cpp
constexpr bool reset(const ColVec<2, T>& x0);
```

| Argument | Meaning |
| --- | --- |
| `x0` | The position, then the velocity. |

Returns: True when the tracker restarted. False, with nothing changed, for an entry that is not finite.

- `reset(pos, velocity);`: Restarts the tracker from an exact position, such as one after homing, and a velocity.

```cpp
constexpr bool reset(const SplitReal<T>& pos, T velocity);
```

| Argument | Meaning |
| --- | --- |
| `pos` | The position [counts]. |
| `velocity` | The velocity [counts/s]. |

Returns: True when the tracker restarted. False, with nothing changed, for a value that is not finite.

- `valid();`: Returns true when the tracker was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last update took its reading (`ok`) or refused it (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
```

A `predict` that refuses its dt sets `refused` too, until the next update.

- `gains();`: Returns the bandwidth in force.

```cpp
constexpr design::EncoderTrackerSpec<T> gains() const;
```

- `set_gains(spec);`: Changes the loop's bandwidth, with the position, the velocity, and the state `reset()` returns to kept.

```cpp
constexpr bool set_gains(const design::EncoderTrackerSpec<T>& spec);
```

The gains kₚ and kᵢ are computed again from it.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `spec` | The new bandwidth. |

Returns: True when it is in force. False, with nothing changed, on a tracker that is not `valid()` or for a bandwidth that `design::encoder_tracker` would refuse at the design's Ts.

- `set_gains(result);`: Installs another design, in any scalar, with the position and the velocity kept.

```cpp
template<typename U>
constexpr bool set_gains(const design::EncoderTrackerResult<U>& result);
```

It takes the bandwidth, whether `position()` interpolates, and the `InitialEstimate` that `reset()` returns to. On a tracker that is not `valid()` it starts the tracker, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, at the same Ts. |

Returns: True when it is in force. False, with nothing changed, for a failed design, one for another `sample_time()`, or one that this scalar cannot hold.

- `sample_time();`: Returns the period between readings that the design was made for [s].

```cpp
constexpr T sample_time() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains are stored: `void` (the default) for members that `set_gains` changes. `Law<kRes, T>` names the type that holds them as constants. |
