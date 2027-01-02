# MovingAverage

Averages the last N samples, which smooths a signal and removes a ripple with its harmonics.

Header <damp/filters/moving_average.hpp>, Category FIR and averages

## Description

Call `step(x)` once per sample period. The gain is 1 at DC and 0 at every multiple of 1/(N·Ts), so a window as long as a ripple's period removes the ripple and all its harmonics, and keeps the average. `comb_notch_window` returns that window. The filter delays the signal by (N − 1)/2 samples.

```cpp
constexpr double kTs = 1.0 / 12000.0;
MovingAverage<128> average{comb_notch_window(120.0, kTs)}; // 100 samples: nulls 120 Hz, 240 Hz, ...
float v_dc = average.step(v_bus);                          // once per sample
```

The window is MaxN samples, unless the constructor or `set_window` makes it shorter. A longer one is clamped to MaxN, which moves the nulls, so make MaxN large enough for it. The window starts full of zeros, so the output rises to the signal over the first N samples.

A tick adds the newest sample to a running sum and subtracts the oldest. Once every N ticks it adds up the whole window instead, so that rounding errors do not accumulate.

Note

The tick does not test its input. After a sample that is not finite, the output is NaN for up to 2N − 1 ticks, or until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Construction

- `MovingAverage();`: Constructs a filter with a window of MaxN samples.

```cpp
constexpr MovingAverage();
```

- `MovingAverage(window);`: Constructs a filter with a window of the given number of samples, clamped to 1 to MaxN.

```cpp
constexpr MovingAverage(size_t window);
```

## Object functions

- `step(x);`: Adds one sample to the window and returns the average.

```cpp
constexpr T step(T x);
```

- `set_window(window);`: Sets the length of the window, clamped to 1 to MaxN samples, and clears the samples held.

```cpp
constexpr void set_window(size_t window);
```

- `reset();`: Clears the samples held and keeps the length of the window.

```cpp
constexpr void reset();
```

- `window();`: Returns the length of the window, in samples.

```cpp
constexpr size_t window() const;
```

## Related functions

- `comb_notch_window(notch_frequency, Ts);`: Returns the `MovingAverage` window that removes a ripple and all its harmonics.

```cpp
template<typename T>
constexpr size_t comb_notch_window(T notch_frequency, T Ts);
```

An average over N samples has a gain of 1 at DC and 0 at every multiple of 1/(N·Ts). The window N = 1/(f·Ts), rounded to the nearest whole number, puts the first null on the ripple's frequency f. The null is exact where 1/(f·Ts) is a whole number.

The DC bus of a rectifier is an example. Its ripple is at twice the line frequency and the multiples of that, so `comb_notch_window(2 * f_line, Ts)` removes the ripple and keeps the average.

| Argument | Meaning |
| --- | --- |
| `notch_frequency` | The lowest frequency to remove [Hz]. |
| `Ts` | The sample time [s]. |

Returns: The window N, 1 or more; 0 where `notch_frequency` or Ts is not finite and positive, `notch_frequency`·Ts is not below 1, or N would be 2³¹ or more.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxN` | The longest window it can have. |
| `T` | Scalar type, float or double. |
