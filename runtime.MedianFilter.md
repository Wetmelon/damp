# MedianFilter

Removes spikes from a signal by taking the median of its last N samples.

Header <damp/filters/median.hpp>, Category FIR and averages

## Description

Call `step(x)` once per sample period. A burst of bad samples shorter than half the window does not reach the output, where a moving average would spread it over N samples. A step in the signal stays a step, (N − 1)/2 samples later for an odd N. Use it on ADC and encoder glitches and on range-finder dropouts.

```cpp
MedianFilter<5> despike;
float clean = despike.step(sample); // once per sample
```

The window is MaxN samples, unless the constructor or `set_window` makes it shorter. Until it has filled, the median is over the samples so far. An even window returns the mean of its two middle samples.

Each tick sorts a copy of the window by insertion, so its time grows as N² in the worst case. Keep the window short: 3 to 9 samples remove most spikes.

Note

The tick does not test its input. A NaN has no place in the order, so the output is not reliable while the window holds one. Check the readings before the filter, with `damp::isfinite`.

## Construction

- `MedianFilter();`: Constructs a filter with a window of MaxN samples.

```cpp
constexpr MedianFilter();
```

- `MedianFilter(window);`: Constructs a filter with a window of the given number of samples, clamped to 1 to MaxN.

```cpp
constexpr MedianFilter(size_t window);
```

## Object functions

- `step(x);`: Adds one sample to the window and returns the median.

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

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxN` | The longest window it can have. |
| `T` | Scalar type, float or double. |
