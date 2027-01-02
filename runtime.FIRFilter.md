# FIRFilter

Runs a FIR filter, such as a low-pass with linear phase.

Header <damp/filters/fir.hpp>, Category FIR and averages

## Description

Call `step(x)` once per sample period. `design::fir` designs the taps. To run taps of your own, fill a `FIRResult`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kFir = design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs);

static constinit Law<kFir, float> fir; // the taps are constants of the type, the delay line 31 samples
float y = fir.step(x);                 // once per sample

static constinit FIRFilter<64, float> tunable{kFir}; // the taps are members, which set_gains changes
```

The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time the filter outputs 0 and `valid()` is false.

Note

The tick does not test its input. A sample that is not finite makes the output NaN until it has left the delay line, `taps()` samples later, or until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Designs

| Design | What it does |
| --- | --- |
| `fir` | Designs a FIR filter with linear phase by the window method. |

## Construction

- `FIRFilter();`: Constructs a filter with no design: it outputs 0 and is not `valid()` until `set_gains` installs one.

```cpp
constexpr FIRFilter();
```

- `FIRFilter(result);`: Constructs the filter from its design, in any scalar and of any capacity whose taps fit.

```cpp
template<size_t M, typename U>
constexpr FIRFilter(const design::FIRResult<M, U>& result);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the filter outputs 0 and is not `valid()`.

## Object functions

- `step(x);`: Filters one sample and returns the output.

```cpp
constexpr T step(T x);
```

- `valid();`: Returns true when the filter runs a design, false when default-constructed or built from a design it refused.

```cpp
constexpr bool valid() const;
```

- `gains();`: Returns the taps in force and their sample time, as `set_gains` takes them.

```cpp
constexpr design::FIRResult<MaxTaps, T> gains() const;
```

Its `success` is false while the filter is not `valid()`.

- `sample_time();`: Returns the sample time its design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(result);`: Installs the taps of another design, in any scalar.

```cpp
template<size_t M, typename U>
constexpr bool set_gains(const design::FIRResult<M, U>& result);
```

A design with the same number of taps keeps the delay line. Another number clears it.

| Argument | Meaning |
| --- | --- |
| `result` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, one with more taps than MaxTaps, a tap that is not finite, or a Ts that is not finite and positive.

- `reset();`: Clears the delay line and keeps the taps.

```cpp
constexpr void reset();
```

- `reset(x);`: Fills the delay line with `x`, so that the filter starts at rest on it: a step(x) gives `x` times the sum of the taps, with no transient.

```cpp
constexpr bool reset(T x);
```

Returns: True when it restarted. False, with nothing changed, for a value that is not finite.

- `taps();`: Returns the number of taps in force.

```cpp
constexpr size_t taps() const;
```

- `coefficient(k);`: Returns the tap b[k], or 0 for a k past the last one.

```cpp
constexpr T coefficient(size_t k) const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxTaps` | The most taps it can run, and the length of its delay line. |
| `T` | Scalar type, float or double. |
| `Gains` | Where the taps live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## Algorithm

The output is the dot product of the taps and the last $N$ samples:

$$
y[n] = \sum_{k=0}^{N-1} b[k]\,x[n-k].
$$
