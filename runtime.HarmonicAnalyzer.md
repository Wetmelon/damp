# HarmonicAnalyzer

Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples.

Header <damp/filters/spectral.hpp>, Category PLLs and signal analysis

## Description

Call `push(x)` with each sample. It returns true when a block is complete, and `amplitude(h)`, `phase(h)`, `rms()`, and `thd()` then read that block, until the next one completes. Harmonic 1 is the fundamental, and K is the highest one tracked.

Use it for the THD of a grid's voltage or current, or for the orders of a motor's torque ripple. It runs one `Goertzel` per harmonic and has no design either: choose a block that holds a whole number of cycles of the fundamental. `rms()` then reads the fundamental alone, where the RMS of the samples contains the harmonics. A harmonic at or above the Nyquist frequency reads 0.

```cpp
constexpr float kTs = 1e-3f;
HarmonicAnalyzer<5> grid{50.0f, kTs, 200}; // 50 to 250 Hz over blocks of 200 ms
// each tick: if (grid.push(v)) { thd = grid.thd(); v3 = grid.amplitude(3); }
```

## Construction

- `HarmonicAnalyzer();`: An analyzer without a fundamental: every harmonic reads the 0 Hz level over blocks of one sample.

```cpp
constexpr HarmonicAnalyzer();
```

- `HarmonicAnalyzer(f0_hz, Ts, block_size);`: From the fundamental frequency, the sample period, and the block size.

```cpp
constexpr HarmonicAnalyzer(T f0_hz, T Ts, size_t block_size);
```

An argument out of its range leaves the analyzer inert: `push()` never completes a block.

| Argument | Meaning |
| --- | --- |
| `f0_hz` | Fundamental frequency [Hz], ≥ 0 and below the Nyquist frequency 1/(2·Ts). |
| `Ts` | Sample period [s], finite and positive. |
| `block_size` | Samples per block, N ≥ 1. |

## Object functions

- `push(x);`: Adds one sample to every harmonic, and returns true when it completes a block.

```cpp
constexpr bool push(T x);
```

- `amplitude(harmonic);`: Peak amplitude of a harmonic, in the signal's units: 1 is the fundamental, and 0 is returned above K.

```cpp
constexpr T amplitude(size_t harmonic) const;
```

- `phase(harmonic);`: Phase of a harmonic [rad], as `Goertzel::phase()`: 1 is the fundamental, and 0 is returned above K.

```cpp
constexpr T phase(size_t harmonic) const;
```

- `rms();`: RMS of the fundamental, A₁/√2.

```cpp
constexpr T rms() const;
```

- `total_harmonic_rms();`: RMS of the harmonics above the fundamental together, √(A₂² + … + A_K²)/√2.

```cpp
constexpr T total_harmonic_rms() const;
```

- `thd();`: Total harmonic distortion, √(A₂² + … + A_K²)/A₁, as a ratio; 0 when the fundamental is 0.

```cpp
constexpr T thd() const;
```

- `complete();`: True from the sample that completes a block until the next `push()`.

```cpp
constexpr bool complete() const;
```

- `reset();`: Discards the block in progress and the last results.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `K` | Number of harmonics tracked, the fundamental included (≥ 1). |
| `T` | Scalar type (float or double). |
