# Goertzel

Measures a signal's amplitude and phase at one known frequency, over blocks of samples.

Header <damp/filters/spectral.hpp>, Category PLLs and signal analysis

## Description

Call `push(x)` with each sample. It returns true when a block of N samples is complete, and `amplitude()`, `phase()`, and the others then read that block. They hold its results until the next block completes, which the next `push(x)` starts. It stores no samples, so it fits an ISR.

It has no design: its frequency, sample time, and block size set it whole. The result is exact when the block holds a whole number of cycles, so choose N close to a whole number over f·Ts.

```cpp
constexpr float kTs = 1e-3f;
Goertzel<float> tone{50.0f, kTs, 200}; // 50 Hz over blocks of 200 ms, 10 cycles
// each tick: if (tone.push(x)) { a = tone.amplitude(); phi = tone.phase(); }
```

## Construction

- `Goertzel();`: A detector of the 0 Hz level over blocks of one sample.

```cpp
constexpr Goertzel();
```

- `Goertzel(freq_hz, Ts, block_size);`: From the frequency to measure, the sample period, and the block size.

```cpp
constexpr Goertzel(T freq_hz, T Ts, size_t block_size);
```

An argument out of its range leaves the detector inert: `push()` never completes a block, and the amplitude is 0.

| Argument | Meaning |
| --- | --- |
| `freq_hz` | Frequency to measure [Hz], ≥ 0 and below the Nyquist frequency 1/(2·Ts). |
| `Ts` | Sample period [s], finite and positive. |
| `block_size` | Samples per block, N ≥ 1. |

## Object functions

- `push(x);`: Adds one sample, and returns true when it completes a block.

```cpp
constexpr bool push(T x);
```

- `complete();`: True from the sample that completes a block until the next `push()`.

```cpp
constexpr bool complete() const;
```

- `magnitude();`: Magnitude of the DFT bin, |X(ω)|, over the last complete block.

```cpp
constexpr T magnitude() const;
```

- `power();`: Power of the DFT bin, |X(ω)|².

```cpp
constexpr T power() const;
```

- `amplitude();`: Peak amplitude of the sine at the measured frequency, in the signal's units; 0 for an inert detector.

```cpp
constexpr T amplitude() const;
```

It is 2·|X(ω)| / N, or the level |X(0)| / N at 0 Hz.

- `phase();`: Phase of the sine at the measured frequency [rad], from −π to π.

```cpp
constexpr T phase() const;
```

It is φ for x[n] = A·cos(ω·n + φ), with n = 0 at the first sample of the block.

- `real();`: Real part of the DFT bin X(ω) over the last complete block.

```cpp
constexpr T real() const;
```

- `imag();`: Imaginary part of the DFT bin X(ω) over the last complete block.

```cpp
constexpr T imag() const;
```

- `reset();`: Discards the block in progress and the last results.

```cpp
constexpr void reset();
```

- `block_size();`: Samples per block, N; 0 for an inert detector.

```cpp
constexpr size_t block_size() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float or double). |

## Algorithm

It computes one bin of the DFT, $X(\omega) = \sum_n x_n e^{-j\omega n}$, by the recurrence $s_n = x_n + 2\cos\omega\; s_{n-1} - s_{n-2}$, in Reinsch's form. That form carries $d_n = s_n \mp s_{n-1}$ with the coefficient $-4\sin^2(\omega/2)$ or $4\cos^2(\omega/2)$, which keep the frequency to full precision near $\omega = 0$ and $\omega = \pi$, where $2\cos\omega$ does not.

## References

- "Introduction to Numerical Analysis" (Stoer & Bulirsch, 2002), §2.3.3 (the algorithms of Goertzel and Reinsch)
