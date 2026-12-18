# FrequencyResponseEstimator

Measures a plant's frequency response at a table of frequencies, from its input and output samples.

Header <damp/estimation/frequency_response.hpp>, Category Identification

## Description

It has no design: give it the sample rate, then measure in one of two ways.

- One frequency at a time, with a `SteppedSine`: `begin_bin()` starts a point of the table, and `push(u, y)` takes each sample until it returns true.

- All frequencies at once, with a `MultiSine`: `configure_bin()` sets each point, and `push_bank(u, y)` takes each sample. Every block updates all the points.

`table()` then holds the magnitude, the phase, and the coherence of each point. Pass it to `design::extract_modes` for the resonances, or to `design::margins_from_frf` for the margins of an open loop.

```cpp
FrequencyResponseEstimator<8> frf{1000.0f}; // 8 points, sampled at 1 kHz
// for each point i, at f [Hz]: discard 5 cycles, then average two blocks of 10 cycles
const size_t settle = frf.coherent_block_size(f, 5);
const size_t block = frf.coherent_block_size(f, 10);
if (frf.begin_bin(i, f, block, 2, settle)) { } // false: refused
// each tick, until it returns true: frf.push(u, y);
// with the table full: const auto modes = design::extract_modes<8, 2>(frf.table());
```

A block must hold a whole number of cycles of its frequency. `coherent_block_size(freq_hz, cycles)` gives its length, and so does the static `coherent_block_size(freq_hz, fs_hz, cycles)` without an estimator. The coherence needs two blocks or more. A point measured over one block reports 0, because one block gives 1 for any data.

## Construction

- `FrequencyResponseEstimator();`: An estimator with no sample rate: it refuses every point until `set_sample_rate()` gives it one.

```cpp
constexpr FrequencyResponseEstimator();
```

- `FrequencyResponseEstimator(fs_hz);`: From the sample rate [Hz], finite and positive.

```cpp
constexpr FrequencyResponseEstimator(T fs_hz);
```

## Object functions

- `coherent_block_size(freq_hz, cycles);`: Returns the block length that holds `cycles` periods of a frequency, at the estimator's sample rate.

```cpp
constexpr size_t coherent_block_size(T freq_hz, size_t cycles) const;
```

- `begin_bin(index, freq_hz, block_size, num_blocks, settle_samples);`: Starts the measurement of one point of the table, the samples given to `push()`.

```cpp
constexpr bool begin_bin(size_t index,
                         T freq_hz,
                         size_t block_size,
                         size_t num_blocks = 1,
                         size_t settle_samples = 0);
```

It discards `settle_samples`, then averages `num_blocks` successive blocks. It clears the point first, and replaces a measurement in progress.

| Argument | Meaning |
| --- | --- |
| `index` | Index of the point in the table, below NFreq. |
| `freq_hz` | Frequency [Hz], above 0 and below half the sample rate. |
| `block_size` | Samples per block, ≥ 1. |
| `num_blocks` | Blocks to average, ≥ 1; two or more measure the coherence. |
| `settle_samples` | Samples discarded first, while the plant's transient dies out. |

Returns: False for an argument out of its range or a sample rate not set; no measurement is then active

- `configure_bin(index, freq_hz, block_size);`: Sets one point of the table for the bank that `push_bank()` feeds, and clears it.

```cpp
constexpr bool configure_bin(size_t index, T freq_hz, size_t block_size);
```

Give every point the same `block_size`, so that `push_bank()` completes them together. Each block is an estimate of its own, without an average over blocks, so these points report a coherence of 0.

| Argument | Meaning |
| --- | --- |
| `index` | Index of the point in the table, below NFreq. |
| `freq_hz` | Frequency [Hz], above 0 and below half the sample rate. |
| `block_size` | Samples per block, ≥ 1. |

Returns: False, the point left as it was, for an argument out of its range or a sample rate not set

- `push(u, y);`: Adds one sample pair to the point `begin_bin()` started, and returns true when the measurement is over.

```cpp
constexpr bool push(T u, T y);
```

Check the point's `valid` then: a sample that was not finite spoils the whole point. Measure it again.

| Argument | Meaning |
| --- | --- |
| `u` | Plant input of this sample. |
| `y` | Plant output of this sample. |

- `push_bank(u, y);`: Adds one sample pair to every point `configure_bin()` set, and returns true when one of them completes a block.

```cpp
constexpr bool push_bank(T u, T y);
```

Points of the same block size complete together. The next block then starts, and replaces their results when it completes.

| Argument | Meaning |
| --- | --- |
| `u` | Plant input of this sample. |
| `y` | Plant output of this sample. |

- `table();`: The table of measured points; check each one's `valid`.

```cpp
constexpr const damp::array<FrfPoint<T>, NFreq>& table() const;
```

- `table();`: The same table, to change, such as in post-processing on a host.

```cpp
constexpr damp::array<FrfPoint<T>, NFreq>& table();
```

- `point(i);`: The point `i` of the table, i below `size()`.

```cpp
constexpr const FrfPoint<T>& point(size_t i) const;
```

- `valid_count();`: Number of points measured so far.

```cpp
constexpr size_t valid_count() const;
```

- `sample_rate();`: The sample rate [Hz]; 0 when it is not set.

```cpp
constexpr T sample_rate() const;
```

- `set_sample_rate(fs_hz);`: Sets the sample rate [Hz] for the points started or set from now on.

```cpp
constexpr void set_sample_rate(T fs_hz);
```

- `reset();`: Clears the table and the bank, and stops a measurement in progress; the sample rate stays.

```cpp
constexpr void reset();
```

- `coherent_block_size(freq_hz, fs_hz, cycles);`: Returns the block length that holds `cycles` periods of a frequency, round(cycles·fs/f) samples.

```cpp
constexpr size_t coherent_block_size(T freq_hz, T fs_hz, size_t cycles);
```

Prefer frequencies that make the length a whole number before the rounding.

| Argument | Meaning |
| --- | --- |
| `freq_hz` | Frequency [Hz], finite and positive. |
| `fs_hz` | Sample rate [Hz], finite and positive. |
| `cycles` | Periods in the block, ≥ 1. |

Returns: Block length in samples, at least 1; 1 for an argument out of its range

- `size();`: Number of points in the table, NFreq.

```cpp
constexpr size_t size();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NFreq` | Number of points in the table (≥ 1). |
| `T` | Scalar type (float for embedded deployment). |

## Algorithm

Over each block, the input and the output are multiplied by the same unit phasor $e^{-j\omega n}$ and summed, which gives their DFTs $U$ and $Y$ at the frequency. Summed over the blocks, with $\bar U$ the conjugate, they give the H1 estimate and the coherence:

$$
S_{yu} = \sum Y \bar U, \quad S_{uu} = \sum |U|^2, \quad S_{yy} = \sum |Y|^2, \qquad
   G = \frac{S_{yu}}{S_{uu}}, \qquad \gamma^2 = \frac{|S_{yu}|^2}{S_{uu} S_{yy}}.
$$

## References

- "System Identification" (Ljung, 1999), §6 (frequency-domain ID)
