# Noise and quantization

Adds noise to simulated readings, from random numbers that are the same on every compiler for one seed. Quantizes a SIL's readings as a uniform ADC does.

Header <damp/simulation/noise.hpp>, Header <damp/simulation/quantize.hpp>, Category Analysis and simulation

## Overview

A law on the target reads its sensors through noise and a converter, not the plant's exact state. A SIL that reads what the sensor reads checks the law's filtering and its margins too: `sim::noisy(output, sigma, seed)` adds Gaussian noise to each reading of an output map, and `sim::quantize` rounds a reading to an ADC's codes and clamps it to its rails. Both are host only, `#include <damp/workbench.hpp>`. A seed gives the same noise on every run and every toolchain, so a SIL's bands hold everywhere; a Monte Carlo run is the same simulation under many seeds.

#### Example

```cpp
// A motor's speed, held at 100 rad/s by a PI that reads it through a 12-bit converter
constexpr double kTs = 1e-3; // [s]
constexpr auto   kPi = design::pid(design::Parallel{.Kp = 0.05, .Ki = 1.0}, kTs);
const auto motor = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{(-2.0 * x[0]) + (20.0 * u[0])}; };
const auto speed = [](const ColVec<1>& x) { return x; };
constexpr double lsb = 400.0 / 4096.0; // [rad/s] ±200 rad/s full scale

// A Monte Carlo run: the same loop under 20 seeds of the sensor's noise, 0.5 rad/s per reading
for (std::uint64_t seed = 1; seed <= 20; ++seed) {
    PIController<double> pi{kPi};
    const auto tick = [&](double t, const ColVec<1>& y) {
        // the noisy reading, on the converter's grid
        const double code = sim::quantize(y[0], lsb, -2048.0 * lsb, 2047.0 * lsb);
        return pi.step(100.0, code);
    };
    const auto run = sim::simulate_sampled(
        motor, sim::noisy(speed, 0.5, seed), tick, sim::FixedStepSolver(sim::RK4<1>{}, kTs / 4.0),
        kTs, ColVec{0.0}, {0.0, 2.0});

// run.y is the plant's speed, without the noise; run.reading is what each tick read
}
```

The noise's σ is the square root of the variance a filter's `KalmanNoise{.R}` takes, so one constant feeds the design and the SIL. `RandomSource` is the generator under `noisy`, for noise of your own: a process disturbance, a gyro's bias. It is the library's own, where the numbers of `std::normal_distribution` change from one standard library to the next.

A SIL reads the plant's continuous signals, where a target reads ADC codes and scales them back to engineering units. `quantize` gives the SIL the target's reading: the converter's resolution and its rails. The simulation samples the plant at each tick and holds the command; `quantize` goes in the tick, on its reading.

## sim::RandomSource

Draws seeded uniform and Gaussian numbers, the same stream on every toolchain.

SplitMix64 gives the bits and the Box–Muller transform the Gaussian pairs, on the library's series for the logarithm, sine, and cosine. The bits are the same everywhere; the values agree to the rounding of the build's floating-point flags. For simulation, not for cryptography.

```cpp
sim::RandomSource rng{2026};
constexpr double  kStd = 0.01;
const double      reading = 1.5 + rng.normal(kStd);                                 // one value with noise
const auto        gyro = ColVec{0.1, 0.0, -0.2} + rng.normal(ColVec{kStd, kStd, kStd}); // three, each with its own
```

- `RandomSource(seed);`: Constructs the stream of `seed`: the same seed, the same numbers.

```cpp
constexpr RandomSource(uint64_t seed);
```

- `bits();`: Returns the next 64 random bits.

```cpp
constexpr uint64_t bits();
```

- `uniform();`: Returns the next number uniform on [0, 1).

```cpp
constexpr double uniform();
```

- `uniform(lo, hi);`: Returns the next number uniform on [lo, hi).

```cpp
constexpr double uniform(double lo, double hi);
```

- `normal(double sigma);`: Returns the next Gaussian number, mean 0 and standard deviation `sigma` (default 1).

```cpp
constexpr double normal(double sigma = 1.0);
```

- `normal(ColVec<N, T> sigma);`: Returns the next Gaussian vector, entry i with mean 0 and standard deviation `sigma[i]`, the entries independent.

```cpp
template<std::size_t N, typename T>
constexpr ColVec<N, T> normal(const ColVec<N, T>& sigma);
```

## sim::NoisyOutput

Reads an output map with Gaussian noise on each reading; `noisy` returns one.

| Field | Type | Meaning |
| --- | --- | --- |
| `map` | `Output` | The output map without the noise. |
| `sigma` | `S` | The standard deviation of each reading. |
| `rng` | `RandomSource` | The noise's stream, which every reading advances. |

- `operator()(args...);`: Returns a reading: the map's output plus noise.

```cpp
template<typename... Args>
    requires std::invocable<Output&, const Args&...>
constexpr auto operator()(const Args&... args);
```

## Functions

- `sim::noisy(output, sigma, seed);`: Returns the output map read with Gaussian noise of standard deviation `sigma` on each reading.

```cpp
template<typename Output, typename S>
constexpr NoisyOutput<damp::remove_cvref_t<Output>, S> noisy(
    Output&& output,
    const S& sigma,
    uint64_t seed);
```

The readings' σ is the square root of the variance a filter's `KalmanNoise{.R}` takes, so one constant feeds the design and the SIL; `damp::reading_variance` gives it from a datasheet's density. The sampled simulations draw once per tick: the law reads the noisy value, which the result keeps as `reading`, while its `y` stays the plant's output. The stream goes on from one run to the next; a fresh `noisy` with the same seed repeats it.

Give the simulation the `noisy` map itself. What comes after the noise, a `quantize` to the converter's codes or a filter in the sensor, goes in the tick, on its reading: inside a map of your own the simulation cannot tell the noise from the plant, so `y` has it, and each recorded sample draws from the stream.

```cpp
// A tank's level, read with 2 cm of noise, under a proportional law every 0.1 s
const auto tank = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{(-0.1 * x[0]) + u[0]}; };
const auto level = [](const ColVec<1>& x) { return x; };
const auto tick = [](double t, const ColVec<1>& y) { return 0.5 * (1.0 - y[0]); };
const auto run = sim::simulate_sampled(tank, sim::noisy(level, 0.02, 2026), tick,
                                        sim::FixedStepSolver(sim::RK4<1>{}, 0.01), 0.1, ColVec{0.0}, {0.0, 60.0});
```

| Argument | Meaning |
| --- | --- |
| `output` | The output map y = g(x). |
| `sigma` | [units of y] The standard deviation: a scalar for every reading, or a `ColVec`, one per reading. |
| `seed` | The noise's seed. |

- `sim::quantize(x, lsb, lo, hi);`: Returns the ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi].

```cpp
template<typename T>
constexpr T quantize(T x, T lsb, T lo, T hi);
```

$$
q(x) = \mathrm{clamp}\big(\mathrm{lsb}\cdot\mathrm{round}(x/\mathrm{lsb}),\ lo,\ hi\big)
$$

Ties round to even: an $x/\mathrm{lsb}$ exactly halfway between two integers goes to the even one (IEEE round-half-to-even, `damp::nearbyint`), so ties have no bias. Rounding is odd-symmetric: $q(-x) = -q(x)$ between the rails.

An N-bit bidirectional converter with full scale $\pm FS$ and zero at mid-scale has $\mathrm{lsb} = 2\,FS/2^N$ and codes $-2^{N-1} \ldots 2^{N-1}-1$, so $lo = -2^{N-1}\,\mathrm{lsb}$ and $hi = (2^{N-1}-1)\,\mathrm{lsb}$. Rails that are multiples of lsb keep every reading on the code grid.

Gain and offset errors are applied by the caller: `quantize(g * x + o, lsb, lo, hi)` reads a channel with gain `g` and offset `o`, so the calibration the firmware applies stays with the SIL.

lsb ≤ 0 skips the rounding: the reading is x clamped to the rails.

```cpp
// 12-bit phase-current sense, ±30 A full scale
constexpr double lsb = 60.0 / 4096.0; // 14.6 mA
const double     i_plant = 3.2;         // [A] the plant's current
const double     i_adc = sim::quantize(i_plant, lsb, -2048.0 * lsb, 2047.0 * lsb); // 3.193 A, code 218
```

| Argument | Meaning |
| --- | --- |
| `x` | Continuous value [plant units]. |
| `lsb` | One code [plant units]. |
| `lo` | Bottom rail, the lowest reading. |
| `hi` | Top rail, the highest reading (hi ≥ lo). |

Returns: x quantized to lsb and clamped to [lo, hi].

Note

Compare with MATLAB®'s Simulink® Quantizer block (q·round(u/q), ties away from zero) followed by a Saturation block.

#### References

- "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), ch. 10
