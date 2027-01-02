# MeasurementFilter

Puts the filter that runs on the reading in the loop the design tunes and checks.

Header <damp/design/measurement_filter.hpp>, Kind design::kind::MeasurementFilter, Category Delays and filters in the loop

## Description

A filter ahead of a law is part of its loop: a first-order low-pass at $f_c$ takes $\arctan(\omega_c / 2\pi f_c)$ of phase at the crossover $\omega_c$. Give the design the result that the firmware's filter runs, so that the cutoff is written once and sets both the filter's coefficients and the law's gains. The law does not run the filter: tick the filter first, and give the law its output.

```cpp
constexpr double kTs = 0.01;
static constexpr auto kLpf = design::lowpass<1>({.cutoff = 5.0}, kTs);
static constexpr auto kPi = design::pid(design::FOPDT{.K = 0.1, .L = 0.02, .tau = 0.5}, kTs, design::SIMC{.tau_c = 0.15},
                                        design::MeasurementFilter{kLpf});
static constinit Law<kLpf, float> lpf;
static constinit Law<kPi, float> pi;
float tick(float r, float y) { return pi.step(r, lpf.step(y)); }
```

It takes one of these:

- a filter design at `Ts`: `design::lowpass`, `notch`, `fir`, and the others, whose `to_state_space()` is the filter as it runs. A filter at another period than the law's is refused with `DesignStatus::invalid_sample_time`;

- a model of a filter that is not in the firmware, such as the anti-alias RC ahead of the ADC: a filter design without `Ts` (`design::lowpass_1st({.cutoff = 1e3})`), a `TransferFunction` in s, or a `StateSpace`. A continuous one is sampled with the plant, so it needs a continuous plant.

`design::pid` and `design::smith_predictor` take the filter as a dead time and a gain where they tune on an `FOPDT`, and `LoopShape`, `design::lead`, `lag`, and `lead_lag` fit their loop on its response at the crossover. A `Require` and `design::loop_margins` measure the loop with the filter itself. A design without a plant has no loop to put it in and refuses it, as do the designs with an estimator, which reads the raw reading.

For two filters, connect their models: `MeasurementFilter{*series(rc, kLpf.to_state_space())}` at one period. The reference and an operating point's `.y` are in the units of the filtered reading, which a filter with a gain of 1 at DC leaves as the plant's. A filter whose own design failed gives the law's design the same status, and a model with an entry that is not finite `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::MeasurementFilter{.filter = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.filter` | `F` | The filter's design result, or its model. |

## Designs

- `design::lag`

On a plant alone, the filter on the reading, in the loop. The gain is fitted on the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the loop is certified with the filter's states. The sections stay where the spec places them, so the phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from its spec or its gains alone refuses it at compile time.

- `design::lead`

On a plant alone, the filter on the reading, in the loop. The gain is fitted on the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the loop is certified with the filter's states. The sections stay where the spec places them, so the phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from its spec or its gains alone refuses it at compile time.

- `design::lead_lag`

On a plant alone, the filter on the reading, in the loop. The gain is fitted on the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the loop is certified with the filter's states. The sections stay where the spec places them, so the phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from its spec or its gains alone refuses it at compile time.

- `design::loop_margins`

- `design::pid`

The filter on the reading, in the loop the rule tunes. `SIMC` and `AMIGO` take it as a dead time, its low-frequency delay added to the `FOPDT`'s `L`: 1/(2π·fc) for a first-order low-pass, and its gain at DC multiplies `K`. `LoopShape` fits the loop on the plant's response times the filter's and certifies it with the filter's states, and a `Require` measures it so. A relay test's `Ultimate`, measured with the filter in the loop, `PolePlacement`, `Poles`, and gains you have refuse it at compile time.

- `design::smith_predictor`

The filter on the reading, ahead of `step(r, y)`. The predictor compares the reading with its delayed model, so that model takes the filter as `design::pid`'s rules do, a dead time: its low-frequency delay, 1/(2π·fc) for a first-order low-pass, added to θ, and its gain at DC on `K`. The predictor then takes the filter's lag out of the feedback with the delay, and the runtime is the same. `SIMC`'s `.tau_c` left out has the lag in it. The `N` delay states hold both: give `InputDelay<N>` an `N` of at least the two over `Ts`. A `Require` measures the loop with the filter itself.
