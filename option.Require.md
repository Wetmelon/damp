# Require

Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.

Header <damp/design/margins.hpp>, Kind design::kind::Require, Category Margins

## Description

The design computes its loop's margins (`design::loop_margins`) on the plant it was designed on, carries them on its result as `margins` (a `WithMargins`), and fails where one is short: `static_assert(kRes)` and `Law<kRes, T>` then do not compile, so a change of the plant in review that erodes the margins fails the build. Each field left out asks for nothing. The gain margin holds both ways, the loop gain rising and falling, and on a law with several inputs every margin holds at each input, loop-at-a-time (`LoopMarginsResult`).

```cpp
constexpr double kTs = 1e-3; // [s]
constexpr auto kPid = design::pid(kPlant, kTs, design::LoopShape{.crossover = 40.0, .phase_margin = 55.0},
                                  design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6});
static_assert(kPid); // fails, and says margins_not_met, where the loop has less
static constinit Law<kPid, float> law;
```

The margins are read on a fixed grid (`design::loop_margins` says how), so a resonance narrower than the grid's spacing can hide between two of its points. On a step test's `FOPDT` the dead time is exact, however many periods it spans (`design::loop_margins` on an `FOPDT` says how). A design that has no plant to close its loop on (gains you have, a spec alone, a PR law, `LoopShape` at an Ultimate) refuses a Require at compile time. A field that is not finite, or negative, is refused with `DesignStatus::invalid_parameter`.

A composite law and a table (`design::schedule`) hold the design without its margins: read those on the design you gave them, `kPid.margins`. A `design::prefilter`, a `design::feedforward`, or a `design::actuator_map` leaves them as they are. A `design::series` or a `design::augment` does not, as its filter or its terms are in the loop: give the law's design the series' filter too, `MeasurementFilter{filter}`, and the margins are the ones of the loop that runs, and measure an `augment` with `design::loop_margins(plant, res)`. What a cascade asks of its two loops together is a `Separation`.

## Fields

```cpp
design::Require{.phase_margin = …, .gain_margin_db = …, .delay_margin = …, .Ms = …, .disk_margin = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.phase_margin` | `double` | Smallest phase margin [deg], in [0, 180); default 0 asks for none. |
| `.gain_margin_db` | `double` | Smallest gain margin [dB], the gain rising and falling alike, ≥ 0; default 0 asks for none. |
| `.delay_margin` | `double` | Smallest delay margin [s], the extra delay the loop holds, ≥ 0; default 0 asks for none. |
| `.Ms` | `double` | Largest peak sensitivity max\|S\|, linear, > 0 (1.4 to 2 is usual); default: none. |
| `.disk_margin` | `double` | Smallest balanced disk margin α, ≥ 0 (gain and phase varying together); default 0 asks for none. |

## Designs

- `design::adrc`

Checks the loop's margins on the plant itself, behind its delays (`design::loop_margins(plant, res)`), not on the chain the law is designed on, and returns the result with its `margins` (`WithMargins`).

- `design::lag`

On a plant alone, on the loop the firmware runs, the plant sampled at the law's period with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains alone refuses it at compile time.

- `design::lead`

On a plant alone, on the loop the firmware runs, the plant sampled at the law's period with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains alone refuses it at compile time.

- `design::lead_lag`

On a plant alone, on the loop the firmware runs, the plant sampled at the law's period with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains alone refuses it at compile time.

- `design::mpc`

- `design::pid`

On a plant or a `TransferFunction`, the plant sampled at `Ts` with the `InputDelay`'s states. On an `FOPDT`, its dead time L and the `InputDelay` are exact, the fraction of a period as `InputDelay` samples it and the whole periods a factor of the loop, not states, as `design::loop_margins` on an `FOPDT` measures it. On an `Ultimate`, `AMIGO` checks it on the `FOPDT` through the point that the rule assumes, a model and not the plant, and `LoopShape` refuses it at compile time, as gains you have do.

- `design::smith_predictor`

The predictor's own, never its primary's: on the loop it runs, the model K/(τs + 1) sampled at `Ts` behind the delay, exact, and read through the `MeasurementFilter`, closed with the primary and both models, as `design::loop_margins` on an `FOPDT` measures it. It can hold less than the primary's loop on the delay-free model, as the predictor takes the delay out of the feedback only where its model's matches the plant's.

- `design::state_feedback`
