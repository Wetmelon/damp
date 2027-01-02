# Stability margins

The gain, phase, and delay margins of a controller on its plant, a design that fails when it misses them, and a report of the gains for a review.

## Overview

A law's robustness is measured on its plant: `design::loop_margins` closes the loop the firmware runs, the plant sampled at the law's period with the design's delays, and reads the gain, phase, and delay margins, the peak sensitivity Ms, and the disk margin at each plant input, on a step test's `FOPDT` too, its dead time exact. A design given a `Require` computes the same margins and fails with `margins_not_met` where its loop misses one, so `static_assert(kRes)` fails the build where a retune or a new plant erodes them.

The margins are those of the loop you give it. In a cascade, a `Separation` asks how many times faster the inner loop is than the outer one. On a loop that already runs, a `FrequencyResponseEstimator` measures the response, and `design::margins_from_frf` reads the margins from it. The Bode, Nyquist, and Nichols curves are on the host, under Analysis and simulation.

On the host, `analysis::write_report<float>` writes a law's design as text for a review: its family and sizes, the gains as the target holds them, its limits, the closed loop's poles, its margins, and a PASS or a FAIL for each check. Commit the report beside the design, and `analysis::matches_golden` compares the two on each build, so a changed gain is a line of a diff.

`damp::law_crc<float>(kRes)` is the checksum of the values that the law deploys, and the report prints the same number. Log it at boot, or pin it with a `static_assert`, and the binary is tied to the report that was reviewed. Both are on Design reports and checksums. The cart-pole example checks its report in the build.

## Example

```cpp
// A motor's position by its current, x = [angle rad, speed rad/s], with one period of delay from the reading to
// the current: a 1 kHz loop that writes its PWM a tick late.
constexpr double     kTs = 1e-3; // [s]
constexpr StateSpace kAxis{
    .A = Matrix{{0.0, 1.0}, {0.0, -2.0}},
    .B = Matrix{{0.0}, {50.0}},
    .C = Matrix{{1.0, 0.0}},
};

// The design carries the margins it asks for: with less than 45° of phase or 8 dB of gain on this plant, delay
// included, it fails, and so does the build where its law is declared.
constexpr auto kHold = design::state_feedback(
    kAxis, kTs, design::BrysonWeights{.x_max = {0.01, 1.0}, .u_max = {1.0}}, design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-8},
    design::InputDelay{kTs}, design::Require{.phase_margin = 45.0, .gain_margin_db = 8.0}
);
static constinit Law<kHold, float> hold;

// The same law on another plant: the next motor in the range, with twice the torque per ampere
constexpr StateSpace kStrong{.A = kAxis.A, .B = Matrix{{0.0}, {100.0}}, .C = kAxis.C};
constexpr auto       kOnStrong = design::loop_margins(kStrong, kHold, design::InputDelay{kTs}); // the delay is the plant's: give it with the plant
static_assert(kOnStrong.stable && kOnStrong.phase_margin > 30.0);

// The checksum of the gains as the target holds them, one constant in flash to log at boot
constexpr uint32_t kHoldCrc = law_crc<float>(kHold);

// On the host, the design's report for a review, which prints the same checksum
std::string report(bool& passed) {
    std::ostringstream text;
    passed = analysis::write_report<float>(text, "hold", kHold, kAxis, design::InputDelay{kTs}, design::Require{.phase_margin = 45.0, .gain_margin_db = 8.0});
    return text.str();
}
```

## Designs

| Design | What it does |
| --- | --- |
| `loop_margins` | Computes the gain, phase, and delay margins of a controller on its plant, and how sensitive the loop is to an error in the model. |

## Blocks

| Block | What it does |
| --- | --- |
| Design reports and checksums | Writes a design report for review: each law's gains, limits, closed-loop poles, margins, and checksum as text that diffs well, and checks it against a committed copy. Computes the CRC-32 of a design's values in the scalar its Law deploys in, the same on the host and on the target: `law_crc`<T>(kRes). |

## Options

| Option | What it does |
| --- | --- |
| `MeasurementFilter` | Puts the filter that runs on the reading in the loop the design tunes and checks. |

## Specs

| Spec | What it does |
| --- | --- |
| `FOPDT` | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and `SIMC` and `AMIGO` tune. |

Its designs take others too, which several topics share: they are under options and specs.
