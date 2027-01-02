# Test signals

Steps, ramps, impulses, chirps, binary sequences, and sines to test a plant with.

## Overview

A test signal excites a plant on purpose, for one of the measurements of System identification. Each is a design, `design::step({…}, kTs)` and the like, deployed as a generator whose `step()` returns the next sample. The signal is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits, since a clipped command is not the one the measurement assumes.

| What you want to measure or do | Signal |
| --- | --- |
| A step response for `design::fit_fopdt` | A `Step`. With a `settle_rate_tol` it ends once the output has settled |
| Parameters, with an online estimator such as `FirstOrderPlantEstimator` | A `PRBS`, a broad band, its chip on the order of the plant's time constant, or a `Chirp`, which sweeps a band in one pass |
| A frequency response | A `SteppedSine`, one frequency at a time, or a `MultiSine`, all of them at once, each with the `FrequencyResponseEstimator` designed from its own spec |
| An impulse response | An `Impulse` |
| Take the plant to a test level without a jolt | A `Ramp` |
| Repeat steps in both directions | A `StepTrain` |

Size a test against the plant: an amplitude that stands above the readings' noise and stays in the range where the plant is linear, a length of several settling times, and frequencies in the band the loop works in, below the Nyquist frequency. On a running loop, add the signal at the plant's input, after the controller, to measure the plant or the open loop.

## Example

```cpp
// A motor's speed: τ ω̇ + ω = K u, with u in V and ω in rad/s, at rest on 0 V. Its response is to be
// measured at 6 V, where it runs, so two test signals run one after the other.
constexpr double kTs = 1e-3; // [s]

// A ramp takes the motor to its test level without a jolt: 0 to 6 V in 2 s, then held 0.5 s to settle
constexpr auto kRamp = design::ramp({.target = 6.0, .rate = 3.0, .hold_at_end = 0.5}, kTs);

// A stepped sine about that level: ±1 V at 2, 5, and 10 Hz, each 4 periods to settle, then 8 measured
// in 2 blocks, which gives each point its coherence
constexpr design::SteppedSineSpec kTable{
    .frequencies = {2.0, 5.0, 10.0},
    .amplitude = 1.0,
    .cycles_per_freq = 8,
    .settle_cycles = 4,
    .blocks = 2
};

// On the target, in float: the two generators, and the estimator that moves through the table with the sine
static constinit Ramp                       ramp{kRamp.as<float>()};
static constinit SteppedSine                sweep{design::stepped_sine(kTable, kTs).as<float>()};
static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTable, kTs).as<float>()};

// Each tick: the voltage to apply over the coming period, from the speed read now
float excite(float speed) {
    if (!ramp.done()) {
        return ramp.step(); // to the test level
    }
    const float u = ramp.step() + sweep.step(); // the sine on top of the level the ramp holds
    (void)frf.push(u, speed);                   // the level drops out: only the sine's frequency is read
    return u;
}
// Once frf.done(): each frf.table()[i] holds the speed's response to the voltage at the table's
// frequency, .magnitude in (rad/s)/V and .phase in degrees, and .coherence, near 1, says the reading is clean.
```

## Designs

| Design | What it does |
| --- | --- |
| `step` | Designs a single step of a command, held for a set time or until the plant's output settles. |
| `step_train` | Designs a step train, which alternates a command between two opposite levels for a set number of cycles. |
| `ramp` | Designs a ramp, which moves a command from 0 to a target at a constant rate and holds it there. |
| `impulse` | Designs an impulse, a rectangular pulse of a set height and width, then 0. |
| `chirp` | Designs a chirp, a sine whose frequency sweeps from one value to another over a set time. |
| `prbs` | Designs a pseudo-random binary sequence (PRBS), which switches a command between two opposite levels in a fixed, repeatable pattern. |
| `multi_sine` | Designs a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose. |
| `stepped_sine` | Designs a stepped sine, which runs a sine at one frequency after another from a table. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Step` | Generates a single step of a command, held for a set time or until the plant's output settles. |
| `StepTrain` | Generates a step train, which alternates a command between two opposite levels for a set number of cycles. |
| `Ramp` | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there. |
| `Impulse` | Generates an impulse, a rectangular pulse of a set height and width, then 0. |
| `Chirp` | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time. |
| `PRBS` | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern. |
| `MultiSine` | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose. |
| `SteppedSine` | Generates a stepped sine, which runs a sine at one frequency after another from a table. |

## More functions

| Function | What it does |
| --- | --- |
| `schroeder_multi_sine` | Designs a multi-sine whose phases follow Schroeder's rule, which keeps the peak of the sum low. |
| `with_schroeder_phases` | Sets the phases of a multi-sine's tones by Schroeder's rule, which keeps the peak of the sum low. |

## Specs

| Spec | What it does |
| --- | --- |
| `StepSpec` | Sets a step's level, how long it is held, and when the plant's output counts as settled. |
| `StepTrainSpec` | Sets a step train's two levels, how long each is held, and how many cycles it runs. |
| `RampSpec` | Sets a ramp's target, its rate, and how long the target is held. |
| `ImpulseSpec` | Sets an impulse's height and its width. |
| `ChirpSpec` | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law. |
| `PRBSSpec` | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed. |
| `MultiSineSpec` | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each. |
| `SteppedSineSpec` | Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs. |

Its designs take others too, which several topics share: they are under options and specs.
