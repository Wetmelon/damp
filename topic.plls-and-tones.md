# PLLs and tones

Phase- and frequency-locked loops, quadrature generators (SOGI), and the amplitude and harmonics of a tone.

A phase-locked loop (PLL) locks onto a sine: it gives the phase θ̂ and the frequency f̂ of a grid's voltage, or of any tone, so that a converter can turn its currents into the grid's frame with `park_transform` and control them as constants. One design call, `design::pll`, takes the nominal frequency and the natural frequency ωn and damping ζ of the phase loop. The loop settles in about 4.6/(ζ·ωn): ωn = 2π·10 rad/s with ζ = 0.707 settles in about 0.1 s, a usual choice on a 50 or 60 Hz grid. A slower loop passes over more of the grid's harmonics, and a faster one follows a phase jump sooner.

Which to reach for: balanced three-phase voltages, `design::pll` as it is, which runs a `ThreePhasePLL`, the synchronous-reference-frame PLL. An unbalanced or distorted grid, a `design::PositiveSequence` among its options, which runs a `DSOGIPLL` on the voltages' positive sequence. One phase, a `design::SinglePhase`, which runs a `SinglePhasePLL`. A tone with no nominal frequency, such as a vibration mode that drifts, `design::sogi_fll`, a frequency-locked loop. A signal and the same signal 90° behind, at a frequency you give each tick, a `SOGI`, or an `MSTOGI` where the input has a DC offset: these second-order generalized integrators (SOGI) are the front ends of the single-phase and positive-sequence PLLs. The amplitude and the phase of a tone you know, over blocks of samples, a `Goertzel`, and the harmonics of a fundamental with their THD, a `HarmonicAnalyzer`.

A PLL's θ̂ is a `TurnPhase`, an angle held in turns on an integer count, which `park_transform` and `clarke_park_transform` take as it is and `.to_radians()` reads in [−π, π], the range of the phases that `SOGIFLL`, `Goertzel`, and `HarmonicAnalyzer` give. A step advances θ̂ to its sample, corrects the frequency from that sample, and returns θ̂ of the sample, which `phase()` reads again; `phase_after(dt)` gives the phase dt later, for a command applied then. The example below turns a grid current into the grid's frame with the first, and keeps the second for a voltage command. `examples/control/grid_sync/` runs the same PLL into a current loop on each axis, with a simulation of the grid.

## Example

```cpp
// A grid-tied converter's synchronization at 10 kHz, on a 50 Hz grid
constexpr double kTs = 1e-4; // [s]

// The phase loop: ωn = 2π·10 rad/s and ζ = 0.707 settle in about 4.6/(ζ·ωn) = 0.1 s, slow enough to pass over
// the grid's harmonics. The frequency is held in 45 to 55 Hz.
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // [rad/s]
constexpr auto   kPll = design::pll({.frequency = 50.0, .natural_frequency = kWn, .damping = 0.707}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 55.0});

constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants

struct GridFrame {
    DirectQuadrature<float> i_dq;      // [A] this sample's current in the grid's frame: d in phase with the voltage
    TurnPhase<float>        theta;     // the grid's phase at this sample, in turns: theta.to_radians() in [−π, π]
    TurnPhase<float>        command;   // its phase 1.5 periods on, where a voltage command computed now takes effect
    float                   frequency; // [Hz] the grid's frequency f̂
};

// Each tick: the phase voltages and the phase currents, sampled together
GridFrame grid_tick(const ColVec<3, float>& v_abc, const ColVec<3, float>& i_abc) {
    const TurnPhase<float> theta = pll.step(v_abc); // θ̂ advanced to this sample, then f̂ corrected from it
    return {clarke_park_transform(i_abc, theta), theta, pll.phase_after(1.5f * pll.sample_time()), pll.frequency()};
}
```

## Designs

| Design | What it does |
| --- | --- |
| `pll` | Designs a phase-locked loop (PLL), which locks onto the phase and the frequency of a sine, such as a grid's voltage. |
| `sogi_fll` | Designs a second-order generalized integrator (SOGI) with a frequency loop that tunes the integrator's center frequency to the input's dominant tone. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `PLL` | Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to. |
| `ThreePhasePLL` | Locks to the phase and the frequency of a balanced three-phase signal. |
| `DSOGIPLL` | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence. |
| `SinglePhasePLL` | Locks to the phase and the frequency of a single-phase signal. |
| `SOGIFLL` | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone. |
| `SOGI` | Generates a signal's in-phase and quadrature pair about one frequency, which each tick sets. |
| `MSTOGI` | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset. |
| `Goertzel` | Measures a signal's amplitude and phase at one known frequency, over blocks of samples. |
| `HarmonicAnalyzer` | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples. |

## More functions

| Function | What it does |
| --- | --- |
| `sogi` | Designs a second-order generalized integrator (SOGI) as a state-space model, which band-passes a signal about one frequency and gives the same signal 90° behind. |
| `mstogi` | Designs a mixed second- and third-order generalized integrator (MSTOGI) as a state-space model, which band-passes a signal about one frequency and gives the same signal 90° behind, free of the input's DC offset. |

## Options

| Option | What it does |
| --- | --- |
| `FrequencyLimits` | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz. |
| `ThreePhase` | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c]. |
| `SinglePhase` | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis. |
| `PositiveSequence` | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input. |

## Specs

| Spec | What it does |
| --- | --- |
| `PLLSpec` | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio. |
| `SOGIFLLSpec` | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks. |
| `SOGISpec` | Sets a generalized integrator's center frequency and damping gain. |

These are the ones only designs of Filters take. The rest are under options and specs.
