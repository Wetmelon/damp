# PLLs and signal analysis

Phase- and frequency-locked loops, quadrature generators, exact differentiation, and the amplitude and harmonics of a tone.

## Designs

| Design | What it does |
| --- | --- |
| `pll` | Designs a phase-locked loop (PLL) for grid and signal synchronization. |
| `sogi_fll` | Designs a second-order generalized integrator (SOGI) with a frequency loop that tunes the integrator's center frequency to the input's dominant tone. |
| `exact_differentiator` | Designs Levant's robust exact differentiator, a first-order sliding-mode observer of a signal and its derivative. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `PLL` | Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to. |
| `ThreePhasePLL` | Locks to the phase and the frequency of a balanced three-phase signal. |
| `SinglePhasePLL` | Locks to the phase and the frequency of a single-phase signal. |
| `DSOGIPLL` | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence. |
| `SOGIFLL` | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone. |
| `SOGI` | Generates a signal's in-phase and quadrature pair about one frequency, which each tick sets. |
| `MSTOGI` | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset. |
| `RobustExactDifferentiator` | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise. |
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
| `FrequencyLimits` |  |
| `ThreePhase` | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c]. |
| `SinglePhase` | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis. |
| `PositiveSequence` | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input. |

## Specs

| Spec | What it does |
| --- | --- |
| `PLLSpec` | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio. |
| `SOGIFLLSpec` | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks. |
| `SOGISpec` | Sets a generalized integrator's center frequency and damping gain. |
| `ExactDifferentiatorSpec` | Sets an exact differentiator from a bound L on its signal's second derivative. |

These are the ones only this topic's designs take. The rest are under options and specs.
