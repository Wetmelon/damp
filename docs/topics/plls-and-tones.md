A phase-locked loop (PLL) locks onto a sine: it gives the phase θ̂ and the frequency f̂ of a grid's voltage, or of any tone, so that a converter can turn its currents into the grid's frame with `park_transform` and control them as constants. One design call, `design::pll`, takes the nominal frequency and the natural frequency ωn and damping ζ of the phase loop.

The loop settles in about 4.6/(ζ·ωn): ωn = 2π·10 rad/s with ζ = 0.707 settles in about 0.1 s, a usual choice on a 50 or 60 Hz grid. A slower loop passes over more of the grid's harmonics, and a faster one follows a phase jump sooner.

| What you have | What to use |
| --- | --- |
| Balanced three-phase voltages | [`design::pll`](design.pll.html) as it is: a [`ThreePhasePLL`](runtime.ThreePhasePLL.html), the synchronous-reference-frame PLL |
| An unbalanced or distorted grid | `design::PositiveSequence` among its options: a [`DSOGIPLL`](runtime.DSOGIPLL.html) on the voltages' positive sequence |
| One phase | `design::SinglePhase` among its options: a [`SinglePhasePLL`](runtime.SinglePhasePLL.html) |
| A tone with no nominal frequency, such as a vibration mode that drifts | [`design::sogi_fll`](design.sogi_fll.html), a frequency-locked loop |
| A signal whose copy 90° behind you need, at a frequency you give each tick | A [`SOGI`](runtime.SOGI.html), or an [`MSTOGI`](runtime.MSTOGI.html) where the input has a DC offset |
| A tone at a known frequency, and its amplitude and phase to find | A [`Goertzel`](runtime.Goertzel.html), over blocks of samples |
| A fundamental, and its harmonics and THD to find | A [`HarmonicAnalyzer`](runtime.HarmonicAnalyzer.html), over blocks of samples |

The second-order generalized integrators (SOGI) are also the front ends of the single-phase and positive-sequence PLLs.

A PLL's θ̂ is a `TurnPhase`, an angle held in turns on an integer count, which `park_transform` and `clarke_park_transform` take as it is and `.to_radians()` reads in [−π, π], the range of the phases that `SOGIFLL`, `Goertzel`, and `HarmonicAnalyzer` give. A step advances θ̂ to its sample, corrects the frequency from that sample, and returns θ̂ of the sample, which `phase()` reads again; `phase_after(dt)` gives the phase dt later, for a command applied then.

The example below turns a grid current into the grid's frame with the first, and keeps the second for a voltage command. [`examples/control/grid_sync/`](https://github.com/Wetmelon/damp/tree/main/examples/control/grid_sync) runs the same PLL into a current loop on each axis, with a simulation of the grid.
