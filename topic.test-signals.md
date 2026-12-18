# Test signals

Steps, ramps, impulses, chirps, binary sequences, and sine sweeps to excite a plant with.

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
| `StepConfig` | Sets a step's level, how long it is held, and when the plant's output counts as settled. |
| `StepTrainConfig` | Sets a step train's two levels, how long each is held, and how many cycles it runs. |
| `RampConfig` | Sets a ramp's target, its rate and how long the target is held. |
| `ImpulseConfig` | Sets an impulse's height and its width. |
| `ChirpConfig` | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law. |
| `PRBSConfig` | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed. |
| `MultiSineConfig` | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each. |
| `SteppedSineConfig` | Sets a stepped sine's table of frequencies, its amplitude, and how many cycles of each it runs. |

These are the ones only this topic's designs take. The rest are under options and specs.
