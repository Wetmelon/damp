# design::loop_margins

Computes the gain, phase, and delay margins of a controller on its plant, and how sensitive the loop is to an error in the model.

Header <damp/design/margins.hpp>, Category Stability margins

## Overview

The loop is the one the firmware runs: the plant sampled at the law's period with the design's delays and the filter on its reading (the same `InputDelay`, `OutputDelay`, and `MeasurementFilter` among `opts`), closed with the law's tick (`res.to_state_space()`), every limit inactive, and broken at the plant's inputs. A law on a continuous plant designed without a period (a continuous LQ gain) closes on the continuous plant. Give the plant the law was designed on for its own margins, or another, a plant with a changed parameter, to see how the margins move with it: the result says whether the loop is still stable.

## Example

```cpp
constexpr double kTs = 1e-3; // [s]
constexpr auto kLqr = design::state_feedback(kPlant, kTs, design::LQRCost{.Q = kQ, .R = kR});
constexpr auto kM = design::loop_margins(kPlant, kLqr);
static_assert(kM.phase_margin > 45.0 && kM.Ms < 2.0);
```

## Description

- `design::loop_margins(plant, res, opts...);`: Measures a designed law's loop on its plant: gain, phase, and delay margins, the peak sensitivity Ms, the balanced disk margin, and the bandwidth, at each plant input.

```cpp
template<PlantModel P, typename R, typename... Opts>
constexpr auto design::loop_margins(const P& plant, const R& res, const Opts&... opts);
```

A design given a `design::Require` computes the same margins and carries them as its result's `margins`.

A `design::series` runs its law's loop behind its filter: `loop_margins(plant, res.law, MeasurementFilter{res.filter})` measures it, as on a loop with one input and one output a filter on the command and one on the reading have the same margins.

A `design::augment` has its terms in the loop, and its own design gives the margins with them: `loop_margins(plant, res)`. A sum with a repetitive controller is refused, as its model would have a state for each sample of the period.

- `design::loop_margins(model, res, opts...);`: Measures a designed law's loop on a step test's `FOPDT`, its dead time exact: the margins `loop_margins` gives on a plant.

```cpp
template<typename T, typename R, typename... Opts>
constexpr LoopMarginsResult<1, T> design::loop_margins(
    const FOPDT<T>& model,
    const R& res,
    const Opts&... opts);
```

The plant is $K e^{-Ls}/(\tau s + 1)$ behind the delays among `opts`, sampled at the law's period: the lag and the fraction of a period of the dead time exact, as `InputDelay` samples it, and the whole periods a factor $z^{-d}$ of the loop, not states, so a dead time of many periods costs no larger matrices. The closed loop's stability is counted by the encirclements of −1 (the Nyquist criterion) in place of the eigenvalues of d delay states.

```cpp
constexpr double kTs = 0.5; // [s]
constexpr auto kModel = design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0};
constexpr auto kPi = design::pid(design::Parallel{.Kp = 1.2, .Ki = 0.04}, kTs);
constexpr auto kM = design::loop_margins(kModel, kPi);
static_assert(kM.phase_margin > 45.0);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `P` | The plant the law closes on, a `StateSpace` or a linearization, continuous or at the law's period. |
| `model` | `FOPDT<T>` | The `FOPDT` the law closes on, a step test's fit: its K, its L, and its τ. |
| `res` | `R` | `loop_margins(plant, res, opts...)`: The law's design, any linear law's result: `design::pid`, pr, `lead_lag`, adrc, `smith_predictor`, `state_feedback`, or mpc's (its unconstrained law), or `design::augment`'s or feedforward's on one of them. `loop_margins(model, res, opts...)`: The law's design, a SISO law that reads the plant's output: `design::pid`, pr, `lead_lag`, adrc, or `smith_predictor`'s, or `design::augment`'s or feedforward's on one of them. |
| `opts` | `Opts...` | `loop_margins(plant, res, opts...)`: Trailing options, under Options: the design's `InputDelay`, `OutputDelay`, and `MeasurementFilter`. `loop_margins(model, res, opts...)`: Trailing options, under Options: an `InputDelay` or an `OutputDelay` the loop adds to L, and the `MeasurementFilter` it reads through. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.
Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.
Read more about OutputDelay →

- `MeasurementFilter`: Puts the filter that runs on the reading in the loop the design tunes and checks.
Read more about MeasurementFilter →

## Output arguments

The margins at each plant input and the worst of them (`LoopMarginsResult`).

- `LoopMarginsResult`: Holds a law's loop margins at each plant input, loop-at-a-time, the worst of them, and whether the closed loop is stable.

channel[i] is the loop broken at input i with the other inputs' loops closed: its loop $L_i = 1/S_{ii} - 1$, $S = (I + L)^{-1}$ the sensitivity at the plant's inputs, so it holds for a change in that input's channel alone. The fields of the result itself are the worst over the channels: the smallest of each margin, the largest Ms, and their frequencies where that channel has them. A SISO law has one channel, which they repeat. The simultaneous (multiloop) margin of a MIMO loop, a change in every channel at once, is a μ problem and is not computed: it can be much smaller than every loop-at-a-time margin.

| Member | Meaning |
| --- | --- |
| `gain_margin_db` | How far the loop gain can rise before the loop is unstable [dB]; `max()` where no rise makes it so. |
| `gain_reduction_margin_db` | How far the loop gain can fall before the loop is unstable [dB], ≥ 0; `max()` where it can fall to 0. |
| `phase_crossover` | [rad/s] Where the smaller of the two gain margins is read, L real and negative there. |
| `phase_margin` | Phase the loop holds at its gain crossover [deg]: 180° − \|∠L\| where \|L\| = 1, lag or lead, the smallest of the crossings. |
| `gain_crossover` | [rad/s] Where the phase margin is read. |
| `delay_margin` | Extra delay the loop holds [s]: the lag 180° + ∠L that puts a crossover on −1, over its frequency, the smallest of the crossings. |
| `Ms` | Peak sensitivity max\|S\| = 1/min\|1 + L\|, linear: the inverse of the Nyquist curve's closest approach to −1. |
| `Ms_omega` | [rad/s] Where \|S\| peaks. |
| `disk_margin` | Balanced disk margin α = 2/max\|S − T\|: what the loop holds of the gain and the phase varying together. |
| `disk_gain_margin_db` | Gain margin the disk holds, either way [dB]: 20·log₁₀((2 + α)/(2 − α)); `max()` for α ≥ 2. |
| `disk_phase_margin` | Phase margin the disk holds [deg], with the gain varying too: 2·atan(α/2). |
| `bandwidth` | [rad/s] Where \|S\| first rises past 1/√2, feedback's bandwidth ω_B; 0 where \|S\| starts above it. |
| `channel` | The margins at each plant input, the other loops closed. |
| `stable` | The closed loop is stable, but for a mode the law's readings do not show that is at rest. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the margins were not computed. |

#### Functions

- `meets(req);`: Whether the margins were computed and meet every margin `req` asks for, at every input.

```cpp
constexpr bool meets(const Require& req) const;
```

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` |  | The plant is discrete at another period than the law's, or a continuous law is given a discrete plant, a delay, or a filter. Also a `MeasurementFilter` at another period, or a continuous one on a discrete plant. |
| `not_stabilizable` | `loop_margins(plant, res)` | The law does not hold the plant: the closed loop has a pole outside the stability boundary. |
| `not_stabilizable` | `loop_margins(model, res)` | The law does not hold the plant. |
| `invalid_parameter` | `loop_margins(plant, res)` | A continuous law reads an output with a feedthrough, an algebraic loop, or a term of a `design::augment` reads one beside a law on the measured state, which does not show it. |
| `invalid_parameter` | `loop_margins(model, res)` | The law has no period, the model's τ is not finite and positive or its K is not finite, or the dead time is negative, not finite, or longer than 2²⁰ periods. |
| `not_converged` | `loop_margins(model, res)` | The winding count did not finish in its 32768 evaluations of the loop. |

## Algorithm

At each of 256 frequencies log-spaced over eight decades, up to the Nyquist frequency π/Ts (on a continuous loop, up to ten times a bound on the closed loop's poles, its largest row sum), and at ω = 0, the loop at the plant's inputs is

$$
L = -K(z)\,\bigl(S (zI - A)^{-1} B + F z^{-1}\bigr), \qquad z = e^{j\omega T_s},
$$

with (A, B) the sampled plant, z = S x + F u what the law reads, and K(z) the law's response from its readings to u. A reading is taken before the tick's command, so a feedthrough is of the command before. At input i, the others closed, the loop is $L_i = 1/S_{ii} - 1$ with $S = (I + L)^{-1}$. Between two frequencies, a gain crossover (|L| crossing 1), a crossing of the negative real axis, and the bandwidth (|S| rising past 1/√2) are found by bisection on log ω, at most 48 steps each, and the peaks of |S| and |S − 1/2| are refined by golden-section search about their grid points. At z = −1, π/Ts on a sampled loop, L is real as at ω = 0, and a negative one is a crossing too: the gain that takes a closed-loop pole out at −1. The delay states of a Smith predictor are none of A_K's: its law is $K = C/(1 - C E)$, C its primary's response and E its models', the delay's whole periods a factor $z^{-d}$ of E, so a long delay costs no more. Each margin is the smallest over the crossings: the gain margins the factors that bring a real-axis crossing to −1, the phase margin 180° − |∠L| at a crossover (the closed loop is stable, so the smallest change of phase, lag or lead, that puts L on −1), and the delay margin the lag that does, 180° + ∠L, over its crossover. The disk margin is the balanced one (skew 0), $\alpha = 1/\max_\omega |S - 1/2|$.

The work is bounded by the grid and the step caps, so it runs on the device as well as at compile time. The stability check that comes first is by the closed loop's eigenvalues in double, and in float by squaring its matrix in double, which needs no eigenvalue solver in flash. A peak narrower than the grid's spacing (32 points a decade: a resonance of damping below about 0.03) can hide between two points, so Ms can read low and the disk margin high there. On the host, `analysis::norm_hinf` and `analysis::disk_margin` find the peak to a tolerance, from the Hamiltonian's eigenvalues.

The margins are read on `loop_margins`' grid. The winding count walks 1 + L(z) on the circle $|z| = 1 + 64\varepsilon$, which puts a law's integrator inside it, from θ = 0 to π: steps log-spaced in θ, 32 a decade, cut where |L| > 1/2 so that $z^{-d}$ turns 1 + L at most π/8 a step, and halved where the count turns more than a quarter turn. The phases of the plant's and the law's determinants, which the loop's own solves give, are counted with 1 + L, so their poles cancel, a law's integrator or resonance on the unit circle too, and the closed loop is stable where the count is 0. A Smith predictor's determinant has the loop its primary closes on its own models, so a pole that only the predictor holds is counted too. The walk evaluates the loop at most 32768 times, and a dead time of more than 2²⁰ periods is refused.

## Compare with MATLAB®

Compare with MATLAB®'s allmargin(L) and diskmargin(L), and python-control's `stability_margins`(L), on the loop L at the plant's input.

Compare with MATLAB®'s allmargin(L) on a loop with an `InputDelay`, which reads the delay's phase exactly, and its Stable field.

## References

- "Multivariable Feedback Control" (Skogestad & Postlethwaite, 2005), §2.4 (gain, phase, and delay margins, the peak sensitivity, and the bandwidth ω_B) and §9.3 (loop-at-a-time margins)
- "An Introduction to Disk Margins" (Seiler, Packard & Gahinet, 2020), IEEE Control Systems Magazine 40(5)
- "Feedback Systems" (Åström & Murray, 2008), §9.2 (the Nyquist criterion)
- "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the sampling of a system with a time delay, a fraction of a period among its states

## See also

- `analysis::disk_margin`, `analysis::loop_metrics` for the host's analysis of a loop
