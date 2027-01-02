# design::adrc

Designs a linear active disturbance rejection controller (ADRC), which estimates everything that acts on a plant besides its own input, and cancels it.

Header <damp/controllers/adrc.hpp>, Category Single-loop control

## Overview

The plant is taken as the chain $y^{(n)} = f + b_0 u$, where $f$, the total disturbance, holds the load, the model's error, and the plant's own dynamics. An extended-state observer (ESO) estimates the output, its derivatives, and $f$, with every pole at $-\omega_o$, and state feedback on that estimate, every pole at $-\omega_c$, cancels $\hat f$. Use it on a plant you know only by its order and its input's gain $b_0$, where a PID would need a model to tune: a constant load leaves no offset, with no integrator. The template argument `NX` is the plant's order; on a plant, `adrc(plant, Ts, ADRCSpec{…})`, the order and $b_0$ are the plant's, and the loop is certified as it runs. Choose $\omega_c$ as the closed loop's bandwidth and $\omega_o$ 3 to 10 times faster; `ADRCSpec` says more. Deploy as `Law<kRes, T>` or `ADRC law{res}`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kAdrc = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, kTs,
                                      design::ActuatorLimits{.lower = -2.5, .upper = 2.5});
static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
```

## Description

- `design::adrc<NX>(spec, Ts, opts...);`: Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts.

```cpp
template<size_t NX, typename T, typename... Opts>
constexpr auto design::adrc(const ADRCSpec<T>& spec, T Ts, const Opts&... opts);
```

The design is `design::state_feedback` on the chain, sampled at `Ts`, with `Poles` at $-\omega_c$, `ObserverPoles` at $-\omega_o$, and an `InputDisturbance`, whose estimate is $\hat f / b_0$: the result is a `StateFeedbackResult`, and its law runs on the same runtime as an LQG, under the name `ADRC`, which takes no other design. `to_state_space()` is the law as a block from [r; y] to u, which `design::close_loop` and the margins close on a plant. The scalar type follows `Ts`, so a braced spec needs no template argument.

A negative $b_0$ is a reverse-acting plant: the gain and the disturbance estimate take its sign, so $y^{(n)} = f - \hat f + u_0$ whatever it is.

- `design::adrc(plant, Ts, spec, opts...);`: Designs a linear ADRC law on a continuous plant, its order and b₀ the plant's, and certifies the loop at Ts.

```cpp
template<typename P, typename Spec, typename... Opts>
constexpr auto design::adrc(const P& plant,
                            auto Ts,
                            const Spec& spec = Spec{},
                            const Opts&... opts);
```

The plant is the chain $y^{(n)} = f + b_0 u$ it acts as: a `StateSpace` of n states, its $b_0 = C A^{n-1} B$, or a `TransferFunction` of relative degree n, its $b_0$ the ratio of the leading coefficients. So the order is deduced, and a `b0` left at 0 in the spec is the plant's; one given is used as given, a deliberate mismatch included. The law is the one the form without a plant designs with that spec, on the chain, and the loop the firmware runs is certified: the plant sampled at `Ts`, behind its delays, closed with the law's tick (`to_state_space()`), every pole that the plant's output shows inside the unit circle. A plant known only by its order and b₀ is the chain itself, the `TransferFunction` $b_0 / s^n$.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kMotor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}}; // 20/(s(0.05s + 1)): n = 2, b₀ = 400
constexpr auto kAdrc = design::adrc(kMotor, kTs, design::ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 50.0},
                                    design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NX` | template argument, `size_t` | Plant order n, at least 1. |
| `plant` | `P` | Continuous SISO plant, a `StateSpace` of n states and relative degree n, or a `TransferFunction` of relative degree n. |
| `Ts` | `T` or `detail::chain_plant_scalar_t<detail::adrc_plant_t<P>>` | Controller sample period [s], finite and positive. |
| `spec` | `ADRCSpec` | `adrc<NX>(spec, Ts, opts...)`: Controller bandwidth ωc [rad/s], observer bandwidth ωo [rad/s], and plant input gain b₀. `adrc(plant, Ts, spec, opts...)`: `ADRCSpec`, its type named: the bandwidths ωc and ωo, and `b0` left at 0 for the plant's. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::adrc

Starts the observer from the output and its derivatives (then the delay states of an `InputDelay` or an `OutputDelay`), and optionally the disturbance estimate, which `reset()` returns to.

Read more about InitialEstimate →

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::adrc

Clamps the command `step()` returns. The observer runs on the clamped command, so its disturbance estimate does not wind up behind the clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::adrc

Limits the command's move, and the observer runs on that clamped command too.

Read more about ActuatorRateLimits →

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.

#### On design::adrc

Bounds the disturbance estimate, in u's units: the most of a load, $f / b_0$, the law leans against.

Read more about DisturbanceLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::adrc

`adrc<NX>(spec, Ts, opts...)`: Designs the law on the chain whose input arrives θ late. The observer carries the commands still on their way, its poles on them at 0.

`adrc(plant, Ts, spec, opts...)`: Designs the law on the chain whose input arrives θ late, and certifies it on the plant behind the same delay.

Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

#### On design::adrc

`adrc<NX>(spec, Ts, opts...)`: Designs the observer on readings that arrive θ late.

`adrc(plant, Ts, spec, opts...)`: Designs the observer on readings that arrive θ late, and certifies the law on the plant whose readings do.

Read more about OutputDelay →

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::adrc

Feeds a measured load forward. Its `B_d` is on the chain's states, the output and its derivatives, so a load $b_d d$ on $y^{(n)}$ is a `B_d` whose last entry is $b_d$; the law takes d before the reading, `step(r, d, y)`.

Read more about MeasuredDisturbance →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::adrc

`adrc<NX>(spec, Ts, opts...)`: The loop's input and output where it works, `{.x = {}, .u, .y}`. The chain is that of the deviations: its states at the point are `[y_op, 0, …, 0]`, and $\hat f$ is 0 where `u_op` holds `y_op`. Without one the observer finds `u_op` itself, as a load of `-u_op`.

`adrc(plant, Ts, spec, opts...)`: As without a plant, the point of the `StateSpace`; a linearization as the plant carries its own.

Read more about OperatingPoint →

### More

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::adrc

Fades the difference between the input given to `track()` and the law's own command.

Read more about Handover →

- `Require`: Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.

#### On design::adrc

Checks the loop's margins on the plant itself, behind its delays (`design::loop_margins(plant, res)`), not on the chain the law is designed on, and returns the result with its `margins` (`WithMargins`).

Read more about Require →

It takes no `MeasurementFilter`: the observer filters the reading itself, at `observer_bandwidth`, and knows no other filter's lag. Behind one, the loop is not the one certified, here or by a `Require`: `design::loop_margins(plant, res, MeasurementFilter{filter})` measures it.

## Output arguments

A `StateFeedbackResult` of the family `LQFamily::adrc`: the gain, the observer, the target that cancels f̂, and the spec it was designed from, `adrc_spec`.

- `StateFeedbackResult`: Holds a state-feedback design: the gain, and the parts the law's options add.

Its shape (`LQShape`) and scalar are the runtime's: `StateFeedback` deduces them from it, and so does the name of its kind, LQR, LQI, LQG, LQGI, or ADRC for `design::adrc`'s (its shape's family, `LQFamily::adrc`), which refuses another kind's. The gain is on the law's state [x; xi]: the plant, then the integrators (NI > 0).

With an operating point (a linearization as the plant, or an `OperatingPoint` option) the gain, the filter, and the target are the deviation model's, and the law works in absolute units: x, y, and `y_ref` in, u out, x − `x_op`, y − `y_op`, and `u_op` + δu formed inside (`StateFeedback`).

With a `MeasuredDisturbance` (NM > 0) the target is the steady state under it: target_d is [x_t; u_t] per unit [d̂; d], the filter's disturbance then the measured one. A regulator's (NZ = 0) holds every output at 0 under d and has no `target_y_ref`. The filter takes d as a known input after u: its model's B is [B, B_d].

A design on a plant whose input arrives late (an `InputDelay`) is on the law's model [x; v(k−1); …; v(k−NID)]: K, S, e, the integrated outputs, the filter's model, and the target cover the delay states. A measured-state runtime holds them, a filter carries them.

| Member | Meaning |
| --- | --- |
| `K` | Feedback gain u = −K·[x; v; ξ] (plant, delay states, integrators): optimal for `LQRCost`, placed for Poles, or a Gain's own. |
| `S` | Riccati solution, positive semidefinite (zero for Poles or a Gain). |
| `e` | Closed-loop poles of the controller model (z-plane when Ts > 0, s-plane when Ts = 0). |
| `success` | True when status is `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the first failure encountered (gain, limits, observer, or target). |
| `Ts` | Sample period [s]: 0 for continuous-time analysis (e in s-plane), > 0 for discrete-time. |
| `estimator` | Observer design result (`ObserverResult`) when `KalmanNoise`, `ObserverPoles`, or `ObserverGain` is provided, else empty `NoEstimator`. |
| `integral` | Integral-action matrices (Ci, Ci·C, Ci·D, step, anti-windup maps), with an `IntegralAction`. |
| `target` | Steady-state target maps from `y_ref` and d to [x_t; u_t], with tracked outputs or a `MeasuredDisturbance` (absolute around an operating point). |
| `tracking_time` | Back-calculation tracking time of the integrators [s], from `AntiWindup::tracking_time` (with an `IntegralAction`; default 0). |
| `fade_time` | Handover fade time constant [s] from `Handover::fade_time` (when Handover is provided). |
| `operating_point` | Operating point (x, u, y) of a design about one (y defaults to C·x + D·u if omitted); the runtime operates in absolute units around it. |
| `reference_map` | Map from y to `y_ref`'s outputs (the target's, or the integrated ones on a measured state): `y_ref` at the point, on a law with `y_ref`. |
| `tracked_map` | Map from what the law reads to the outputs `y_ref` holds: from y through a filter, or from [x; u] on a measured state (E·C and E·D); on a law with `y_ref`. |
| `integrated_entries` | Index into `y_ref` read by each integrator in order (present when `IntegralAction` covers a strict subset of tracked outputs). |
| `adrc_spec` | `design::adrc`'s ωc, ωo, and b₀ as designed, b₀ the plant's where it was left at 0 (an ADRC's result alone). |
| `limits` | Initial runtime limits (actuator, `actuator_rate`, integral, demand, disturbance; default unbounded, the one on a state off). |

#### Functions

- `as<U>();`: Returns the same design in the scalar `U`: `res.as<float>()` for the embedded runtime.

```cpp
template<typename U>
constexpr StateFeedbackResult<Shape, U, Observer::as_t<U>> as() const;
```

- `state_gain();`: Returns K's columns on the plant's states x (NU × NX): u = −`state_gain()`·x − ….

```cpp
constexpr Matrix<NU, NX, T> state_gain() const;
```

- `delay_gain();`: Returns K's columns on the delay states v(k−1) … v(k−NID) of a plant whose input arrives late (an `InputDelay`): the commands sent that have not reached it yet (NU × NID·NU; NID > 0).

```cpp
constexpr Matrix<NU, NID * NU, T> delay_gain() const;
```

- `integral_gain();`: Returns K's columns on the integrators ξ (NU × NI; NI > 0).

```cpp
constexpr Matrix<NU, NI, T> integral_gain() const;
```

- `reference_gain();`: Returns the gain on `y_ref` the target gives, F = T_ur + K·T_xr (no column where the target holds no `y_ref`).

```cpp
constexpr Matrix<NU, NZ, T> reference_gain() const;
```

- `is_stable();`: Returns whether the closed loop is stable: every pole strictly inside the unit circle (Ts > 0), or strictly in the left half plane (Ts = 0). False for a failed design.

```cpp
constexpr bool is_stable() const;
```

- `to_state_space();`: The law as a discrete state-space block from [`y_ref`; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr auto to_state_space() const;
```

The realization of the runtime's tick, by the law's features, `y_ref` the references it takes (kReferences of them, none for a regulator) and y what it reads:

| Law | State | Inputs | Output |
| --- | --- | --- | --- |
| measured state | none | [`y_ref`; x] | u = F `y_ref` − Kx |
| measured state, integrators | ξ | [`y_ref`; x] | u |
| filter | x̂(k\|k) − M·y | [`y_ref`; y] | u |
| filter, disturbance model | [x̂(k\|k); d̂(k\|k)] − M·y | [`y_ref`; y] | u |
| filter, integrators | [x̂(k\|k−1); ξ; `u_prev`] | [`y_ref`; y] | u |
| filter, integrators, disturbance model | [x̂(k\|k−1); d̂(k\|k−1); ξ; `u_prev`] | [`y_ref`; y] | u |

With input delay states, x is the law's model [x; v(k−1); …], the state of the delayed plant the loop closes on. With late readings (an `OutputDelay`) x̂ is the filter's model, their delay states after the law's: the filter carries them and the gain reads none of them, as the runtime's.

With integrators, $u = -K_x x - K_i \xi$ reads the current ξ, then $\xi \leftarrow \xi + h(y_{\mathrm{ref}} - C_i (C x + D u))$ (h = integral.step), the measurement less the feedthrough of the input it was taken under standing in for C x with a filter, and `y_ref` its integrated entries. With a filter it is the current estimator: predict with the last command, the measurement update with the innovation gain M (`ObserverResult::M`), then the law.

A steady-state target folds into the gains. For the outputs it holds at `y_ref` (a `TrackedOutputs`'s, or a disturbance model's) and the estimate d̂ it is $x_t = T_{xr} y_{\mathrm{ref}} + T_{xd} \hat d$ and $u_t = T_{ur} y_{\mathrm{ref}} + T_{ud} \hat d$ (`SteadyStateTargetResult::target_y_ref`, target_d), so the law $u = u_t - K (\hat x - x_t)$ has the reference gain $F = T_{ur} + K T_{xr}$ and, on [x̂; d̂], the gain $[K,\; -(T_{ud} + K T_{xd})] $. The block closes on any plant its y is read from, one with another delay among them. It is the law within its limits: the limits on the command, its move, the integrators, and a state's reference, are not part of it. A measured disturbance (NM > 0) is a feedforward outside it: the block is the law at d = 0, its filter on the plant's inputs alone. About an operating point it is the law in deviations from it: u − `u_op` from `y_ref` and y less their values there.

The result runs as `StateFeedback`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | `adrc<NX>(spec, Ts)` | `Ts` is not finite and positive. |
| `invalid_sample_time` | `adrc(plant, Ts, spec)` | `Ts` is not finite and positive, or the plant is discrete. |
| `invalid_parameter` | `adrc<NX>(spec, Ts)` | `bandwidth` or `observer_bandwidth` is not finite and positive, `b0` is zero, subnormal, or not finite, or a limit is not a box. |
| `invalid_parameter` | `adrc(plant, Ts, spec)` | As without a plant, and for a `TransferFunction` with `den[0] = 0`, or a `StateSpace` whose relative degree is below its states (a feedthrough, or $C A^k B \neq 0$ for $k < n - 1$), so that it gives no $b_0$. |
| `non_finite_model` | `adrc(plant, Ts, spec)` | An entry of the plant is not finite. |
| `not_stabilizable` | `adrc(plant, Ts, spec)` | The law does not hold the plant sampled at `Ts`. |
| `margins_not_met` | `adrc(plant, Ts, spec)` | With a `Require`, the loop on the plant misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |

## Algorithm

The chain's states are the output and its first n − 1 derivatives,

$$
\dot x = \begin{bmatrix} 0 & I \\ 0 & 0 \end{bmatrix} x + \begin{bmatrix} 0 \\ b_0 \end{bmatrix} (u + d),\qquad y = x_1 ,
$$

with $d = f / b_0$ the disturbance in u's units. Sampled with a zero-order hold, the gain K places every pole of $\Phi - \Gamma K$ at $e^{-\omega_c T_s}$, and the observer, a current estimator on $[x; d]$, every pole of its error at $e^{-\omega_o T_s}$, as the discrete ESO of Miklosovic, Radke, and Gao does. The law is $u = -\hat d - K(\hat x - x_t)$, $x_t = [r, 0, \dots, 0]$. For n = 2 at a small $\omega_c T_s$, K tends to the continuous law's $[\omega_c^2, 2\omega_c] / b_0$.

## References

- "From PID to Active Disturbance Rejection Control" (Han, 2009)
- "Discrete implementation and generalization of the extended state observer" (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains

## See also

- `design::state_feedback`, `design::eso`

## Examples

adrc

Position ADRC — the nameplate, the ADRC design the firmware deploys, and the PI-D design the SIL compares it with

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque
