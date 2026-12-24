# design::adrc

Designs a linear active disturbance rejection controller (ADRC), which estimates everything that acts on a first- or second-order plant besides its own input, and cancels it. The plant is taken as the chain $y^{(n)} = f + b_0 u$, where $f$, the total disturbance, holds the load, the model's error, and the plant's own dynamics. An extended-state observer (ESO) estimates the output, its derivative, and $f$, and a PD law on that estimate, with bandwidth $\omega_c$, cancels $\hat f$. The observer is the one `design::eso` gives, with its poles at $-\omega_o$. Use it on a plant you know only by its order and its input's gain $b_0$, where a PID would need a model to tune: a constant load leaves no offset, with no integrator. The template argument `NX` is the plant's order; on a plant, `adrc(plant, Ts, ADRCGains{…})`, the order and $b_0$ are the plant's, and the loop is certified as it runs. Choose $\omega_c$ as the closed loop's bandwidth and $\omega_o$ 3 to 10 times faster; `ADRCGains` says more. Deploy as `Law<kRes, T>` or construct an `ADRCController` from the result.

Header <damp/controllers/adrc.hpp>, Category Classical SISO

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kAdrc = design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 1.0}, kTs,
                                      design::ActuatorLimits{.lower = {-2.5}, .upper = {2.5}});
static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
```

## Description

- `design::adrc<NX>(gains, Ts, opts...);`: Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts.

```cpp
template<size_t NX, typename T, typename... Opts>
constexpr ADRCResult<NX, T> design::adrc(const ADRCGains<T>& gains, T Ts, const Opts&... opts);
```

Only plant orders `NX = 1` and `NX = 2` are supported, as in typical linear ADRC toolboxes and MATLAB®'s discrete ADRC. The scalar type follows `Ts`, so braced gains need no template argument. An option other than one `ActuatorLimits` and one `ActuatorRateLimits`, each on one input, does not compile.

A negative $b_0$ is a reverse-acting plant. The law divides the PD law's output $u_0$ by it, $u = (u_0 - \hat f)/b_0$, so $y^{(n)} = f - \hat f + u_0$ whatever its sign. The ESO never divides by $b_0$, and takes a negative one as `design::eso` does.

- `design::adrc(plant, Ts, gains, opts...);`: Designs a linear ADRC law on a continuous plant, its order and b₀ the plant's, and certifies the loop at Ts.

```cpp
template<typename P, typename Spec, typename... Opts>
constexpr auto design::adrc(const P& plant,
                            auto Ts,
                            const Spec& gains = Spec{},
                            const Opts&... opts);
```

The plant is the chain $y^{(n)} = f + b_0 u$ it acts as: a `StateSpace` of n states, its $b_0 = C A^{n-1} B$, or a `TransferFunction` of relative degree n, its $b_0$ the ratio of the leading coefficients. So the order is deduced, and a `b0` left at 0 in the gains is the plant's; one given is used as given, a deliberate mismatch included. The law is the one the form without a plant designs with those gains, and the loop the firmware runs is certified: the plant sampled at `Ts`, closed with the law's tick (`ADRCResult::to_state_space`), every pole that the plant's output shows inside the unit circle. A plant of another order does not compile.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kMotor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}}; // 20/(s(0.05s + 1)): n = 2, b₀ = 400
constexpr auto kAdrc = design::adrc(kMotor, kTs, design::ADRCGains{.wc = 10.0, .wo = 50.0},
                                    design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});
static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NX` | template argument, `size_t` | Plant order n (1 or 2; other values do not compile). |
| `plant` | `P` | Continuous SISO plant, a `StateSpace` of 1 or 2 states or a `TransferFunction` of relative degree 1 or 2. |
| `Ts` | `ADRCGains` | Controller sample period [s], finite and positive. |
| `gains` | `ADRCGains<T>` or `Spec` | `adrc<NX>(gains, Ts, opts...)`: Controller bandwidth ωc [rad/s], observer bandwidth ωo [rad/s], and plant input gain b₀. `adrc(plant, Ts, gains, opts...)`: `ADRCGains`, its type named: the bandwidths ωc and ωo, and `b0` left at 0 for the plant's. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::adrc

Clamps the command `step()` returns. The ESO runs on the clamped command, so its disturbance estimate does not wind up behind the clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::adrc

Limits the command's rate, and the ESO runs on that clamped command too.

Read more about ActuatorRateLimits →

## Output arguments

Design result (`ADRCResult`) holding the bandwidths, PD gains, discrete ESO matrices, initial limits, and sample period Ts.

- `ADRCResult`: Holds an ADRC design deployed at a sample period: the bandwidths, the PD gains, the ESO's matrices, the limits the law starts with, and Ts.

Holds the bandwidths and the plant gain, the PD law's gains they give, and the discrete ESO the runtime ticks: $\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1}$ and $\hat z_k = \bar z_k + L(y_k - \bar z_{k,0})$. The continuous ESO gains $\beta$ are for continuous-time analysis (`to_continuous_state_space()`, `to_continuous_transfer_function()`). Call `.as<U>()` to convert to another scalar type.

| Member | Meaning |
| --- | --- |
| `gains` | Controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀. |
| `beta` | Continuous ESO gains β, its poles at −ωo, for analysis. |
| `Kp` | PD proportional gain, before the tick divides by b₀: ωc for NX = 1, ωc² for NX = 2. |
| `Kd` | PD derivative gain, before the tick divides by b₀: 0 for NX = 1, 2·ωc for NX = 2. |
| `Phi` | State matrix Φ of the discrete (ZOH) ESO. |
| `Gamma` | Input vector Γ of the discrete (ZOH) ESO, on the previous command. |
| `L` | Current-estimator gain L of the discrete ESO, on the innovation: the reading less the predicted output. |
| `limits` | Initial limits on the command and command rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr ADRCResult<NX, U> as() const;
```

- `as_eso();`: The observer this law ticks: `design::eso` of the same ωo, b₀, and T_s.

```cpp
constexpr ESOResult<NX, T> as_eso() const;
```

- `to_state_space();`: The law as a discrete state-space block from [r; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr StateSpace<NX + 1, 2, 1, T> to_state_space() const;
```

The runtime's tick: the ESO as a current estimator, then the PD law on its estimate less f̂, over b₀. The state is ẑ(k|k) − L·y. The limits are not part of it. A failed design is the zero system.

- `to_continuous_state_space_2dof();`: Continuous linear ADRC as a 2-DOF compensator: u from [r; y].

```cpp
constexpr StateSpace<NX + 1, 2, 1, T> to_continuous_state_space_2dof() const;
```

Continuous ESO + PD (unsaturated). State is the ESO [ẑ₁, (ẑ₂,) f̂]. Failed designs return a zero system.

- `to_continuous_state_space();`: SISO loop map C(s) = −U/Y at r = 0.

```cpp
constexpr StateSpace<NX + 1, 1, 1, T> to_continuous_state_space() const;
```

Unity-negative-feedback convention (as a PID, a lead-lag, or a PR): u = C(s)(r − y). Bode / `series` / `feedback` consume this map.

- `to_continuous_transfer_function();`: Transfer function of `to_continuous_state_space` (Leverrier).

```cpp
constexpr TransferFunction<NX + 2, NX + 2, T> to_continuous_transfer_function() const;
```

NX = 1: C(s) = (K_p β₂ + (K_p β₁ + β₂)s) / (b₀ s (s + β₁ + K_p)).

The result runs as `ADRCController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `adrc<NX>(gains, Ts, opts...)`: `Ts` is not finite and positive. `adrc(plant, Ts, gains, opts...)`: `Ts` is not finite and positive, or the plant is discrete. |
| `invalid_parameter` | `adrc<NX>(gains, Ts, opts...)`: `wc` or `wo` is not finite and positive, `b0` is zero, subnormal, or not finite, or an `ActuatorLimits` or `ActuatorRateLimits` is not a box. Also where `design::eso` refuses the observer: `wo * Ts` is below the machine epsilon of `T`, where the observer would never correct, or its gains do not fit in `T`. A refused design has zero gains, so the runtime cannot divide by an invalid `b0`. `adrc(plant, Ts, gains, opts...)`: As without a plant, and for a `TransferFunction` with `den[0] = 0`, or a `StateSpace` whose relative degree is below its states (a feedthrough, or $C A^k B \neq 0$ for $k < n - 1$), so that it gives no $b_0$. |
| `non_finite_model` | An entry of the plant is not finite. |
| `not_stabilizable` | The law does not hold the plant sampled at `Ts`. |

## Algorithm

The PD gains are stored before the division by b₀, which the runtime's law does:

$$
u = \frac{u_0 - \hat f}{b_0},\qquad
   K_p = \omega_c,\; K_d = 0 \;\; (n = 1),\qquad K_p = \omega_c^2,\; K_d = 2\omega_c \;\; (n = 2) .
$$

The runtime's ESO is the discrete one of Miklosovic, Radke, and Gao. It is the ESO's linear dynamics discretized by ZOH, in current-estimator form,

$$
\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1},\qquad \hat z_k = \bar z_k + L\,(y_k - \bar z_{k,0}),
$$

with its poles at $e^{-\omega_o T_s}$, the image of the continuous design's poles at $-\omega_o$.

## References

- "From PID to Active Disturbance Rejection Control" (Han, 2009)
- "Discrete implementation and generalization of the extended state observer" (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains

## See also

- `design::eso` — the observer this law ticks

## Examples

adrc

Position ADRC — the nameplate, the ADRC design the firmware deploys, and the PI-D design the SIL compares it with

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque
