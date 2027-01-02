# design::eso

Designs an extended-state observer (ESO), which estimates a plant's output, its derivatives, and the lumped disturbance on it (model error, load, unknown input).

Header <damp/estimation/eso.hpp>, Category Kalman filters and observers

## Overview

It is the Han–Gao observer for the SISO chain y⁽ⁿ⁾ = f + b₀u, with f the disturbance, and needs no plant matrices $A$, $B$, and $C$. ADRC is this observer plus state feedback that cancels f̂ (see `design::adrc`). The observer also serves on its own, as a differentiator or a disturbance estimate. The result runs on ESO, `ESO obs{res.as<float>()}` or `Law<kRes, T>`. Its `predict` advances the state, `update` corrects it with the measurement, and `step` does both.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kRes = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, kTs); // the spec, then Ts
static constinit ESO obs{kRes.as<float>()};

// The ISR, with the reading and the input applied over the period before it
float tick(float y, float u_applied) {
    obs.step(y, u_applied);            // z = [ŷ, ẏ, f̂]
    return obs.disturbance_estimate(); // f̂ / b₀, in u's units
}
```

## Description

- `design::eso<NX>(spec, Ts);`: Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts.

```cpp
template<size_t NX, typename T, typename... Opts>
constexpr ESOResult<NX, T> design::eso(const ESOSpec<T>& spec, T Ts, const Opts&... opts);
```

The estimate is [ŷ, f̂] for NX = 1 and [ŷ, ẏ, f̂] for NX = 2, with every observer pole at $-\omega_o$. On a plant, `eso(plant, Ts, ESOSpec{…})`, the order and $b_0$ are the plant's. The continuous design's gains β (binomial) are in the result for analysis. Only plant orders NX = 1 and NX = 2 are supported, as in linear ADRC. The observer never divides by b₀. A negative b₀ is a reverse-acting plant, which `design::adrc` takes too, and b₀ = 0 with u = 0 is a plain differentiator of y.

- `design::eso(plant, Ts, spec);`: Designs an extended-state observer of a continuous plant, its order and b₀ the plant's, deployed at Ts.

```cpp
template<typename P, typename Spec, typename... Opts>
constexpr auto design::eso(const P& plant, auto Ts, const Spec& spec = Spec{}, const Opts&... opts);
```

The plant is the chain $y^{(n)} = f + b_0 u$ it acts as: a `StateSpace` of n states, its $b_0 = C A^{n-1} B$, or a `TransferFunction` of relative degree n, its $b_0$ the ratio of the leading coefficients. So the order is deduced, and a `b0` left at 0 in the spec is the plant's; one given is used as given, a deliberate mismatch included. The rest of the plant's dynamics is the disturbance the observer estimates. A plant of another order does not compile.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kMotor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}}; // 20/(s(0.05s + 1)): n = 2, b₀ = 400
constexpr auto res = design::eso(kMotor, kTs, design::ESOSpec{.bandwidth = 40.0});
static constinit ESO obs{res.as<float>()};
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NX` | template argument, `size_t` | The plant's order n: 1 or 2, another does not compile. The observer estimates NX + 1 states. |
| `plant` | `P` | Continuous SISO plant, a `StateSpace` of 1 or 2 states or a `TransferFunction` of relative degree 1 or 2. |
| `Ts` | `T` or the plant's scalar | The runtime's sample period [s], finite and positive. |
| `spec` | `ESOSpec` | `eso<NX>(spec, Ts)`: The observer bandwidth ωo [rad/s] and the plant's high-frequency gain b₀. `eso(plant, Ts, spec)`: `ESOSpec`, its type named: the bandwidth ωo, and `b0` left at 0 for the plant's. |

## Options

It takes no `DisturbanceLimits`, which `design::adrc` takes: clamp `disturbance_estimate()` where you use it. The observer takes the input the plant received, so its estimate does not wind up behind that clamp.

## Output arguments

The design, an `ESOResult`, with β, Φ, Γ, L, and the status.

- `ESOResult`: Holds an extended-state observer design: the continuous gains β and the discrete ESO at Ts.

The runtime ticks $\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1}$, then $\hat z_k = \bar z_k + L (y_k - \bar z_{k,0})$. Use `.as<U>()` to convert to another scalar, such as `double` to `float`.

| Member | Meaning |
| --- | --- |
| `bandwidth` | Observer bandwidth ωo [rad/s], placing all continuous poles at −ωo. |
| `b0` | Plant high-frequency gain b₀ in y⁽ⁿ⁾ = f + b₀u. |
| `beta` | Continuous ESO gains β placing poles at −ωo (for analysis). |
| `Phi` | Discrete ZOH state transition matrix Φ of the integrator chain. |
| `Gamma` | Discrete ZOH input vector Γ applied to the previous command u[k−1]. |
| `L` | Current-estimator innovation gain L on y − z̄₀. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `Ts` | Fixed-rate tick sample period [s]. |

#### Functions

- `error_dynamics();`: Estimation-error dynamics (I − L C)Φ, with all eigenvalues at exp(−ωo·Ts).

```cpp
constexpr Matrix<NX + 1, NX + 1, T> error_dynamics() const;
```

- `to_state_space();`: Returns the observer as a discrete state-space block from [u; y] to the estimate ẑ(k|k): the output's, its derivative's (NX = 2), then the disturbance's.

```cpp
constexpr StateSpace<NX + 1, 2, NX + 1, T> to_state_space() const;
```

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr ESOResult<NX, U> as() const;
```

The result runs as `ESO`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | `eso<NX>(spec, Ts)` | Ts is not finite and positive. This is checked first. |
| `invalid_sample_time` | `eso(plant, Ts, spec)` | Ts is not finite and positive, or the plant is discrete. |
| `invalid_parameter` | `eso<NX>(spec, Ts)` | `bandwidth` is not finite and positive; `b0` is not finite; the product `bandwidth * Ts` is below the machine epsilon of T, where the observer would never correct; or a gain does not fit in T. |
| `invalid_parameter` | `eso(plant, Ts, spec)` | As without a plant, and for a `TransferFunction` with `den[0] = 0`, or a `StateSpace` whose relative degree is below its states (a feedthrough, or $C A^k B \neq 0$ for $k < n - 1$), so that it gives no $b_0$. |
| `non_finite_model` | `eso(plant, Ts, spec)` | An entry of the plant is not finite. |

## Algorithm

The design builds the discrete ESO the runtime ticks (Miklosovic, Radke & Gao, 2006). The ESO's linear dynamics, with A the chain of integrators,

$$
\dot z = A z + B u + \beta (y - C z)
$$

are discretized by ZOH (`discretize`), exact for this model, to $(\Phi, \Gamma)$. The current estimator

$$
\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1},\qquad
   \hat z_k = \bar z_k + L\,(y_k - C \bar z_k)
$$

has error dynamics $(I - L C)\Phi$, and $L$ places all its poles at $\lambda = e^{-\omega_o T_s}$, the image of the continuous poles at $-\omega_o$:

$$
n = 2:\ L = \begin{bmatrix} 1-\lambda^2 \\ (1-\lambda)^2/T_s \end{bmatrix},\qquad
   n = 3:\ L = \begin{bmatrix} 1-\lambda^3 \\ \tfrac{3}{2}(1-\lambda)^2(1+\lambda)/T_s \\
              (1-\lambda)^3/T_s^2 \end{bmatrix}.
$$

The runtime ticks the two equations of the current estimator directly. It forms the innovation $y_k - C \bar z_k$ first, so a large $|y|$ does not cancel inside the disturbance estimate. The poles stay at $e^{-\omega_o T_s}$ for any $\omega_o T_s$. Those of a forward-Euler step of the continuous ESO, $1 - \omega_o T_s$, leave the unit circle for $\omega_o T_s > 2$.

## References

- "From PID to Active Disturbance Rejection Control" (Han, 2009), IEEE Transactions on Industrial Electronics 56(3)
- "Discrete implementation and generalization of the extended state observer" (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains

## See also

- `design::adrc` — this observer plus state feedback that cancels f̂
