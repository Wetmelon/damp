# Discretization

Discretizes a plant (c2d), resamples a discrete one (d2d), or converts one back to continuous time (d2c), with input and output delays as delay states and Tustin pre-warping.

Header <damp/systems/discretization.hpp>, Category LTI models

## Overview

A design samples a continuous plant itself: give it the plant and `kTs`, `design::state_feedback(plant, kTs, …)`, and it discretizes the plant, its cost, its noise, and its delays together and exactly. Call `discretize` yourself for the sampled model: to check its poles, to simulate it in a SIL, or to design on a discrete model with a weight on the delay states.

#### Example

```cpp
// A DC motor's speed: x = [current, speed], u = voltage, y = speed
constexpr double     kTs = 0.001; // [s]
constexpr StateSpace motor{.A = {{-200.0, -2.0}, {50.0, -1.0}}, .B = {{100.0}, {0.0}}, .C = {{0.0, 1.0}}};
constexpr auto       sampled = discretize(motor, kTs); // ZOH: exact for a voltage held over each period
static_assert(sampled.success);
constexpr auto tustin = discretize(motor, kTs, DiscretizationMethod::Tustin);
constexpr auto slower = resample(*sampled, 4.0 * kTs); // the same motor sampled at 4 ms
constexpr auto back = undiscretize(*sampled);           // the motor again, to rounding
```

Which call for which job:

- `discretize(sys, kTs)`: the continuous plant held over each period (ZOH), exact for a command from a DAC or a PWM; `DiscretizationMethod::Tustin` maps a continuous filter or compensator and keeps its stability, pre-warped to be exact at one frequency; `ForwardEuler` only for a comparison with a hand-written Euler step.

- `discretize(sys, kTs, design::InputDelay<N>{θ})` and `design::OutputDelay`: the plant with a dead time, as delay states, exact for a held command, with no Padé approximation.

- `resample(sys, Ts)`: a discrete model at another rate, such as an identified one.

- `undiscretize(sys)`: the continuous model a discrete one samples (d2c), to read its physical rates or to design at another rate.

- `upsample<L>(sys)`, `fractional_delay<N>(θ, Ts)`: a model at L times the rate, and an all-pass delay of a fraction of a sample.

`discretize`, `resample`, and `undiscretize` return a `DiscretizationResult`, which reads like an optional (`*r`, `r->A`, `if (r)`) and says in `status` why a model was refused.

## DiscretizationResult

Holds a discretized, resampled, or undiscretized model with its status, and reads like an optional.

`*r`, `r->A`, `r.value()`, `r.has_value()`, and `if (r)` read it as they read a `damp::optional`, so code that needs only the model is unchanged; `status` names the cause when the model is refused. A refused result holds the zero model: `*r` returns it, and `value()` does not compile when constant-evaluated and returns the zero model at run time, as Damp's optional does: nothing faults.

| Field | Type | Meaning |
| --- | --- | --- |
| `sys` | `value_type` | The model (zero when refused). |
| `success` | `bool` | status == `DesignStatus::ok`. |
| `status` | `design::DesignStatus` | ok, or why the model was refused. |

- `has_value();`: True when the model was produced (success).

```cpp
constexpr bool has_value() const;
```

- `operator*();`: The model (the zero model when refused).

```cpp
constexpr value_type& operator*();
```

- `operator->();`: Member access to the model: `r->A`.

```cpp
constexpr value_type* operator->();
```

- `value();`: The model; a failed result does not compile when constant-evaluated, and is the zero model at run time.

```cpp
constexpr value_type& value();
```

## DiscretizationMethod

Names the map from a continuous model to a discrete one: ZOH, Tustin, or forward Euler.

| Value | Meaning |
| --- | --- |
| `ForwardEuler` | Explicit Euler: Ad = I + ATs (first-order, simple, low overhead). |
| `ZOH` | Zero-Order Hold: Ad = e^(ATs), exact for piecewise-constant inputs. |
| `Tustin` | Bilinear transform: s → (2/Ts)(z−1)/(z+1), preserves stability; pre-warp with discretize's last argument. |

## Functions

- `discretize(sys, sampling_time, method, prewarp_frequency);`: Discretizes a continuous model at a sample time, by ZOH (the default), Tustin, or forward Euler.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T sampling_time,
    DiscretizationMethod method = DiscretizationMethod::ZOH,
    T prewarp_frequency = T{0});
```

Converts $\dot x = Ax + Bu$ to $x[k+1] = A_d x[k] + B_d u[k] $. A model already discrete at `sampling_time` is returned unchanged; `resample` changes the rate of a discrete model.

```cpp
constexpr double     kTs = 0.01; // [s]
constexpr StateSpace plant{.A = {{0.0, 1.0}, {-4.0, -0.4}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr auto       zoh = discretize(plant, kTs);
constexpr auto       warped = discretize(plant, kTs, DiscretizationMethod::Tustin, 2.0); // exact at 2 rad/s
```

Tustin warps the frequency axis: `prewarp_frequency` ω₀ > 0 makes the discrete response exact at ω₀. The other methods ignore it.

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous-time state-space model (`Ts` = 0). |
| `sampling_time` | Desired sampling period [s], finite and positive. |
| `method` | Discretization method (`ForwardEuler`, ZOH, or Tustin). |
| `prewarp_frequency` | [rad/s] Tustin pre-warp frequency; 0 (default) for the plain bilinear map. |

Returns: The discrete model and its status, read like an optional (`*r`, `r->A`, `if (r)`).

#### Errors

- `invalid_sample_time`: `sampling_time` is not finite and positive, or `sys` is discrete at another sample time, or its Ts is negative or not finite.

- `non_finite_model`: an entry of the model is not finite.

- `singular`: Tustin's bilinear factor $I - A T_s/2$ is singular. There is no silent fallback to ZOH.

- `invalid_parameter`: ω₀ is negative or not finite, or ω₀Ts ≥ π.

- `not_converged`: the discrete model overflows, an unstable mode growing past the range of T within one period.

Note

Compare with MATLAB®'s c2d(sys, Ts, method) and c2dOptions('PrewarpFrequency', w0).

#### References

- "Feedback Control of Dynamic Systems" (Franklin et al., 2015), Chapter 8

- `resample(sys, sampling_time);`: Resamples a model discretized by ZOH at a new sample time (d2d).

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> resample(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T sampling_time);
```

A model discretized by ZOH at $T_s$ is the exponential of its continuous parent, $M = \exp\!\left(\left[\begin{smallmatrix} A_c & B_c \\ 0 & 0 \end{smallmatrix}\right] T_s\right)
   = \left[\begin{smallmatrix} A & B \\ 0 & I \end{smallmatrix}\right] $, so the same plant held at $T_s'$ is $M^{T_s'/T_s}$. An integer ratio (slower rate) is a plain matrix power and always exists. Any other ratio goes through the principal logarithm (the d2c step), which needs A free of eigenvalues on the closed negative real axis: a mode at z ≤ 0 has no continuous parent, and is refused. The noise input G is resampled with B (held, as in discretize); C, D, and H do not depend on the rate.

| Argument | Meaning |
| --- | --- |
| `sys` | Discrete model (Ts > 0), discretized by ZOH. |
| `sampling_time` | New sample time [s], finite and positive. |

Returns: The model at the new rate and its status, read like an optional (`*r`, `r->A`, `if (r)`).

#### Errors

- `invalid_sample_time`: `sys` is not discrete, or the new sample time is not finite and positive.

- `non_finite_model`: an entry of the model is not finite.

- `not_converged`: a ratio that is not a whole number has no real logarithm: the matrix logarithm fails or does not reach a finite real parent.

Note

Compare with MATLAB®'s d2d(sys, Ts) (ZOH method); `matlab::d2d` is the alias.

#### References

- "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978)
- "Functions of Matrices: Theory and Computation" (Higham, 2008), §11 (logarithm)

- `undiscretize(sys, method, prewarp_frequency);`: Converts a discrete model back to the continuous one it samples.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> undiscretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    DiscretizationMethod method = DiscretizationMethod::ZOH,
    T prewarp_frequency = T{0});
```

The inverse of `discretize`: the continuous model (Ts = 0) whose discretization at `sys.Ts` by `method` is `sys`. ZOH, the default, takes the principal matrix logarithm of the sampled model. It exists when no eigenvalue of A is on the closed negative real axis: a mode at z ≤ 0 has no continuous parent. Tustin inverts the bilinear map, pre-warped at the same frequency as the discretization, which needs no eigenvalue of A at z = −1. `ForwardEuler` takes (A − I)/Ts. The noise input G maps as B does; C, D, and H carry over, but for Tustin, which maps C and D back too.

```cpp
constexpr StateSpace kPlant{.A = {{0.0, 1.0}, {-4.0, -0.4}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr auto       kSampled = discretize(kPlant, kTs);
const auto           back = undiscretize(*kSampled); // kPlant, to rounding
```

| Argument | Meaning |
| --- | --- |
| `sys` | Discrete model, Ts finite and positive. |
| `method` | The discretization to invert: ZOH (default), `ForwardEuler`, or Tustin. |
| `prewarp_frequency` | [rad/s] Tustin pre-warp frequency the model was discretized with; 0 (default) for none. |

Returns: The continuous model and its status, read like an optional (`*r`, `r->A`, `if (r)`).

#### Errors

- `invalid_sample_time`: `sys` is not discrete, its Ts not finite and positive.

- `non_finite_model`: an entry of the model is not finite.

- `not_converged`: the ZOH logarithm fails (an eigenvalue of A at z ≤ 0, or a Schur form that does not converge), or the continuous model overflows.

- `singular`: I + A is singular, for Tustin.

- `invalid_parameter`: ω₀ is negative or not finite, or ω₀Ts ≥ π.

Note

Compare with MATLAB®'s d2c(sysd, method) and d2cOptions('PrewarpFrequency', w0); `matlab::d2c` is the alias.

#### References

- "Functions of Matrices: Theory and Computation" (Higham, 2008), §11 (logarithm)
- "Feedback Control of Dynamic Systems" (Franklin et al., 2015), Chapter 8

- `upsample<L>(sys);`: Upsamples a discrete model by a whole factor L, sys(z) → sys(zᴸ) at Ts / L.

```cpp
template<size_t L, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
    requires(L >= 1)
constexpr StateSpace<NX * L, NU, NY, T, NW, NV> upsample(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

The result runs `L` times faster and holds the original response between its samples by substituting $z^L$ for $z$: its impulse response is the original one with L − 1 zeros between samples. The realization chains L copies of the state, $\xi_1^+ = A \xi_L + B u$, $\xi_{i+1}^+ = \xi_i$, $y = C \xi_L + D u$, so the order is L·NX; G enters with B, on the first copy only. Exact, with no matrix function and no failure mode. `sys` must be discrete: a continuous model (Ts = 0) gives a result that models nothing.

| Argument | Meaning |
| --- | --- |
| `sys` | Discrete model (Ts > 0). |

Returns: Model of order L·NX at sample time sys.Ts / L.

Note

Compare with MATLAB®'s upsample(sys, L); `matlab::upsample` is the alias.

- `fractional_delay<N>(delay, sampling_time);`: Approximates a delay of a fraction of a sample by an all-pass filter of order N (Thiran), z⁻ᴰ for D = delay / Ts.

```cpp
template<size_t N, typename T>
    requires(N >= 1)
constexpr damp::optional<TransferFunction<N + 1, N + 1, T>> fractional_delay(
    T delay,
    T sampling_time);
```

The all-pass

$$
H(z) = \frac{a_N + a_{N-1} z^{-1} + \dots + z^{-N}}{1 + a_1 z^{-1} + \dots + a_N z^{-N}},\qquad
   a_k = (-1)^k \binom{N}{k} \prod_{n=0}^{N} \frac{D - N + n}{D - N + k + n}
$$

has unit gain at every frequency and a group delay that is maximally flat at DC, where it equals D exactly. It is stable for D > N − 1; the usual choice is N = ⌈D⌉, so the filter spends its N samples on the delay itself. A whole D = N gives the pure delay z⁻ᴺ.

The result is a transfer function in z, highest power first as `TransferFunction` stores it (den = {1, a_1, …, a_N}, MATLAB® thiran's den); realize it with `to_state_space` and set Ts for a model.

| Argument | Meaning |
| --- | --- |
| `delay` | Delay to approximate [s], ≥ 0. |
| `sampling_time` | Sample time [s], finite and positive. |

Returns: The all-pass H(z), or an empty optional where D = delay / Ts is not finite or D ≤ N − 1 (an unstable filter).

Note

Compare with MATLAB®'s thiran(tau, Ts), which picks N = ⌈tau/Ts⌉; `matlab::thiran` is the alias, with N a template argument.

#### References

- "Recursive digital filters with maximally flat group delay" (Thiran, 1971), IEEE Trans. Circuit Theory 18(6), https://doi.org/10.1109/TCT.1971.1083363
- "Splitting the Unit Delay" (Laakso, Välimäki, Karjalainen & Laine, 1996), IEEE Signal Processing Magazine 13(1) (all-pass fractional delay)

- `discretize(StateSpace<NX, NU, NY, T, NW, NV> sys, T sampling_time, InputDelay<N, S> delay, DiscretizationMethod method);`: Discretizes a plant with an input delay of up to N samples, as NX + N·NU states whatever the delay.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t N = 1, typename S = T>
constexpr DiscretizationResult<NX + (N * NU), NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T sampling_time,
    design::InputDelay<N, S> delay,
    DiscretizationMethod method = DiscretizationMethod::ZOH);
```

The model carries the delay θ = d·Ts + τ (0 ≤ τ < Ts) in N delay states: within each period the plant holds v(k−d−1) until τ, then v(k−d), so

$$
x_{k+1} = \Phi x_k + \Gamma_0 v_{k-d} + \Gamma_1 v_{k-d-1},\qquad
   \Gamma_0 = \int_0^{T_s-\tau} e^{A\eta}\,d\eta\,B,\quad
   \Gamma_1 = e^{A(T_s-\tau)} \int_0^{\tau} e^{A\eta}\,d\eta\,B,
$$

exact for a held input (no Padé approximation): $\Gamma_1 = 0$ and $\Gamma_0 = \Gamma$ for a whole number of samples. With one delay per input (`InputDelay<N, ColVec<NU>>`), each input's column of Γ₀ and Γ₁ uses its own d and τ. A fraction of a sample needs ZOH and a continuous plant; whole samples work with any `method` and on a model that is already discrete (same Ts). A delay shorter than N samples leaves the last delay states unread.

G is not delayed: a physical disturbance in G of the continuous plant (a load force, friction) gets its exact ZOH entry on the plant states, the B_d that `design::PlantDisturbance` takes from it.

```cpp
constexpr double kTs = 2.0;
constexpr double kTsFast = 0.01;
constexpr auto model = discretize(plant, kTs, design::InputDelay{1.4});     // NX + NU states
constexpr auto longer = discretize(plant, kTs, design::InputDelay<3>{5.4}); // NX + 3·NU states
constexpr auto each = discretize(plant2, kTsFast, design::InputDelay<3, ColVec<2>>{{0.012, 0.025}}); // a delay per input
```

The model has the same type for any delay up to N samples; design on it like any plant: `design::mpc<NP, NC>(model, design::MPCCost{…})`, with NP long enough for a command to land (`design::mpc` refuses one too short). A state weight covers the delay states, none on them: `design::LQRCost{.Q = blkdiag(Q, Matrix<N * NU, N * NU>{}), .R = R}`. A law that measures its state reads [x; u(k−1); …; u(k−N)], the inputs it applied; a filter estimates the delay states like any other state. The sampled LQ designs (`design::state_feedback`) and `design::kalman` take the continuous plant and the delay instead, `design::state_feedback(plant, Ts, cost, noise, design::InputDelay<N>{θ})`: the plant's cost and noise, discretized exactly on this model, and a law that holds the delay states itself or a filter that carries them. A filter placed on this model as a plant, `design::observer(model, design::ObserverPoles{p, …})`, needs every delay state read, and A pins NU of the delay-state poles at 0, one per input. It places a pole at most NY times, so with more delay states than that put the other delay-state poles near 0 but apart (1e-3, 2e-3, …), or give the continuous plant and the delay, `design::observer(plant, Ts, design::ObserverPoles{p, …}, design::InputDelay<N>{θ})`, which places the delay states at 0 itself, or use `design::kalman`.

Returns: The model and its status, read like an optional (`*r`, `r->A`, `if (r)`).

#### Errors

- `invalid_sample_time`: Ts is not finite and positive, a discrete model's Ts differs, or a fraction of a sample is asked of a discrete model.

- `invalid_parameter`: a delay is negative, not finite, or longer than N samples, or a fraction of a sample is asked of a method other than ZOH.

- Otherwise the status of the plain `discretize` step, run at Ts for a fraction of a sample too.

Note

Compare with MATLAB®'s c2d on a model with `InputDelay`, then absorbDelay.

#### References

- "Digital Control of Dynamic Systems" (Franklin, Powell, Workman, 1998), §4.3.3

- `discretize(StateSpace<NX, NU, NY, T, NW, NV> sys, T sampling_time, OutputDelay<N, S> delay, DiscretizationMethod method);`: Discretizes a plant with a measurement delay of up to N samples, as NX + N·NY states whatever the delay.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t N = 1, typename S = T>
constexpr DiscretizationResult<NX + (N * NY), NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T sampling_time,
    design::OutputDelay<N, S> delay,
    DiscretizationMethod method = DiscretizationMethod::ZOH);
```

The reading that arrives at sample k is the one taken θ = d·Ts + τ earlier (0 ≤ τ < Ts), $y_k = C\,x(t_k - \theta) + D\,u(t_k - \theta)$. The first delay state loads the reading taken $s = T_s - \tau$ into each period ($s = 0$ for a whole number of samples),

$$
z_{1,k+1} = C e^{A s} x_k + \Big(C \int_0^{s} e^{A\eta}\,d\eta\,B + D\Big) u_k
             + C \int_0^{s} e^{A\eta}\,d\eta\,G\, w_k ,
$$

each delay state after it loads the one before, $z_{m,k+1} = z_{m-1,k}$, and the model reads $y_k = z_{d+1,k}$ (a fraction) or $z_{d,k}$ (whole samples) plus H v. That is exact for a held input and for the noise held over each period, the convention of discretize's G; a whole-sample delay state holds $C x + D u$ at a sample instant and takes no noise of its own. With one delay per output (`OutputDelay<N, ColVec<NY>>`), each output has its own s and delay state; an output with no delay reads the plant directly. A fraction of a sample needs ZOH and a continuous plant; whole samples work with any `method` and on a model already discrete.

A filter on this model (`design::kalman`, `KalmanFilter`, an LQG design's) estimates the current state from the late readings; the delay states are observable through y. A state weight covers the delay states, none on them: `{.Q = blkdiag(Q, Matrix<N * NY, N * NY>{}), .R = R}`. MPC predicts the delayed output, and `design::mpc` and `suggest_mpc_horizon` count its dead time like an input delay's. A filter placed on this model as a plant, `design::observer(model, design::ObserverPoles{p, …})`, needs every delay state read, and A pins NY of the delay-state poles at 0, one per output (nothing in A reads the oldest delay state); place the others freely.

```cpp
constexpr double kTs = 0.01;
constexpr auto late = discretize(plant, kTs, design::OutputDelay{0.004});                 // NX + NY states
constexpr auto camera = discretize(plant, kTs, design::OutputDelay<3, ColVec<2>>{{0.0, 0.025}});
```

Returns: The model and its status, read like an optional (`*r`, `r->A`, `if (r)`).

#### Errors

As `discretize` with an `InputDelay`, for the output delays.

Note

Compare with MATLAB®'s c2d on a model with `OutputDelay`, then absorbDelay.

#### References

- "Computer-Controlled Systems: Theory and Design" (Åström & Wittenmark, 1997), ch. 2 (sampling a system with a time delay)

- `discretize(sys, sampling_time, input_delay, output_delay, method);`: Discretizes a plant with an input delay of up to NID samples and a measurement delay of up to NOD, as NX + NID·NU + NOD·NY states: [x; input delay states; output delay states].

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0, size_t NID = 1, typename SI = T, size_t NOD = 1, typename SO = T>
constexpr DiscretizationResult<NX + (NID * NU) + (NOD * NY), NU, NY, T, NW, NV> discretize(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T sampling_time,
    design::InputDelay<NID, SI> input_delay,
    design::OutputDelay<NOD, SO> output_delay,
    DiscretizationMethod method = DiscretizationMethod::ZOH);
```

The two `discretize` overloads at once: the plant moves as with `InputDelay`, and each reading loaded into the output delay states sees the inputs the plant held when it was taken. Its errors are those of the two overloads.

```cpp
constexpr double kTs = 0.01;
constexpr auto model = discretize(plant, kTs, design::InputDelay{0.004}, design::OutputDelay<2>{0.015});
```

Returns: The model and its status, read like an optional (`*r`, `r->A`, `if (r)`).

Note

Compare with MATLAB®'s c2d on a model with `InputDelay` and `OutputDelay`, then absorbDelay.

## References

- "Feedback Control of Dynamic Systems" (Franklin et al., 2015), Chapter 8
