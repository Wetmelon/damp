# design::pid

Designs a PID controller from what you know of the plant, or from gains you already have, deployed at `Ts`. The model is a first-order-plus-dead-time fit (`FOPDT`), a relay test's ultimate point (`Ultimate`), or a `StateSpace` or `TransferFunction`. The rule after it turns the model into gains. In place of the model and the rule, `Parallel{.Kp, .Ki, .Kd}` or `Standard{.Kp, .Ti, .Td}` gives the gains. The options set what the rule does not: the limits, the derivative filter, the setpoint weights, and the anti-windup. The scalar type is the model's or the gains', and `Ts` converts to it. Deploy as `Law<kRes, T>` or construct a `PIDController` from the result.

Header <damp/design/pid_design.hpp>, Category PID and single-loop control

## Description

- `design::pid(fopdt, Ts, rule, opts...);`: Tunes a PID by `SIMC` or `AMIGO` on a first-order-plus-dead-time model, deployed at Ts.

```cpp
template<typename T, typename Rule, typename... Opts>
constexpr PIDResult<T> design::pid(const FOPDT<T>& model,
                                   T Ts,
                                   const Rule& rule,
                                   const Opts&... opts);
```

#### Rules

- `SIMC`: on an `FOPDT`.

- `AMIGO`: on an `FOPDT`, or on an `Ultimate` with `.K`.

- `LoopShape`: on a `StateSpace` or `TransferFunction`, with the closed loop certified on the plant. On an `Ultimate` it is the relay autotuner's phase-margin design at the ultimate point.

- `PolePlacement`: on a first- or second-order continuous `StateSpace` or `TransferFunction`. It gives a PI on a first-order plant, and a PD or PID with its filter on a second-order one.

- `Poles`: on a first-order `StateSpace` or `TransferFunction`, exact at `Ts`. Two poles place a PI, three a PID.

A rule that cannot use the model, an option given twice or of another design, and a rule among the options do not compile.

This overload tunes an `FOPDT`, $K e^{-L s} / (\tau s + 1)$, the model a step test fits. The rule is `SIMC`, from the closed-loop time constant $\tau_c$, or `AMIGO`, which gives a PI.

```cpp
constexpr double kTs = 0.5;
constexpr auto kTemp = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
                                   design::ActuatorLimits{.lower = {0.0}, .upper = {100.0}});
constexpr auto kAmigo = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::AMIGO{});
static constinit Law<kTemp, float> heater; // each tick: u = heater.step(r, y);
```

- `design::pid(ultimate, Ts, rule, opts...);`: Tunes a PID from a relay test's ultimate point by `LoopShape` or `AMIGO`, deployed at Ts.

```cpp
template<typename T, typename Rule, typename... Opts>
constexpr PIDResult<T> design::pid(const Ultimate<T>& model,
                                   T Ts,
                                   const Rule& rule,
                                   const Opts&... opts);
```

`LoopShape` moves the measured point $P(j\omega_u) = -1/K_u$ onto the unit circle at $-180^\circ + \text{PM}$ with a PD or a PID. The crossover is the ultimate frequency, so `.wc` stays 0. The loop is not certified, because one point is all of the plant the design has. `AMIGO` recovers the `FOPDT` with that ultimate point and the static gain `.K` (> 0), then applies its PI rule.

```cpp
constexpr double kTs = 0.02;
const auto out = tuner.step(y); // design::RelayAutotuner, Done
const auto res = design::pid(design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, kTs, design::LoopShape{.phase_margin = 45.0});
```

- `design::pid(plant, [Ts,] rule, opts...);`: Tunes a PID by `LoopShape`, `PolePlacement`, or Poles on a continuous state-space plant, deployed at Ts.

```cpp
template<class P, typename Rule, typename... Opts>
constexpr PIDResult<detail::plant_scalar_t<P>> design::pid(
    const P& plant,
    detail::plant_scalar_t<P> Ts,
    const Rule& rule,
    const Opts&... opts);

template<class P, typename Rule, typename... Opts>
    requires(!damp::is_arithmetic_v<Rule>)
constexpr PIDResult<detail::plant_scalar_t<P>> design::pid(
    const P& plant,
    const Rule& rule,
    const Opts&... opts);
```

`LoopShape` fits the plant's frequency response and certifies the closed loop. `PolePlacement` and `Poles` take a plant of the order they place, with no finite zero and `D = 0`. For these two, a plant of another order does not compile. The plant's noise channels (`G`, `H`) are not read.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kLoop = design::pid(plant, kTs, design::LoopShape{.wc = 200.0});        // certified closed loop
constexpr auto kPair = design::pid(plant, kTs, design::PolePlacement{.omega = 200.0}); // 1st- or 2nd-order plant
constexpr auto kZ = design::pid(plant, kTs, design::Poles{-200.0, -200.0});            // 1st-order plant, exact at Ts
```

#### Without `Ts`

Tunes a PID by `LoopShape` or Poles on a discrete plant, deployed at the plant's sample period.

The plant of an outer loop is one: the closed inner loop that `design::close_loop` gives, at the outer loop's period. The design is on the runtime's own sampled law, its backward-Euler integral and backward-difference derivative. So `LoopShape`'s crossover and phase margin are the sampled loop's, the delay of the hold included, and the closed loop is certified at that period. `Poles` still takes s-plane poles, as with `Ts`, and places them on a plant of one state. `SIMC`, `AMIGO`, and `PolePlacement` take a continuous model and do not compile here.

```cpp
constexpr auto kInner = design::close_loop(motor, kCurrent, design::TrackedOutputs{0}, design::MeasuredOutputs{1}, design::InnerTicks{10});
constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
```

- `design::pid(tf, Ts, rule, opts...);`: Tunes a PID by `LoopShape`, `PolePlacement`, or Poles on a continuous transfer function, deployed at Ts.

```cpp
template<size_t NN, size_t ND, typename T, typename Rule, typename... Opts>
constexpr PIDResult<T> design::pid(const TransferFunction<NN, ND, T>& tf,
                                   T Ts,
                                   const Rule& rule,
                                   const Opts&... opts);
```

This is the continuous state-space overload for a transfer function. `LoopShape` takes any proper transfer function with a pole, through its controllable realization. `PolePlacement` takes `{.num = {b₀}, .den = {a₁, a₀}}` or `{.num = {b₀}, .den = {a₂, a₁, a₀}}`, and `Poles` the first of these. A `TransferFunction` has no sample time, so it is read as continuous. It is refused as the state-space overload is, and also where the leading denominator coefficient is 0.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kInertia = design::pid(TransferFunction{.num = {1.0}, .den = {0.05, 0.0, 0.0}}, kTs,
                                      design::PolePlacement{.omega = 8.0, .omega_i = 1.0});
```

- `design::pid(parallel, Ts, opts...);`: Builds a PID from gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr PIDResult<T> design::pid(const Parallel<T>& gains, T Ts, const Opts&... opts);
```

The law's gains are the ones you give. The options add the derivative filter, the setpoint weights, the anti-windup, and the limits. As on every overload, a gain that is not finite, or one whose per-tick coefficient overflows at `Ts`, is refused with `DesignStatus::invalid_parameter`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0, .Kd = 0.02}, kTs,
                                    design::DerivativeFilter{.Tf = 1e-3}, design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});
static constinit Law<kSpeed, float> speed;
```

- `design::pid(standard, Ts, opts...);`: Builds a PID from gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr PIDResult<T> design::pid(const Standard<T>& gains, T Ts, const Opts&... opts);
```

The parallel gains are $K_i = K_p / T_i$ (0 when $T_i = 0$) and $K_d = K_p T_d$. The rest is as on the `Parallel` overload.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSpeed = design::pid(design::Standard{.Kp = 4.0, .Ti = 0.5, .Td = 0.0025}, kTs);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `fopdt` | `FOPDT<T>` | First-order-plus-dead-time plant K·exp(−Ls)/(τs + 1). |
| `ultimate` | `Ultimate<T>` | Relay test's ultimate point K_u and T_u, and the static gain .K for `AMIGO`. |
| `plant` | `P` | With `Ts`: Continuous plant with one input and one output: a `StateSpace` or a linearization. A PID holds no operating point, as its integral finds the point's input. Without `Ts`: Discrete plant with one input and one output: a `StateSpace` with its Ts, or a `ClosedLoopModel`. |
| `tf` | `TransferFunction<NN, ND, T>` | Continuous plant transfer function num(s)/den(s). |
| `parallel` | `Parallel<T>` | Gains Kp, Kᵢ, and K_d. |
| `standard` | `Standard<T>` | Gain Kp, integral time Tᵢ, and derivative time T_d. |
| `Ts` | `T` or the plant's scalar | Controller sample period [s], finite and positive. |
| `rule` | `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles` | `pid(fopdt, Ts, rule, opts...)`: Tuning rule, `SIMC` or `AMIGO`. `pid(ultimate, Ts, rule, opts...)`: Tuning rule, `LoopShape` or `AMIGO`. With `Ts`, `pid(tf, Ts, rule, opts...)`: Tuning rule, `LoopShape`, `PolePlacement`, or Poles. Without `Ts`: Tuning rule, `LoopShape` or Poles. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::pid

Clamps the command `step()` returns, and the integral holds against that clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.

#### On design::pid

Limits the command's rate, and the integral holds against that clamp too.

Read more about ActuatorRateLimits →

### More

- `DerivativeFilter`: Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s).

#### On design::pid

The law's filter with `SIMC`, `Parallel`, and `Standard`. `LoopShape` fits the law with the filter in it, so the delivered loop meets the crossover and the phase margin. `AMIGO` (a PI), `PolePlacement` (which places its own filter pole), and `Poles` (exact for an unfiltered derivative) refuse it at compile time.

Read more about DerivativeFilter →

- `SetpointWeights`: Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y).

#### On design::pid

Both weights replace the rule's, so `PolePlacement`'s `c = 0` becomes the `c` you give, or 1 if you leave it out. On a plant, `LoopShape` raises the crossover so that the reference response keeps the bandwidth of the 1-DOF design. On an `Ultimate` the weights do not move the crossover.

Read more about SetpointWeights →

- `AntiWindup`: Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them.

#### On design::pid

Acts on the integral term I. Its tracking time is `PIDGains::tracking_time`, which `set_gains()` retunes, and its `.limits` clamp I (`PIDLimits::integral`).

Read more about AntiWindup →

## Output arguments

Design result (`PIDResult`) holding the gains, initial limits, and sample period Ts.

| Member | Meaning |
| --- | --- |
| `gains` | The continuous gains: Kp, Kᵢ, K_d, the filter's T_f, the setpoint weights b and c, and the tracking time T_t. |
| `limits` | The limits the law starts with: on the command, on its move, and on the integral term. |
| `Ts` | The sample period of the fixed-rate tick [s]. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

The result runs as `PIDController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. With `Ts`: The plant is discrete. Without `Ts`: The plant is continuous, and needs the overload that takes `Ts`. |
| `invalid_parameter` | An `FOPDT` with `K = 0`, `L < 0` (`L ≤ 0` for `AMIGO`), or `tau ≤ 0`, or a rule's number outside its domain. Also an option's number outside its domain: a `Tf` or a tracking time that is negative or not finite, a setpoint weight that is not finite, or a limit that is not a box. Also a gain that is not finite, or one whose per-tick coefficient (`Ki * Ts`, `Kd / (Ts + Tf)`, `1 / T_t`) overflows. `pid(ultimate, Ts, rule, opts...)`: An `Ultimate` whose `Ku` or `Tu` is not finite and positive, a nonzero `LoopShape` `.wc` on it, or `AMIGO` on one without `K` or with `K * Ku ≤ 1`. With `Ts`: Under `PolePlacement` or `Poles`, a plant with a finite zero, with `D` not 0,, or with no path from u to y. Also a rule's number outside its domain: a `LoopShape` `wc ≤ 0` or a phase margin outside (0°, 180°), a `PolePlacement` `omega ≤ 0` or `zeta ≤ 0`, or a `Poles` pole with Re(s) ≥ 0 or a complex one without its conjugate. Without `Ts`: a `LoopShape` `wc` above 0.99 of the Nyquist frequency π/Ts. `pid(tf, Ts, rule, opts...)`: A transfer function whose leading denominator coefficient is 0. `pid(standard, Ts, opts...)`: `Ti` or `Td` is negative, or a number is not finite. |
| `not_placeable` | `pid(ultimate, Ts, rule, opts...)`: a PI under `LoopShape` at an `Ultimate`, as it cannot add the phase lead the point needs. With `Ts`: `LoopShape` cannot reach the crossover with gains of one sign, or `PolePlacement` needs `Kp ≤ 0`, `Kd < 0`, or `Tf ≤ 0` (the plant is already faster or more damped than the poles you ask for). |
| `not_stabilizable` | `pid(ultimate, Ts, rule, opts...)`: a P under `LoopShape` at an `Ultimate`. It is K_u itself, which puts the loop on the stability boundary. With `Ts`: The loop `LoopShape` fits is not stable on the modes the plant's output shows, or a mode the output does not show grows. A hidden mode that only integrates is not refused, such as the angle behind a speed reading, because the law does not move it. Without `Ts`: The loop `LoopShape` fits is not stable on the modes the plant's output shows, or a mode the output does not show grows. A hidden mode that only integrates is not refused, such as a motor's angle behind a closed current loop whose outer law reads the speed. |
| `not_at_rest` | With `Ts`: A linearization at a point where its model is not at rest. |
| `output_offset` | With `Ts`: A linearization about no operating point whose output at the origin is not 0. |
| `singular` | With `Ts`: Under `LoopShape`, the plant's response at `wc` does not exist or is 0. Under `Poles`, the sampled plant's gain is 0. |
| `bad_weights` | Without `Ts`: An entry of the plant is not finite. |

## Algorithm

`SIMC` sets

$$
K_p = \frac{\tau}{K(\tau_c + L)},\qquad T_i = \min\big(\tau,\, 4(\tau_c + L)\big) .
$$

$\tau_c = L$ is the rule's own choice, tight control with good robustness. A larger $\tau_c$ is slower and more robust. The derivative of its PD or PID, $K_d = K_p L / 2$, is a dead-time heuristic and not part of `SIMC`. `AMIGO` is the PI that Åström and Hägglund fitted to designs which maximize the integral gain under a robustness constraint, $M_s \approx 1.4$.

At the ultimate point, `LoopShape` is the phase-margin design of Åström and Hägglund's relay autotuner. It takes the plant as direct-acting, because a relay test measures only the size of the plant's response. `AMIGO` first recovers the `FOPDT` with the same static gain and ultimate point:

$$
\omega_u = \frac{2\pi}{T_u},\qquad \tau = \frac{\sqrt{(K K_u)^2 - 1}}{\omega_u},\qquad
   L = \frac{\pi - \arctan(\omega_u \tau)}{\omega_u} .
$$

`LoopShape` chooses the law's response at the crossover, with the derivative filter inside the fit:

$$
|C P|(j\omega_c) = 1,\qquad \arg (C P)(j\omega_c) = -180^\circ + \text{PM} .
$$

A PID has $T_i = 4 T_d$. With setpoint weights other than 1, it raises the crossover so that the reference response keeps the −3 dB bandwidth of the 1-DOF design. The gains share one sign, and the sign of the plant's low-frequency gain is tried first. Every pole of the closed loop $1 + C P$ that the output shows is certified to be in the open left half plane (Routh–Hurwitz).

`PolePlacement` matches the closed loop to the pair

$$
s^2 + 2\zeta\omega s + \omega^2 .
$$

On a first-order plant that is a PI. On a second-order plant it is a PD or a PID, with the derivative filter's pole at $-10\omega$ and the integrator's at $-\omega_i$. Keep $\omega$ at about a tenth of the sample rate or below, so that the continuous placement holds at `Ts`.

`Poles` maps the s-plane poles to the z-plane,

$$
z = e^{s T_s},
$$

and matches them against the runtime's own sampled law, its backward-Euler integral and backward-difference derivative, so the placement is exact at `Ts`.

`LoopShape`'s fit is the same, with the law and the plant on the unit circle,

$$
z = e^{j\omega T_s} .
$$

There the integral is $T_s / (1 - z^{-1})$ and the derivative $(1 - z^{-1}) / (T_s + T_f(1 - z^{-1}))$, and a PID keeps $T_i = 4 T_d$. Every eigenvalue of the closed loop that the output shows is checked to be inside the unit circle. A reading is taken before the tick's command, so a feedthrough `D` acts on the command of the tick before.

## Compare with MATLAB®

Compare with MATLAB®'s pidtune(sys, type, wc) for `LoopShape` (`matlab::pidtune`).

Compare with MATLAB®'s c2d(pid(Kp, Ki, Kd, Tf), Ts) (`matlab::pid`, `matlab::c2d`).

Compare with MATLAB®'s c2d(pidstd(Kp, Ti, Td), Ts) (`matlab::pidstd`, `matlab::c2d`).

## References

- "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003), J. Process Control 13(4)
- "Revisiting the Ziegler–Nichols step response method for PID control" (Åström & Hägglund, 2004), J. Process Control 14(6)
- "Advanced PID Control" (Åström & Hägglund, 2006), §7.6 (`AMIGO` PI)
- "Automatic tuning of simple regulators with specifications on phase and amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5)
- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), PD on 1/s²

## Examples

adrc

Position ADRC — the nameplate, the ADRC design the firmware deploys, and the PI-D design the SIL compares it with

pid

Motor speed PI — an FOPDT model from a bump test for each hardware variant, and the SIMC design the firmware deploys

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque
