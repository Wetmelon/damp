# A joint's inertia and load, online — EKF model

Teaching notes for [`joint_inertia_estimator.hpp`](joint_inertia_estimator.hpp) / [`joint_inertia_sketch.cpp`](joint_inertia_sketch.cpp) / [`joint_inertia_sil.cpp`](joint_inertia_sil.cpp).
An `ExtendedKalmanFilter` reads a motor's encoder and estimates its angle, its speed, the load and friction as one disturbance, and the joint's inertia, at 1 kHz in float.
Deploy path: the model `JointModel<float>`, the density `kQc`, and the start `kX0`, `kP0` → `static constinit ExtendedKalmanFilter ekf{JointModel<float>{}, kTs, {.Q = kQc.as<float>()}, design::InitialEstimate{kX0}, design::InitialCovariance{.P0 = kP0}}`, its sizes and scalar deduced from the model.

Canonical background: Simon, *Optimal State Estimation* (2006), ch. 13 (the EKF, and parameters estimated as states).

---

## The joint

One rotational axis, driven by the current loop's $`i_q`$:

```math
J\,\dot\omega = K_t(T)\,i_q - b\,\omega - \tau_c\,\frac{\omega}{\sqrt{\omega^2 + \omega_s^2}} - \tau_L
```

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`T_s`$ | `kTs` | 1 ms | Sample period |
| $`K_t`$ | `kKt` | 0.1 N·m/A at 25 °C | Torque constant, the nameplate's |
| | `kKtTempco` | −0.12 %/K | $`K_t`$'s change with the magnets' temperature (NdFeB) |
| $`J`$ | `kJNameplate` | 1.5·10⁻⁴ kg·m² | The rotor's inertia: the filter's start |
| $`J`$ | (SIL) | 2·10⁻⁴, then 3·10⁻⁴ kg·m² | The joint as built, then with a payload |
| $`b`$, $`\tau_c`$, $`\omega_s`$ | (SIL) | 10⁻³ N·m·s/rad, 2·10⁻³ N·m, 0.05 rad/s | Viscous and Coulomb friction, the Coulomb term smoothed |
| $`\tau_L`$ | (SIL) | 0.01 N·m from 5 s | The load |
| | `kCountsPerTurn` | 16384 | A 14-bit encoder |

The filter knows $`K_t`$ at 25 °C and its temperature coefficient, and nothing of the friction, the load, or the joint's inertia beyond its range `kJMin` to `kJMax`.

## The model: a parameter as a state

The state is $`x = (\theta, \omega, a_d, \gamma)`$, with $`\gamma = K_t(25\,°\mathrm{C})/J`$ and $`a_d`$ a disturbance acceleration that takes the load and all the friction. The input is $`u = (i_q, s)`$, with $`s = K_t(T)/K_t(25\,°\mathrm{C})`$:

```math
\dot\theta = \omega, \qquad
\dot\omega = \gamma\, s\, i_q + a_d, \qquad
\dot a_d = w_d, \qquad
\dot\gamma = w_\gamma
```

- **A parameter is a state whose row of $`f`$ is 0.** $`\gamma`$ does not change in the model: only its noise $`w_\gamma`$ moves it, a random walk of density $`q_\gamma`$. The density sets how fast the estimate can follow a real change (below).
- **The load is a state too**, a random walk of density $`q_d`$. The friction goes into it as well: the model has no friction term, so $`a_d = -(b\,\omega + \tau_c\,\mathrm{sgn}\,\omega + \tau_L)/J`$, and `load_torque` reads $`-\hat J\,\hat a_d`$, the load and the friction at the shaft.
- **A known parameter that varies goes in through $`u`$.** The winding warms, and $`K_t`$ falls with it. The filter's `model()` is const, so the model cannot hold a $`K_t`$ the firmware updates. The scale $`s`$ is the second input instead, and `predict(u)` passes it to $`f`$ every tick (`kt_scale(read_winding_temperature())`). $`\gamma`$ then stays the inertia's alone.
- **$`\gamma`$, not $`J`$.** $`J`$ divides in the model; its inverse multiplies, so the model is linear in the state with $`u`$ known, and $`J = K_t/\gamma`$ is read out once (`inertia`).

`JointModel::jacobian` gives $`A = \partial f/\partial x`$, so the filter takes no central differences:

```math
A = \begin{bmatrix} 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & s\,i_q \\ 0 & 0 & 0 & 0 \\ 0 & 0 & 0 & 0 \end{bmatrix}
```

The encoder reads $`y = \theta`$, $`C = [1\ 0\ 0\ 0]`$. `Encoder::jacobian` returns it as a `PatternMatrix`, so the update multiplies by its one nonzero only.

## Noise and the start

The process noise is a density on $`\dot x`$, as `design::kalman` reads one on a continuous plant (`kQc`):

| Row | Density | Why |
| --- | ------- | --- |
| $`\dot\theta`$ | 0 | $`\dot\theta = \omega`$ exactly |
| $`\dot\omega`$ | $`(\gamma\,\sigma_i)^2\,T_s`$ | The current loop holds $`i_q`$ to 5 mA (1σ) about its command, white at $`T_s`$ |
| $`\dot a_d`$ | $`q_d = 10^4`$ (rad/s³)²/Hz | `kLoadWalk` |
| $`\dot\gamma`$ | $`q_\gamma = 100`$ (rad/s²/A)²/Hz | `kGammaWalk` |

Each reading's variance is the encoder's quantization, a count squared over 12 (`kAngleVariance`, about $`1.2\cdot10^{-8}`$ rad²).

The start is the rotor's own inertia, $`\gamma_0 = K_t/J_\text{nameplate}`$, with a 1σ of half of it; the joint's real $`\gamma`$ is 33 % lower. The load starts at 0 with a 1σ of 100 rad/s².

## Excitation: when $`\gamma`$ is observable

$`\gamma`$ enters only as $`\gamma\,s\,i_q`$, beside $`a_d`$. With $`i_q`$ constant the two are one acceleration, and only their sum is observable: the filter cannot tell a heavier joint from more load. $`\gamma`$ is observable only while the torque changes faster than $`a_d`$ may wander.

The filter's $`a_d`$ follows the encoder with a bandwidth set by $`q_d`$ against the reading's noise density $`r = R\,T_s`$, about $`\omega_d \approx (q_d/r)^{1/6} \approx 300`$ rad/s here. Within that time $`a_d`$ may walk by $`\sigma_a \approx \sqrt{q_d/\omega_d} \approx 6`$ rad/s². A current step $`\Delta i`$ changes the acceleration by $`\gamma\,s\,\Delta i`$ at once, so each step resolves $`\gamma`$ to about $`\sigma_a/\Delta i`$. Between steps $`\gamma`$ walks by $`q_\gamma`$, so with $`N`$ steps a second, the estimate settles near

```math
\sigma_\gamma \approx \sqrt{\frac{\sqrt{q_\gamma}\,\sigma_a}{\Delta i\,\sqrt N}},
\qquad
\tau_\gamma \approx \frac{\sigma_\gamma}{\sqrt{q_\gamma}}
```

With the SIL's square wave, $`\Delta i = 0.8`$ A ten times a second, that is about 5 rad/s²/A (1 % of $`\gamma`$) and a time constant of about half a second.

That is the trade between $`q_d`$ and $`q_\gamma`$:

- A larger $`q_\gamma`$ follows a change in the inertia faster, and moves $`\hat\gamma`$ more on every innovation.
- A larger $`q_d`$ follows the load faster, and gives each current step less to say about $`\gamma`$.
- $`q_d`$ must still cover what $`a_d`$ really does: the Coulomb friction flips by $`2\tau_c/J`$ (20 rad/s²) each time the speed reverses, within a few ms. A $`q_d`$ too small for that leaves part of the flip to $`\gamma`$, which then wanders with the friction. In the SIL, a $`q_d`$ of 10³ doubles $`\hat J`$'s error.

The SIL holds the current still from 8 s to 12 s. $`P_{\gamma\gamma}`$ grows there by $`q_\gamma`$ a second, and the estimate must not move: with no current step, an innovation is the load's, and it moves $`\hat\gamma`$ only through the covariance between the two, which the steps before have kept small.

## A bound on a parameter

`hold_gamma_bounds` clamps $`\hat\gamma`$ into $`[K_t/J_\text{max}, K_t/J_\text{min}]`$ with `set_state`, after the update and before the prediction. A $`\hat\gamma`$ at or below 0, which a wild start or a bad reading can give, would read as an infinite or negative inertia, and would flip the sign of the input's effect in the next prediction. The covariance is kept: the clamp moves the estimate, not what the filter knows of it.

#532's innovation gate would fit just before it: a reading whose innovation is far outside its covariance (an encoder glitch) is refused rather than taken.

## A forecast

`forecast<K>(ekf, u)` takes the filter by value and predicts the copy $`K`$ times with $`u`$ held. It returns the state and its covariance $`K`$ ticks ahead, and the running filter is not touched. The firmware can use it to ask where the joint will be at the end of a move or a dead time, with its 1σ, at the cost of $`K`$ predictions. The SIL forecasts 25 ms ahead, from the edge of a square wave, and checks the truth falls within 3σ of it there.

## Floating point

The angle grows without bound on a joint that turns. In float, at $`10^3`$ rad an ulp is $`6\cdot10^{-5}`$ rad, a sixth of a count, and at $`10^4`$ rad it is $`10^{-3}`$ rad, more than two counts. A joint that spins for hours keeps $`\hat\theta`$ near 0. The firmware keeps the encoder's count as an unsigned integer and an origin beside it, and `encoder_angle(count, origin)` gives the reading from their difference, taken in counts, so the counter's wrap and the origin cost float nothing. `rebase_turns(ekf, origin)`, between updates as the bound on $`\gamma`$, takes whole turns off $`\hat\theta`$ (`set_state`) and as many turns of counts off the origin once $`\lvert\hat\theta\rvert`$ passes `kRebaseAngle`, 64 turns, where an ulp is a twelfth of a count. The covariance does not change: a shift of the frame moves no uncertainty. The SIL spins the joint past $`10^4`$ rad and checks that $`\hat\theta`$ stays within a count of the angle in its frame.

## Its cost, and the two-time-scale alternative

Each tick runs an update (the Carlson row on the factor, the PatternMatrix's one nonzero) and a prediction (four evaluations of $`f`$, $`A`$, the transition's series, and a Householder triangularization of the $`4 \times 8`$ factor). On the host at -O2 that is about 270 ns a tick, against 9 ns for the alternative below. On a Cortex-M7 at -O2 the EKF's tick is 900 instructions, the alternative's 160.

The alternative splits the time scales. A constant-gain Kalman filter on $`(\theta, \omega, a_d)`$, designed at compile time, runs at 1 kHz with $`\hat\gamma\,s\,i_q`$ as its acceleration input; $`a_d`$ is its input disturbance:

```cpp
inline constexpr StateSpace kAxis{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
inline constexpr auto kFast = design::kalman(kAxis, kTs, design::KalmanNoise{.Q = Matrix{{0.0, 0.0}, {0.0, kQc(1, 1)}}, .R = Matrix{{kAngleVariance}}},
                                             design::InputDisturbance{.walk = Matrix{{kLoadWalk}}});
static constinit Law<kFast, float> fast;
// each tick: const auto x = fast.step(ColVec{angle}, ColVec{gamma_hat * s * iq});  // x[2] is a_d
```

With a wrong $`\hat\gamma`$, the fast filter's $`\hat a_d`$ carries $`(\gamma - \hat\gamma)\,s\,i_q`$ on top of the load. A slow `RLS<2>` at 100 Hz regresses $`\hat a_d`$ on $`(s\,i_q, 1)`$ and gives the correction to $`\hat\gamma`$ and the load. Run at 100 Hz, its update adds about 1 ns to each fast tick on the host, so the pair costs under a twentieth of the EKF.

What it gives up: the fast filter's gain is fixed for one $`\gamma`$, and the regression reads $`\hat a_d`$ through the fast filter's lag, so the slow loop has to be several times slower than the fast one, and it needs its own care for excitation. The EKF weighs both in one covariance and follows a change of inertia in half a second.

The model is linear in the state with $`i_q`$ known: only $`A`$ changes, and it is strictly upper triangular, so $`\Phi = I + A T_s + \tfrac12 A^2 T_s^2`$ exactly. A `KalmanFilter` that took a run-time $`A`$ (#526) would run this filter without the RK4 step and the series, at a fraction of the EKF's cost. The mechanical estimators of #473 are the library's side of the same observer.

---

## SIL: a joint with friction, a load step, and a payload

The SIL integrates the joint in double with RK4 at a quarter of $`T_s`$, quantizes its angle to the encoder's counts, and ticks the sketch's filter, in float, on them: the update, the clamp, and the prediction with the current commanded for the next period. The current loop adds its 5 mA of white noise, and the winding warms from 25 °C to 85 °C over the first 20 s ($`s`$ from 1 to 0.928), then holds.

| Time | The current | The joint |
| ---- | ----------- | --------- |
| 0–5 s | ±0.4 A square wave at 5 Hz | $`J = 2\cdot10^{-4}`$ |
| 5 s | | the load comes on, 0.01 N·m |
| 5.5–8 s | the square wave about 0.1 A, which holds the load | |
| 8–12 s | 0.2 A, constant | spins up to about 7 rad/s |
| 12–20 s | the square wave about 0.1 A | the payload: $`J = 3\cdot10^{-4}`$ |
| 20–100 s | the square wave about 2 A | spins at about 170 rad/s, $`1.4\cdot10^4`$ rad in all |

A second filter ticks beside it, told $`s = 1`$ always. The SIL writes `plots/estimation/joint_inertia.html`: $`\hat J`$ of both filters against $`J`$, the load estimate $`-\hat J\,\hat a_d`$ against the load and the friction, and $`\hat\theta`$, re-based.

### What the SIL checks

| Check | Band | Why |
| ----- | ---- | --- |
| $`\hat J`$ from 3 s to the load step, and from 1 s after it to 8 s | 5 % of $`J`$ | About 2 % on this run: $`\sigma_\gamma`$ is about 1 %, and the friction leaks a little into it |
| $`\hat\gamma`$ from 8 s to 12 s, at constant current | moves by at most 2 % | Not observable there: the estimate must hold |
| $`\hat J`$ from 13 s on | 5 % of the payload's $`J`$ | The walk of $`\gamma`$ follows a 50 % change of inertia in under half a second |
| The load's step in $`-\hat J\,\hat a_d`$ | 10 % of $`\tau_L`$ | Averaged over the second before the step and the second before 8 s |
| The forecast, 25 ms ahead from 4 s | 3σ of its own covariance, on $`\theta`$ and $`\omega`$; the running filter untouched | The copy predicts as the filter would |
| The filter told $`s = 1`$ | ends more than 4 % off at 20 s | The scenario has to test the input: $`K_t`$ falls 7 % |
| The spin, 20 s to 100 s | past $`10^4`$ rad, $`\hat\theta`$ re-based and within half a turn past `kRebaseAngle` | The re-base runs |
| $`\hat\theta`$, predicted to each sample, from 21 s on | 2 counts of the angle in its frame | About 0.8 counts: float keeps its resolution |
| $`\hat J`$ from 21 s on | 5 % of $`J`$ | About 3 % on this run, the square wave still exciting $`\gamma`$ |

```text
Forecast from 4.0 s, 25 ms ahead: θ off by -7.4e-04 rad (1σ 4.2e-03), ω by +9.2e-02 rad/s (1σ 3.4e-01); the running filter untouched

Ĵ off by at most 1.8 % from 3 s to the load step, 1.8 % from 1 s after it to the constant current
The load step: τ̂_L +0.0000 N·m before, +0.0098 after, a step of 0.0098 (truth 0.0100)
At constant current, from 8 s to 12 s: γ̂ moves by at most 0.56 %
With the payload: Ĵ within 5 % of J 0.40 s after it, off by at most 2.4 % from 13 s on; at the end 3.031e-04 kg·m² (truth 3.0e-04)
Told K_t holds at its nameplate, the same filter ends at 3.263e-04 kg·m², 8.8 % off (the winding at 85 °C: s = 0.928)
The spin, from 20 s to 100 s: 1.39e+04 rad in all, θ̂ re-based 34 times and never past 402 rad; θ̂ off by at most 0.83 counts, Ĵ by at most 3.0 %
```

---

## Files

| File | Role |
| ---- | ---- |
| [`joint_inertia_derivation.md`](joint_inertia_derivation.md) | This derivation |
| [`joint_inertia_estimator.hpp`](joint_inertia_estimator.hpp) | Nameplate, the model and the encoder's reading, the noise, the start, the bound on $`\gamma`$, the re-base by whole turns, the forecast |
| [`joint_inertia_sketch.cpp`](joint_inertia_sketch.cpp) | Flashable sketch: the encoder, the temperature, and the current in; $`J`$ and the load out |
| [`joint_inertia_sil.cpp`](joint_inertia_sil.cpp) | The joint under the sketch's filter, checked |
| `inc/damp/estimation/ekf.hpp` | `ExtendedKalmanFilter` |
