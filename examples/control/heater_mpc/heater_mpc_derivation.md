# Heater with dead time — MPC with a disturbance model, the dead time in one sample

Read this before forking the sketch. Numbers here match [`heater_mpc_controller.hpp`](heater_mpc_controller.hpp) and [`heater_mpc_sil.cpp`](heater_mpc_sil.cpp).

**What you are looking at.** A 3D-printer hotend: a 40 W heater cartridge in an aluminium block, read by a thermistor. Heat takes about 5 s to travel from the cartridge to the thermistor, and the controller runs every 5 s, so the thermistor reports what the heater did one period ago. The controller is an MPC with a disturbance model with that period of delay in its model. The SIL runs it next to the same MPC designed without the delay, on the same hotend.

---

## The plant: first order plus dead time

Most thermal processes look like a first-order lag behind a pure delay (FOPDT). In degrees above ambient, $`x = T - T_{\mathrm{amb}}`$, with heater power $`P`$:

```math
\tau\,\dot x(t) = -x(t) + K\,P(t-\theta), \qquad G(s) = \frac{K\,e^{-\theta s}}{\tau s + 1}
```

| What | Code | Value | Plain meaning |
| ---- | ---- | ----- | ------------- |
| $`K`$ | `kGain` | 6 °C/W | Steady temperature rise per watt |
| $`\tau`$ | `kTau` | 30 s | How fast the block warms (63 % of a step) |
| $`\theta`$ | `kDeadTime` | 5 s | Heater → thermistor delay |
| $`P_{\max}`$ | `kPmax` | 40 W | Cartridge at full duty; the heater cannot cool |
| $`T_{\mathrm{amb}}`$ | `kAmbient` | 25 °C | Ambient the controller assumes (the SIL's room is 22 °C) |
| $`T_s`$ | `kTs` | 5 s | Control period, so $`\theta = T_s`$ |

Three numbers are enough to fit one from a single open-loop step test: the final rise per watt is $`K`$, the time before anything moves is $`\theta`$, and the time to 63 % after that is $`\tau`$.

---

## Why the delay is in the model

A controller that does not know about the delay sees the temperature still low and keeps heating, although the heat that will close the gap is already in the block. It overshoots, and when it is pushed hard it oscillates: the SIL's no-delay design overshoots by 8 °C on the way up and never settles, swinging about ±10 °C around the setpoint, its power between 12 and 40 W, to the end.

The whole design and runtime:

```cpp
constexpr StateSpace kPlant{.A = {{-1.0 / kTau}}, .B = {{kGain / kTau}}, .C = {{1}}};  // the block, per second
inline constexpr auto kLaw = design::mpc<12, 4>(kPlant, kTs, kCost, kLimits, kNoise, design::InputDisturbance{.walk = 0.05}, design::InputDelay{kDeadTime});
static constinit Law<kLaw, float> law;  // the design's MPC: sizes, estimator and delay state from the design, the filter on its nonzeros; a failed design does not compile
```

The design takes the continuous plant and the period, then the cost, then the options, in any order: the limits (`ActuatorLimits`), the estimator's noise (`KalmanNoise`, so the controller runs from the thermistor reading through a Kalman filter), the disturbance model (`InputDisturbance`, which removes the offset a load leaves, with its random walk) and the dead time (`InputDelay`): `design::mpc<NP, NC>(plant, Ts, cost, limits, noise, disturbance, delay)`, run as `MPC`, whose tick is `step(r, y)`. The weights and the noise are per second, as the plant is, and the design integrates them exactly over the period.

The dead time is one control period, $`\theta = T_s`$, so the power decided now reaches the block only over the next period. The design's model carries the previous command as one delay state, with no approximation: with $`a = e^{-T_s/\tau}`$,

```math
x_{k+1} = a\,x_k + \Gamma_1\,v_{k-1},\qquad \Gamma_1 = K\,(1 - a),
```

and the command $`v_k`$ loads the delay state, $`[x_k;\ v_{k-1}]`$. A dead time shorter than the period, $`0 < \theta < T_s`$, is exact too: within each period the block sees the previous command for $`\theta`$ and the current one for the rest,

```math
x_{k+1} = a\,x_k + \Gamma_0\,v_k + \Gamma_1\,v_{k-1},\qquad
\Gamma_0 = K\bigl(1 - e^{-(T_s-\theta)/\tau}\bigr),\quad
\Gamma_1 = K\,e^{-(T_s-\theta)/\tau}\bigl(1 - e^{-\theta/\tau}\bigr)
```

The delay state is not a guess, the controller sent it, so it carries no process noise. A Padé approximation would instead add a non-minimum-phase zero that is only right at low frequency.

A longer dead time means more delay states, `InputDelay<N>{θ}`, or sampling slower, as here: 5 s is six samples per 30 s time constant, plenty for a thermal plant, and the model stays small. A single loop whose dead time spans many samples is a job for `SmithPredictor`.

---

## The disturbance model: no offset

The MPC predicts the temperature over the next 12 periods (60 s, two time constants) on that model, and picks the next four power moves that keep the temperature on the setpoint with the power near what holds it, subject to $`0 \le P \le P_{\max}`$. Only the first move is applied; next period it plans again from the new measurement.

The weights are per second, the cost of the LQG in [`../heater_lqg/`](../heater_lqg/heater_lqg_derivation.md): `Qy = 1` on the temperature error and R = 0.2 per W² on the power's distance from what holds the setpoint, both integrated over time, and none on the power's moves (`Rdu = 0`). The MPC weighs each signal over its limit's range, 0 … 40 W here, so R in its units is `Ru = R·Pmax² = 320`. With that cost the MPC applies the LQG's power while no limit binds, and the heat-up ends without overshoot. A smaller R, or a weight on the moves alone, leaves the loop a pole on the negative axis: the error changes sign every period, and the heat-up overshoots by 0.4 °C or more. The LQG's derivation says how R sets that pole.

A model is never exact: the room is colder than assumed, and a part-cooling fan switches on halfway through and takes 5 W that nobody measures. A plain MPC would settle with a steady error. A disturbance model (`design::InputDisturbance`) adds a disturbance $`w`$ to the model, entering like the heater power, and lets a Kalman filter estimate it along with the state:

```math
x_{k+1} = A x_k + B (P_k + w_k),\qquad w_{k+1} = w_k
```

The MPC then plans with $`\hat w`$: if the block runs 5 W short, it asks for 5 W more. At steady state the measured temperature must equal the prediction, so the error goes to zero whatever the true loss is. The noise says how much to trust the model (`.Q`, 0.01 °C²/s) and how noisy the thermistor is (`.R`, σ = 0.1 °C per reading), and the disturbance model's `.walk` how fast the loss may drift (0.05 W²/s: about √(0.05 · 60) ≈ 1.7 W in a minute). `.Q` and the walk are densities, which the design integrates over the period; `.R` is the variance of one reading, used as is.

```mermaid
flowchart LR
    R["setpoint"] --> MPC["MPC<br/>(12-period plan, 0 … 40 W)"]
    MPC -->|"P"| H["heater block<br/>K/(τs+1)"]
    H --> D["5 s to the thermistor"]
    D -->|"T"| KF["Kalman filter<br/>on [x; v_{k−1}; ŵ]"]
    MPC -->|"P"| KF
    KF -->|"x̂, ŵ"| MPC
    F["fan: −5 W"] --> H
```

Tick in code: `heater_period(law, setpoint, temperature)`, the same function in the sketch and the SIL, `law.step(setpoint, temperature)` in °C. The model is in degrees above ambient, and the design takes where it sits, `OperatingPoint{.x = {kAmbient}, .u = {0.0}, .y = {kAmbient}}` (`kAtAmbient`): the law takes the reading and the setpoint in °C and forms their distance above ambient itself, and its limits are the cartridge's 0 … 40 W.

---

## Preview: the setpoint known ahead

MATLAB's MPC block takes the reference as a sequence over the horizon, and so does this one: `heater_period(mpc, setpoint_ahead, temperature)` hands in the setpoint over each of the next 12 periods (`SetpointAhead`), the first the period starting now, and the single-setpoint tick is the same call with the value repeated. A print job knows its temperature profile, so the controller can be told about a change before it happens.

The SIL runs the profile 210 °C → 190 °C at 360 s twice with the same delay-aware MPC: told 60 s ahead, and holding the current setpoint. The heater cannot cool, so after a step down all it can do is cut the power and wait for the block to lose heat. Held, the MPC learns of the step at 360 s and its answer reaches the block 5 s later: the dead time alone costs 20 °C for 5 s before the block even starts down. Told ahead, it cuts the power a period and the dead time early, so the temperature ramps down across the step and passes 200 °C, halfway, as the setpoint changes.

| | ∫\|e\| dt over 300 … 480 s |
| --- | --- |
| Setpoint known 60 s ahead | 57 °C·s |
| Setpoint held | 154 °C·s |

What is left with preview is the ramp itself: the block cools a few °C per second, and the power is held over 5 s periods. The control horizon matters once the plan looks ahead: with too few moves and a held tail, the optimizer banks heat before a step down so the lowered tail can coast (with two moves it runs 4 °C over 210 °C before the step and does worse than holding). Four moves of 5 s, 20 s of the 60 s plan, give it room. Plot: `plots/control/heater_mpc_preview.html`. The SIL fails if preview does not cut the error by more than half (the held run pays 100 °C·s for the dead time alone), or if the loop does not land on 190 °C within 0.1 °C.

## What the SIL shows

| Time | What happens |
| ---- | ------------ |
| 0 s | Cold start (22 °C), setpoint 210 °C |
| 240 s | Part-cooling fan on: an unmeasured 5 W heat loss |
| 480 s | End |

| | Heat-up overshoot | Worst error after the fan | Last minute | Power |
| --- | --- | --- | --- | --- |
| MPC on the delayed model | 0.00 °C | 8.5 °C | 0.00 °C | 31.3 … 40 W |
| Same MPC, delay ignored | 8.0 °C | 29.5 °C | 10.5 °C | 11.7 … 40 W |

The SIL integrates the block, `kPlant` in degrees above the true room, with RK4 every 0.1 s under `sim::simulate_sampled`; each law's power reaches it a period after the law decides it. The plot samples it every 0.2 s (25 points per control period) and draws the power as the steps it is held at. The 8.5 °C dip when the fan starts is physics: the law sees the fan a period after it starts and its answer reaches the block after the dead time, and over those 10 s the block falls $`5\,\mathrm{W}\cdot K\,(1 - e^{-10/30}) = 8.5`$ °C on its own.

The SIL fails if either law leaves 0 … 40 W; if the delay-aware law overshoots the heat-up by 0.1 °C (the thermistor's σ) or more, lets the fan's dip run 0.5 °C past those 8.5 °C, or leaves an offset of 0.1 °C or more in the last minute; or if ignoring the delay does not overshoot by more than 2 °C (near 210 °C full power still heats the block by 1.7 °C/s, 8 °C over the period it cannot see). The profile runs add their own checks above.

The ringing is not an MPC trait: any law tuned for the 30 s time constant and blind to the period of dead time does this. The law the MPC reduces to while no limit binds, the LQG with the same cost, disturbance model and the power limit in its design, is [`../heater_lqg/`](../heater_lqg/heater_lqg_derivation.md); on this plant it matches the MPC, since only full power during the heat-up ever binds.

---

## Forking it

- Measure $`K`$, $`\tau`$ and $`\theta`$ from one open-loop step and put them in the nameplate, and the design takes the dead time in seconds, `InputDelay{kDeadTime}`. Keep $`T_s`$ at or above the dead time and well below $`\tau`$, here 5 s against 30 s, and the model stays two states. A dead time longer than that takes `InputDelay<N>` and N more states per input, or, for a single loop spanning many samples, `SmithPredictor`.
- Raise R (`Ru`, over the power's range) for a gentler loop, lower it for a faster one, down to where the loop starts to ring; `Rdu` adds a weight on the power's rate. The weights are per second, so a different `kTs` keeps them; rescale only the horizons, in periods, to the same seconds. The delay-blind design is what rings in the temperature.
- The MPC and filter are designed at compile time (`kLaw`), so the board only runs the tick; the sketch's `Law<kLaw, float>` refuses a failed design at compile time. The law it reduces to, [`../heater_lqg/`](../heater_lqg/heater_lqg_derivation.md), is designed the same way; flash it instead of the MPC when the only constraint is the actuator's own range.
