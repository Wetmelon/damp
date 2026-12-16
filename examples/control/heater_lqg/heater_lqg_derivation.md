# Heater with dead time — LQG with a disturbance model, the dead time in one sample

The fewest lines that design and step an LQG with a disturbance model on a plant with a transport delay. The physics, the fitted numbers and the delay handling are in [`../heater_mpc/`](../heater_mpc/heater_mpc_derivation.md); this folder is the same hotend under the law that MPC reduces to while no limit binds. Numbers here match [`heater_lqg_controller.hpp`](heater_lqg_controller.hpp) and [`heater_lqg_sil.cpp`](heater_lqg_sil.cpp).

---

## The law

Take the horizon away from the MPC and what is left is an LQG with a disturbance model: an LQR on the same model with the same cost, the same disturbance-augmented Kalman filter, and a steady-state target computed from the estimated heat loss $`\hat w`$ so that $`y \to y_{\mathrm{ref}}`$ under it (run as `LQG`). It is the law the MPC applies whenever no constraint is active.

```cpp
constexpr StateSpace kPlant{.A = {{-1.0 / kTau}}, .B = {{kGain / kTau}}, .C = {{1}}};  // the block, per second
inline constexpr auto kLaw = design::state_feedback(kPlant, kTs, design::LQRCost{.Q = 1.0, .R = 0.2},
                                                    design::KalmanNoise{.Q = 0.01, .R = 0.01},
                                                    design::InputDisturbance{.walk = 0.05}, design::InputDelay{kDeadTime},
                                                    design::ActuatorLimits{.lower = {0.0}, .upper = {kPmax}});
static constinit Law<kLaw, float> law;  // the design's LQG: gains, filter, delay state and limit constants of the type
```

`kPlant` is the continuous block. The design samples it at `kTs` with the dead time as an option: the power decided now reaches the block over the next period, so the law's model is the block temperature and one delay state, the power of the last period, which the filter carries. The delay state is not a guess, the law sent it, so it takes no process noise.

Everything is per second, as the plant is, and the design integrates it exactly over the period: `Q` weights the temperature error and `R` the power's distance from what holds the setpoint, both integrated over time, the process noise `.Q` is the model's error on the block, 0.01 °C²/s, and the input disturbance's `.walk` how fast the unknown heat loss may drift, 0.05 W²/s. The measurement noise `.R` is per reading, the thermistor's variance as the firmware samples it (σ = 0.1 °C). They mean the same at another `kTs`.

**Choosing R.** On this model the LQ law feeds back the temperature the power already sent will produce, one period ahead, and its loop has two poles: the delay state's at 0 and $`a - \Gamma_1 k`$, with $`a = e^{-T_s/\tau}`$, $`\Gamma_1 = K(1 - a)`$ and $`k`$ the gain on that prediction. R sets that second pole. At R = 0.2 it sits at +0.03, so after the dead time the temperature reaches the setpoint in about one period and stays: the fastest response that does not ring. Below about 0.17 the law asks for more than one period can give and the pole goes negative: at R = 0.02 it is at −0.22, the error changes sign every period, and the heat-up overshoots by 0.34 °C. The cost integrates the temperature over each period, the error between the samples included, while the power already sent is acting on it; a cost on the samples alone needs about a tenth of the weight for the same loop: R = 0.2 per second is the loop a per-period design had at R = 0.02.

**The limit.** `ActuatorLimits` is an option of the design, so the law clamps its power to $`0 \le P \le P_{\max}`$ and its filter runs on the clamped power; without that the filter would believe in heat that never went in and the estimate of $`w`$ would wind up during the heat-up. There is no clamp or `back_calculate` around the tick.

Tick in code: `heater_period(law, setpoint, temperature)`, the same function in the sketch and the SIL. It is the °C boundary: the law works in degrees above the assumed ambient, so it returns `law.step(setpoint - kAmbient, temperature - kAmbient)`.

The control period is the dead time, 5 s, so one delay state holds it. A longer dead time means more delay states, `InputDelay<N>{θ}`, or sampling slower, which a 30 s thermal plant tolerates (six samples per time constant) and which keeps the model small; a dead time of many samples on a single loop is a job for `SmithPredictor`. θ can be any value up to `N * kTs`, a value fitted at commissioning, say; the law's type is the same for all of them.

---

## What the SIL shows

The block, `kPlant` in degrees above the true room, integrated with RK4 every 0.1 s under `sim::simulate_sampled`, with its true 5 s transport delay (`design::InputDelay{kDeadTime}`, given to the simulation as to the design), a room 3 °C colder than the controller assumes, and a 5 W part-cooling fan from 240 s. The sketch's `Law<kLaw, float>` ticks every 5 s. Cold start to 210 °C.

| Heat-up overshoot | Worst error after the fan | Last-minute error under the fan | Power |
| --- | --- | --- | --- |
| 0.00 °C | 8.48 °C | 0.000 °C | 31.3 … 40 W |

The heat-up holds the heater at 40 W for the first 45 s and ends without overshoot. The 8.5 °C dip when the fan starts is physics: the law sees the fan a period after it starts and its answer reaches the block after the dead time, and over those 10 s the block falls $`5\,\mathrm{W}\cdot K\,(1 - e^{-10/30}) = 8.5`$ °C on its own. On this plant the clamped LQG matches the MPC of `heater_mpc/`: only full power during the heat-up ever binds, and a clamp with the filter on the applied power handles that one constraint as well as the QP. The MPC earns its keep where constraints bind during normal operation, where there are several of them, or where the setpoint is known ahead.

The SIL fails if the heat-up does not reach full power, if the power leaves 0 … 40 W, on an overshoot above 0.1 °C (the thermistor's σ), on a dip under the fan more than 0.5 °C past the 8.5 °C no law can prevent, or on an offset above 0.1 °C in the last minute.

A second run reads the thermistor through `sim::noisy` with the σ the design's `KalmanNoise` states, `kSensorStd` = 0.1 °C. Over the two minutes before the fan the block stays within 0.2 °C rms of the setpoint and the power moves 0.47 W a tick on average. Deadbeat on the raw reading would answer 0.1 °C with $`0.1 / (K(1 - e^{-T_s/\tau})) = 0.11`$ W; the law corrects the temperature it predicts past the dead time and the heat loss it estimates from the same innovation, about four times that. The SIL fails outside 0.1 … 0.7 W a tick: a change that trusts the readings more shows there before it shows in the temperature.

`plots/control/heater_lqg.csv` has that run's trace, every signal at every integration step.

---

## Forking it

- Put the fitted $`K`$, $`\tau`$, $`\theta`$ and $`T_s`$ in the nameplate; the design takes the dead time in seconds, `InputDelay{kDeadTime}`, as long as it is at most `kTs`; past that, `InputDelay<N>` holds up to `N * kTs`. The law's type follows.
- The weights and the noise are per second, so a different `kTs` keeps them. R trades speed for gentleness; at this period, below about 0.17 the loop starts to ring.
- A trajectory to track rather than a setpoint to hold is the `step({}, x_ref, u_ref, y)` form: `x_ref` is the block temperature along it, `u_ref` the power (the delay state's reference too), and `y_ref = {}` because the reference point carries the trajectory.
