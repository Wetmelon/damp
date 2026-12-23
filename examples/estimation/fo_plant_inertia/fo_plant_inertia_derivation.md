# First-order $`J,b`$ plant — grey-box estimator model

Teaching notes for [`fo_plant_inertia_estimator.hpp`](fo_plant_inertia_estimator.hpp) /
[`fo_plant_inertia_sketch.cpp`](fo_plant_inertia_sketch.cpp) / [`fo_plant_inertia_sil.cpp`](fo_plant_inertia_sil.cpp).
Online identification of mechanical inertia and viscous friction from streaming
$`(\tau, \omega)`$ using `FirstOrderPlantEstimator`, then an application map
to $`J`$ and $`b`$ (`map_mechanical`, not a separate library type).
Design path: `design::first_order_plant_estimator` → `FirstOrderPlantEstimator est{kEst.as<float>()}`, and `design::prbs` → `PRBS excitation{kPrbs.as<float>()}`, their scalars deduced from the designs.

Canonical background: Ljung, *System Identification* (RLS); Åström & Wittenmark, *Adaptive Control*.

---

## Physical plant

Single rotational axis:

```math
J\,\dot\omega + b\,\omega = \tau
```

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`J`$ | `J` (SIL) | $`0.01`$ kg·m² | Inertia |
| $`b`$ | `b` (SIL) | $`0.05`$ N·m·s/rad | Viscous friction |
| $`T_s`$ | `kTs` | $`0.01`$ s | Sample period |
| $`\omega`$ | `y(0)` | — | Angular velocity [rad/s] |
| $`\tau`$ | `torque` | — | Applied torque [N·m] |

First-order form $`\tau_m \dot y + y = K u`$ with $`y = \omega`$, $`u = \tau`$:

```math
K = \frac{1}{b}
,\qquad
\tau_m = \frac{J}{b}
```

(so $`b = 1/K`$ and $`J = \tau_m / K`$ when $`K > 0`$).

The axis is the SIL's: the deploy header knows only the nameplate, the estimator and the excitation. The SIL writes it as a state space, $`x = \omega`$, and discretizes it with the torque held over each period, `discretize(StateSpace{.A = {{-b / J}}, .B = {{1.0 / J}}, .C = {{1.0}}}, kTs)`:

```math
\begin{aligned}
a
&=
\exp\bigl(-b\,T_s / J\bigr)
\\
b_d
&=
\frac{1}{b}\bigl(1 - a\bigr)
\\
\omega[k]
&=
a\,\omega[k-1] + b_d\,\tau[k-1]
\end{aligned}
```

`sim::simulate_discrete` steps it under the sketch's tick.

---

## Estimator model (`FirstOrderPlantEstimator`)

Identifies the grey-box parameters of $`\tau_m\,\dot y + y = K\, u`$ by RLS on the ZOH regression $`y_k = a\,y_{k-1} + b_d\,u_{k-1}`$, then $`\tau_m = -T_s/\ln a`$ and $`K = b_d/(1 - a)`$. Design in the header: `kEst = design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, kTs)`, a memory of $`\tau = 10`$ s ($`\lambda = e^{-T_s/\tau} \approx 0.999`$ per sample at $`T_s = 0.01`$ s) and an initial covariance of $`10^4`$.

Each tick, `est.update(y, u)` takes the speed read now and the torque about to be applied: it pairs them with the previous tick's to form one regression row.

### Excitation

`kPrbs = design::prbs({.amplitude = kTorque, .lfsr_order = kPrbsOrder, .clock_period = kChipTime}, kTs)`: a maximal-length PRBS of $`\pm 0.5`$ N·m, one level every $`0.1`$ s (on the order of $`\tau_m`$), $`2^7 - 1 = 127`$ levels, one period of $`12.7`$ s. `excitation.step()` gives the torque for the next period and 0 once the period is done (`excitation.done()`); the sketch then stops updating and reads J and b.

## Mechanical map (`map_mechanical`)

```math
b_{\mathrm{est}} = 1/K,\qquad J_{\mathrm{est}} = \tau_m / K
```

for a $`K`$ that is finite and positive (`damp::finite_positive`, which a NaN fails under fast-math too) from an estimator that runs (`valid()`); otherwise `valid` is false.

---

## What the SIL checks

The speed readings are exact and the axis is the estimator's own model, discretized the way the regression reads it, so the RLS converges on the axis's $`a`$ and $`b_d`$, and J and b follow exactly. The SIL fails when the estimator gives no J and b after the excitation, or either is more than 1% from the axis's; 1% leaves room for the float regression and what remains of the prior. A tick that pairs the speed with the torque before the one it answers lands 8% and 19% off.

```text
1271 samples (12.7 s) of a ±0.5 N·m PRBS, 127 levels of 0.1 s
First-order plant: K = 20.0001 rad/s per N·m (true 20.0000), τ_m = 0.2000 s (true 0.2000), confidence 0.126
Mechanics: J = 0.01000 kg·m² (true 0.01000), b = 0.05000 N·m·s/rad (true 0.05000)
```

---

## Files

| File | Role |
| ---- | ---- |
| [`fo_plant_inertia_derivation.md`](fo_plant_inertia_derivation.md) | This derivation |
| [`fo_plant_inertia_estimator.hpp`](fo_plant_inertia_estimator.hpp) | Nameplate, the estimator and PRBS designs, `map_mechanical` |
| [`fo_plant_inertia_sketch.cpp`](fo_plant_inertia_sketch.cpp) | Flashable sketch: the PRBS torque out, the speed in, J and b at the end |
| [`fo_plant_inertia_sil.cpp`](fo_plant_inertia_sil.cpp) | The axis under the sketch's identification, checked |
| `inc/damp/identification/parameter_estimation.hpp` | `FirstOrderPlantEstimator` |
| `inc/damp/identification/rls.hpp` | Underlying RLS |
| `inc/damp/identification/excitation/prbs.hpp` | `design::prbs`, `PRBS` |
