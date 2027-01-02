# Adaptive control

Controllers for a plant that changes: schedule the gains on a speed or a pressure you measure, or estimate the plant while it runs and design the controller again.

## Overview

One design holds for one plant. When a payload, a speed, or a temperature moves the plant far from its model, the law's gains have to move too. Which way fits depends on whether you can measure what changes.

| What changes the plant | What to use |
| --- | --- |
| A variable you measure, such as a speed or a pressure | `design::schedule`: a design at each point of a grid, all made ahead |
| Something you do not measure, such as a payload | `design::adaptive`: the design made again, on a model estimated while the loop runs |
| The plant's own state, on a nonlinear plant | `design::adaptive`, on the plant linearized again where it is |

The law of a schedule takes the variable with `set_schedule(p)` before its `step`. It interpolates the gains of a PID, an LQ law, or a filter, and the command stays continuous as they move. Two MPCs have no design between them, so a table of `design::mpc` runs the one nearest.

`design::adaptive` takes your design as a function of the plant, and its law makes the design again when you call `set_plant(plant)`, with a model linearized or identified at run time. The limits in force, the last command, and the estimates stay, and a plant whose design fails changes nothing.

An adaptive law needs a model to follow. These find one while the loop runs:

| What you want | What to run | Where it goes |
| --- | --- | --- |
| A gain and a time constant that drift in service | `FirstOrderPlantEstimator` | Its `model()` to `design::pid` |
| Masses, frictions, and other physical parameters of a plant with several states, inputs, or outputs, that change in service | `design::parameter_estimator`, on the function that makes the model of them | Its `parameters()` to `set_plant` on a `design::adaptive` law, designed on the same function |
| To know when the plant has moved, and when to apply an estimate | A `ParameterDriftMonitor`, and an `AdaptationGate` | `set_plant` on a `design::adaptive` law, or `set_gains` with a design of your own |

An `AdaptationGate` stands between an estimate and the law. Call it once a period. It allows a set of parameters that is confident, within the largest step you expect, settled, and worth a new design. The settled rule matters after a step of a parameter, such as a payload: on the way to the new value the confidence is high already, and each value between is wrong.

An estimate is only as good as the loop's motion: a constant command at steady state says nothing about the plant. Check `valid()`, which says the estimate is physically plausible, and `confidence()` before you act on one. Without motion an estimate can also drift: at rest a loop's command carries little but the reading's noise. A `design::adaptive` law that followed it would be designed for a plant that is not there. `examples/control/adaptive_cart/` shows it on a mass, and the gate that keeps it out of the law.

A load that the model leaves out reads as a parameter, and no less confidently than the right one: a slope or a dry friction reads as mass. Give `design::parameter_estimator` an `InputDisturbance` beside its `ParameterWalk`, and it estimates the load too. The law keeps the plain model, as its integrator takes the load up.

A model fitted to a test, before the loop runs, is under System identification.

## Example

```cpp
// A motor's speed loop on a load whose inertia J [kg·m²] changes: u = the torque [N·m], y = the speed [rad/s],
// J·dω/dt = u − b·ω. One function gives the model of its parameters p = [J, b], in the scalar of p.
constexpr double kTs = 1e-3; // [s]
constexpr auto   kLoad = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return StateSpace<1, 1, 1, T>{.A = {{-p[1] / p[0]}}, .B = {{T{1} / p[0]}}, .C = {{T{1}}}};
};

// And one gives the design: a PI that crosses at 50 rad/s whatever the load
constexpr design::ActuatorLimits kTorque{.lower = -2.0, .upper = 2.0};
constexpr auto                   kDesign = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return design::pid(kLoad(p), static_cast<T>(kTs), design::LoopShape{.crossover = 50.0, .mode = PIDMode::PI}, kTorque);
};

// Where the change is measured, a table of designs. A reel's inertia follows from its radius, here from 0.1 to 0.3 m.
constexpr auto                     kReel = design::schedule({0.1, 0.2, 0.3}, [](double r) { return kDesign(ColVec{0.002 + 2.0 * r * r * r * r, 0.01}); });
static constinit Law<kReel, float> reel; // the table in flash

float reel_tick(float radius, float speed_ref, float speed) {
    return reel.set_schedule(radius) ? reel.step(speed_ref, speed) : 0.0F; // refused: a radius that is not finite
}

// Where it is not, the design again on an estimate. The estimator runs on the same model. Its walk lets J drift by
// 3e-4 kg·m² in 1 s, and b by 1e-3. The gate says when an estimate is worth a new design.
constexpr ColVec kEmpty{0.002, 0.01};
constexpr auto   kLoop = design::adaptive(kEmpty, kDesign);
constexpr auto   kFit = design::parameter_estimator(
    kLoad, kEmpty, kTs, design::KalmanNoise{.Q = 1e-2, .R = 1e-4}, design::ParameterWalk{.walk = {1e-7, 1e-6}}, design::ParameterLimits{.lower = {1e-3, 0.0}, .upper = {5e-2, 0.1}}
);
static constinit Law<kLoop, float>        axis;
static constinit Law<kFit, float>         fit;
static constinit AdaptationGate<2, float> gate{AdaptationGateSpec{.max_step = {0.05, 0.1}, .size = {0.002, 0.05}, .min_confidence = 0.5, .settled_count = 100, .worthwhile_share = 0.1}, kEmpty};

float axis_tick(float speed_ref, float speed) {
    fit.update(speed);
    const float u = axis.step(speed_ref, speed);
    fit.predict(u); // the torque held to the next reading
    if (gate.evaluate(fit.valid(), fit.confidence(), fit.parameters()).allow_update) {
        static_cast<void>(axis.set_plant(fit.parameters())); // refused: the last design runs on
    }
    return u;
}
```

## Designs

| Design | What it does |
| --- | --- |
| `schedule` | Designs a gain schedule: one design at each of several values of a variable you measure, such as a motor's speed, with the gains interpolated between them as it moves. |
| `adaptive` | Makes a controller that you can design again while it runs, for a plant that changes. |
| `parameter_estimator` | Estimates a plant's masses, frictions, and other physical parameters while its loop runs, and the plant's state with them. |
| `first_order_plant_estimator` | Designs an online grey-box estimator for a first-order plant $\tau \dot y + y = K u$. |
| `parameter_drift_monitor` | Designs a monitor that detects when the plant has moved away from its model. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Scheduled` | Runs a gain schedule: interpolates the gains as the variable you measure moves, or for an MPC switches to the nearest design. |
| `Adaptive` | Runs the law of `design::adaptive`, and designs it again on the plant given to `set_plant`. |
| `PlantParameterEstimator` | Runs the estimator of `design::parameter_estimator`: a plant's physical parameters, and its state, from the input applied and the readings. |
| `FirstOrderPlantEstimator` | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples. |
| `ParameterDriftMonitor` | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one. |
| `AdaptationGate` | Decides whether a new set of parameter estimates goes to what uses it, from its confidence, its change, and whether it has settled. |

## Options

| Option | What it does |
| --- | --- |
| `SwitchHysteresis` | Keeps a table of MPC designs from switching back and forth where the scheduling variable moves about a boundary. |
| `ParameterWalk` | Says how fast each estimated parameter may drift, as the density of a random walk. |

## Specs

| Spec | What it does |
| --- | --- |
| `FirstOrderPlantEstimatorSpec` | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator. |
| `ParameterDriftMonitorSpec` | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor. |

Its designs take others too, which several topics share: they are under options and specs.
