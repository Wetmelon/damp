# design::adaptive

Makes a controller that you can design again while it runs, for a plant that changes.

Header <damp/controllers/adaptive.hpp>, Category Adaptive control

## Overview

You give the design as a function of the plant, `design_at`. It is called once on the first plant, and again on each plant you give to `set_plant(plant)`. The new design is installed as `set_gains(res)` installs one, so the limits in force, the last command, the integrators, and a filter's estimate stay. A plant whose design fails changes nothing, and the law runs on.

## Example

```cpp
constexpr double kTs = 1e-2; // [s]
static constexpr auto kLoop = design::adaptive(kPlant, [](const auto& plant) {
    return design::mpc<20, 5>(plant, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.1}, design::ActuatorLimits{.lower = -3.0, .upper = 3.0}, design::TrackedOutputs{});
});

static constinit Law<kLoop, float> law;
if (plant_moved) {
    if (!law.set_plant(estimated)) { … } // a StateSpace in float; refused: the last design runs on
}
const float u = law.step(r, x); // each period
```

## Description

- `design::adaptive(plant, design_at);`: Designs a law that designs itself again when its plant changes, by a function from the plant to the design.

```cpp
template<typename Plant, typename F>
constexpr auto design::adaptive(const Plant& plant, const F& design_at);
```

It takes any design whose law has `set_gains(res)`: `design::mpc` (adaptive MPC), `design::state_feedback`, `design::pid`, `design::adrc`, an estimator's (`design::kalman`, `design::observer`, `design::mhe`), or a composite of them. A `Require` in your function holds on each plant: a design that misses it is refused.

The plant is whatever your function takes: a `StateSpace` identified at run time, a linearization, or a struct of your own parameters, such as a mass and a friction, that the function makes the model from. The design runs in the plant's scalar, so on a target give it one in `float`.

The design runs inside `set_plant`, and it can take many ticks' time. `MPC::set_gains` lists what an MPC's costs on a Cortex-M4F. Where it does not fit in a period, design in a background task, `const auto next = kLoop.design_at(plant)`, and install it between ticks, `law.set_gains(next)`.

For a plant that changes with a variable you measure, `design::schedule` makes the designs ahead.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `Plant` | The first plant, which the law starts on, in the form that `design_at` takes. |
| `design_at` | `F` | The design of a plant: a lambda without a capture, or another function object that holds nothing. |

## Output arguments

The design on the first plant and the function, an `AdaptiveResult`.

- `AdaptiveResult`: Holds a law's design on its first plant, and the design function that `set_plant` calls again.

It deploys as a `Law`, as the design on its own does.

| Member | Meaning |
| --- | --- |
| `law` | The design on the first plant, which the law starts on. |
| `success` | status == `DesignStatus::ok`. |
| `status` | The first design's status. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr auto as() const;
```

- `design_at(plant);`: Returns the design on `plant`, as `set_plant` makes it: its `status` says why a plant was refused, and `law.set_gains(kLoop.design_at(plant))` installs one made in a background task.

```cpp
template<typename Plant>
static constexpr auto design_at(const Plant& plant);
```

The result runs as `Adaptive`, or by name with `Law<kRes, T>`.

## Compare with MATLAB®

Compare with MATLAB®'s Adaptive MPC Controller block, and `mpcmoveAdaptive(mpcobj, x, plant, nominal, …)`.

## Examples

adaptive_cart

Cart that picks up a payload — an LQGI that designs itself again on the mass and the friction that an estimator finds beside it
