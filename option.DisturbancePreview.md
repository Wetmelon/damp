# DisturbancePreview

Lets an MPC take its measured disturbance for each period of the horizon, where you know it ahead, such as a road grade or a planned load.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::DisturbancePreview, Category Disturbances

## Description

It goes beside a `MeasuredDisturbance`, and does not compile without one. The law then takes its `MeasuredPreview` in place of `d`, on every form of `control`, `step`, and `track`. That is `law.step(y_ref, d_ahead, m)`, where `d_ahead` is an array of `NP` values of `d`. The value `d_ahead[k]` acts over period `k`, from sample `k` to sample `k + 1`, so `d_ahead[0]` is the `d` a tick takes without a preview. A `Preview` of `y_ref` starts a sample later, at sample 1.

```cpp
// A car that knows the grade of the road ahead: x = the speed, u = the drive force per mass
constexpr double     kTs = 0.1; // [s]
constexpr StateSpace car{.A = Matrix{{-0.2}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
static constexpr auto kRes = design::mpc<12, 12>(
    car, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01},
    design::MeasuredDisturbance{.Bd = -9.81}, // d = the grade
    design::DisturbancePreview{},
    design::ActuatorLimits{.lower = -1.0, .upper = 1.0},
    design::TrackedOutputs{});

static constinit Law<kRes, float> law;
float tick(float speed_ref, const damp::array<ColVec<1, float>, 12>& grade_ahead, float speed) {
    return law.step(speed_ref, grade_ahead, speed);
}
```

The plan sees a change of `d` before it happens and moves ahead of it. At each period the plan's target is the steady state under that period's `d`, and `Ru` pulls toward its input. The last value is held after the horizon: the terminal cost, and the rows of an `InvariantSet`, are about the steady state under it. Repeat the last value you know to fill the array.

Give the plan a move wherever it can see a change: `NC = NP`, or a `HoldSteps` that spreads the moves over the horizon. A plan whose moves end before the change holds one input across it. It then moves too early, and can do worse than a law that holds `d`.

A filter takes `d_ahead[0]` alone, at its next `predict()`. A tick given one `d` still holds it over the horizon, and is the tick of a constant preview. An entry that is not finite ends the tick `QPStatus::NonFinite`, as such a `d` does.

The option costs the law one map of the gradient, `NC·NU` by `(NP − 1)·NM` numbers, and with limits on outputs or states the model `A` and `B_d` and a row for each such limit. A tick with a preview adds that map's products, and with those limits simulates the model over the horizon, about `NP·NX²` products. A tick with one `d` costs what it does without the option, and a design without the option holds none of it.

Note

Compare with MATLAB®'s `mpcmove(mpcobj, xc, ym, r, v)` with a row of `v` for each step.

## Spelling

```cpp
design::DisturbancePreview{}
```

## Designs

- `design::mpc`

With a `MeasuredDisturbance`, which it needs, a tick also takes `d` at each of the `NP` periods of the horizon, `step(y_ref, d_ahead, m)`. It goes with every other option. Give it a move at every period, or a `HoldSteps`.
