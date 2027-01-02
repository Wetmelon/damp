# HoldSteps

Holds each planned move of an MPC for a number of periods, so that a few moves cover a long horizon.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::HoldSteps, Category Model predictive control

## Description

`HoldSteps{1, 1, 2, 6}` on `design::mpc<10, 4>` plans four moves over ten periods. The first two inputs are held for 1 period each, the third for 2, and the last for 6. The model predictive control literature calls this move blocking, or input blocking.

There is one entry for each of the `NC` moves, and another count does not compile. Every entry is at least 1, and together they are `NP` (`DesignStatus::invalid_parameter` otherwise). Left out, each move is held for 1 period and the last to the end of the horizon, `HoldSteps{1, …, 1, NP − NC + 1}`.

The time of a tick grows with the moves, and the horizon has to cover the loop's settling. Without this option the moves are all at the horizon's start, and the plan holds one input over the rest. Short holds first and longer ones later keep the plan free where the next command is decided, and still let it brake or turn back near the end.

```cpp
// A double integrator that has to stop at y_ref: 30 periods planned with 5 moves
constexpr double     kTs = 0.1; // [s]
constexpr StateSpace cart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
static constexpr auto kRes = design::mpc<30, 5>(
    cart, kTs, design::MPCCost{.Qy = 10.0, .Rdu = 0.01},
    design::HoldSteps{1, 2, 4, 8, 15},
    design::ActuatorLimits{.lower = -1.0, .upper = 1.0},
    design::TrackedOutputs{});
static constinit Law<kRes, float> law;
```

The law still plans on every tick and applies the first input for one period, whatever its hold. The plan is that of an MPC with a move at every period, with the moves inside each hold left at 0:

- `Rdu` weights each planned move once.

- `Ru` weights the input at every period of its hold, the last one's to the end of the horizon. An input target set for each move (`set_input_target()`) covers its hold. With a `Preview`, the target's input at a move is the mean over its hold.

- An `ActuatorRateLimits` is per period, and a planned move is made in one, so a longer hold does not allow a larger move. The plan cannot ramp inside a hold.

- An `OutputLimits` and a `StateLimits` hold at every period of the horizon, also inside a hold.

- A `Preview` of `y_ref` has one value for each of the `NP` periods, as without it.

An `InvariantSet` needs a free move at every period, `NC = NP`, where the only holds are 1 each. `design::explicit_mpc` takes the design, and gains the most: its regions grow in number with the moves, and the horizon adds rows but no moves.

Note

Compare with MATLAB®'s `mpc` control horizon given as a vector of block sizes, `m = [1 1 2 6]`.

## Fields

```cpp
design::HoldSteps{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.steps` | `size_t[NH]` | Periods each planned move is held, in the plan's order, each at least 1 and `NP` together. |

## Designs

- `design::mpc`

The periods each of the `NC` planned moves is held, `NP` together: a long horizon with few moves (move blocking). It goes with every other option. With an `InvariantSet`, which needs `NC = NP`, every hold is 1.

## References

- "Move blocking strategies in receding horizon control" (Cagienard, Grieder, Kerrigan & Morari, 2007), Journal of Process Control 17(6)
