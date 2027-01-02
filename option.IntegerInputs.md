# IntegerInputs

Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a gear beside a valve or a torque.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::IntegerInputs, Category Model predictive control

## Description

`IntegerInputs{1}` makes input 1 an integer and leaves the others continuous. The indices are zero-based columns of `B`, each once. The command on a listed input is an exact integer on every tick. An input whose steps are not 1, such as a heater in steps of 500 W, goes into the plant in its steps: scale its column of `B`, and its weights.

```cpp
// A tank heated by a valve in [0, 1] and by up to three stages of a fixed heater
constexpr double     kTs = 10.0; // [s]
constexpr StateSpace tank{.A = Matrix{{-0.002}}, .B = Matrix{{0.03, 0.05}}, .C = Matrix{{1.0}}};
static constexpr auto kRes = design::mpc<12, 4>(
    tank, kTs, design::MPCCost{.Qy = 1.0, .Rdu = diag(1.0, 2000.0), .Ru = diag(1.0, 0.0)},
    design::ActuatorLimits{.lower = {0.0, 0.0}, .upper = {1.0, 3.0}},
    design::IntegerInputs{1},
    design::TrackedOutputs{});
static constinit Law<kRes, float> law;
// each tick: const auto u = law.step(T_ref, T); // u(1) is 0, 1, 2, or 3
```

Each tick the law searches the integer plans over the `NC` moves for the one of least cost. The search grows quickly with the integer moves, `NC` for each listed input, so keep them few: 8 to 15. Which search runs depends on the inputs:

| Inputs | Search | One of `QPIterations` | Left out |
| --- | --- | --- | --- |
| every one an integer | a sphere decoder: one QP, then a tree of partial plans | a node, a few products | 256 for each move |
| some continuous | branch and bound, the method of `design::solve_miqp` | a relaxation, a whole QP | 16 for each integer move |

Two integer inputs of three levels over 4 moves visit 30 nodes on an average tick and some hundreds at most, and 12 moves a few thousand at most. One integer input beside a continuous one takes about as many relaxations as it has moves on an average tick.

A search that runs out of `QPIterations` applies the best integer plan it found, with `QPStatus::MaxIterations`. With none found, it rounds the plan of the QP without the integer condition, or holds the input where a hard output or state limit refuses that plan.

A QP changes its active set at most `10·(3n + 2m)` times, with `n` variables (the moves, and the slack of soft limits) and `m` rows. The worst case of a tick is that for each relaxation. The design above has 8 variables, 8 rows, and 64 relaxations, so its bound is 64·400 = 25,600 changes, where the same design without `IntegerInputs` stops at 240. With every input an integer there is one such QP, of at most `10·(n + 2m)` changes, and the nodes. Size the tick on the bound, or lower `QPIterations`.

The branch and bound's room is a member of the law, so `sizeof` counts it: a copy of the QP's rows and up to two waiting subproblems for each integer move. The sphere decoder needs none.

On a listed input:

- A limit of an `ActuatorLimits` that is not an integer is the next one inside it, and `actuator_limits()` reports that one. An interval with no integer in it is refused (`invalid_parameter`).

- An `ActuatorRateLimits` allows the whole steps that fit in a period, its rate times `Ts`. An end that is not 0 but allows less than one step is refused (`invalid_parameter`), since the input could never move that way. `set_limits()` refuses the same limits.

- Where the input applied was not an integer (one that `back_calculate()` or `track()` reported, or an operating point's), the next moves are from the integer nearest it. With a feedforward added outside the law, `back_calculate(u_sat, u_ff)`, the input the plant receives is the integer, and so is the command where `u_ff` is one.

With integer inputs alone, a loop settles at an output that an integer holds, or switches between two of them about `y_ref`. A continuous input beside them takes up the rest. The design's checks (its poles, a `Require`, `unconstrained_law()`) are those of the law without the integer condition.

An `InvariantSet` beside it does not compile, since its argument needs a terminal move that is not an integer, and neither does a solver other than the law's own, or `design::explicit_mpc` on the design. An index out of range or listed twice is refused with `DesignStatus::bad_index_lists`.

Note

Compare with MATLAB®'s `mpc` `ManipulatedVariables` `Type`, `'integer'` and `'binary'`.

## Fields

```cpp
design::IntegerInputs{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.inputs` | `size_t[NUI]` | Zero-based indices of the plant's inputs that take integer values, each once. |

## Designs

- `design::mpc`

The listed inputs take integer values, and each tick searches the integer plans, by a sphere decoder where every input is listed and by branch and bound where one is not. It goes with every other option but an `InvariantSet`, which does not compile beside it. The steady state of `y_ref` that the plan is posed about, and an operating point's `u`, need not be integers.

## References

- "Control of systems integrating logic, dynamics, and constraints" (Bemporad & Morari, 1999), Automatica 35(3)
- "Multistep Finite Control Set Model Predictive Control for Power Electronics" (Geyer and Quevedo, 2014), IEEE Transactions on Power Electronics 29(12), for the sphere decoder
