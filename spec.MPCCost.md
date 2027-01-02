# MPCCost

Weights an MPC's output error, its moves, and each input's distance from its target.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::MPCCost, Category Model predictive control

## Description

`MPCCost{}` is the default cost on any plant: the identity for `Qy` and `Rdu`, and zero for `Ru`. `MPCCost{.Qy = diag(20.0, 1.0), .Rdu = 1.6}` weights two outputs and one input. A weight is a `Matrix`, or a floating-point scalar for one output or input. The cost names no size: `design::mpc` checks each weight against the plant (`Qy` is `NY × NY`, `Rdu` and `Ru` are `NU × NU`, and another size does not compile) and converts it to the plant's scalar. Write a scalar without braces: `.Rdu = {1.6}` carries no type and does not compile.

Give the weights in the order `Qy`, `Rdu`, `Ru`, and stop where the rest keep their defaults. Write `{}` for one left out ahead of another, `MPCCost{.Qy = {}, .Rdu = 0.1}`: it is that weight's default, not 0. The call does not compile without it. The price of a soft limit is an option, `SlackWeight`.

The weights are on the signals in their own units: `Qy` per unit of `y` squared, `Rdu` and `Ru` per unit of `u` squared. The limits do not scale them, so while no limit is active the law is the same with the limits and without. To weight a signal as a fraction of its range `s`, divide the weight by `s²`. `BrysonWeights` does that from a tolerance on each signal.

Their time base is the plant's. On a discrete plant they are per prediction step: `Qy` on each sampled output, `Rdu` on each move `Δu`, `Ru` on the input at every step of the horizon, the ones over which the plan holds it included. On a continuous plant, `design::mpc(plant, kTs, …)`, they are per second: `Qy` and `Ru` weight the output error and the input deviation integrated over time, and `Rdu` weights the input rate `Δu / Ts`. A change of `Ts` then keeps their meaning.

Every weight is symmetric and positive semidefinite (`DesignStatus::bad_weights` otherwise). The QP's Hessian has to be positive definite (`DesignStatus::singular` otherwise), and is whenever `Rdu ≻ 0` or `Ru ≻ 0`. The DARE terminal cost, which is the default, needs `Rdu + Ru ≻ 0` (`bad_weights` otherwise). With a `TerminalCost`, both can be zero if the output weights alone make the Hessian positive definite.

`Qy` covers every output of the plant, the rows of `C`. A zero row and column leave an output out of the cost. The last step is weighted by the terminal option: the cost-to-go of this stage cost by default, or a weight of its own (`TerminalCost`).

`Ru` pulls each input toward `u_t`, the target's input, the steady input that holds the reference under the estimated or measured disturbance. It damps the input and leaves no offset. At run time, `set_input_target()` replaces `u_t` with an input target of your own, and `clear_input_target()` returns to `u_t`.

Note

Compare with MATLAB®'s `mpc` `Weights.OV`, `Weights.MVRate`, and `Weights.MV`.

## Fields

```cpp
design::MPCCost{.Qy = …, .Rdu = …, .Ru = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Qy` | `TQy` | Output-error weight, NY × NY or a scalar for one output: per step, per second on a continuous plant (default: identity). |
| `.Rdu` | `TRdu` | Move weight on Δu, NU × NU or a scalar for one input: per step, on the rate Δu/Ts per second on a continuous plant (default: identity). |
| `.Ru` | `TRu` | Weight on u − u_t, the input's deviation from its target, NU × NU or a scalar: per step, per second on a continuous plant (default: 0). |

## Example call

```cpp
constexpr auto kRes = design::mpc<NP, NC>(sys, kTs, design::MPCCost{.Qy = …, .Rdu = …, .Ru = …});
```

## Designs

- `design::mpc` its `cost` argument
