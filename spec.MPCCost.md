# MPCCost

Weights an MPC's output error, its moves, and each input's distance from its target, and sets the penalty on the soft limits' slack.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::MPCCost, Category LQ and MPC specs

## Description

`MPCCost{}` is the default cost on any plant: the identity for `Qy` and `Rdu`, and zero for `Ru`. `MPCCost{.Qy = diag(20.0, 1.0), .Rdu = 1.6}` weights two outputs and one input. A weight is a `Matrix`, or a floating-point scalar for one output or input. The cost names no size: `design::mpc` checks each weight against the plant (`Qy` is `NY × NY`, `Rdu` and `Ru` are `NU × NU`, and another size does not compile) and converts it to the plant's scalar. Write a scalar without braces: `.Rdu = {1.6}` carries no type and does not compile.

The weights' types are deduced by the aggregate itself, which reads each field by name. Unlike `LQRCost`, `MPCCost` has no deduction guides: a guide reads the fields in order, and could not tell `.Rdu = 0.1` from `.Qy = 0.1`. Inside a template, Clang deduces nothing from a weight set to a literal or a constant (llvm/llvm-project#114870). The call then does not compile, with a message that says so. Name the types there: `MPCCost<double, double>{.Qy = 1.0, .Rdu = 0.1}`.

The weights are on the signals in their own units: `Qy` per unit of `y` squared, `Rdu` and `Ru` per unit of `u` squared. The limits do not scale them, so while no limit is active the law is the same with the limits and without. To weight a signal as a fraction of its range `s`, divide the weight by `s²`.

Their time base is the plant's. On a discrete plant they are per prediction step: `Qy` on each sampled output, `Rdu` on each move `Δu`, `Ru` on each move's input. On a continuous plant, `design::mpc(plant, kTs, …)`, they are per second: `Qy` and `Ru` weight the output error and the input deviation integrated over time, and `Rdu` weights the input rate `Δu / Ts`. A change of `Ts` then keeps their meaning.

Every weight is symmetric and positive semidefinite (`DesignStatus::bad_weights` otherwise). The QP's Hessian has to be positive definite (`DesignStatus::singular` otherwise), and is whenever `Rdu ≻ 0` or `Ru ≻ 0`. The DARE terminal cost, which is the default, needs `Rdu + Ru ≻ 0` (`bad_weights` otherwise). With a `TerminalCost`, both can be zero if the output weights alone make the Hessian positive definite.

`Qy` covers every output of the plant, the rows of `C`. A zero row and column leave an output out of the cost. The last step is weighted by the terminal option: the cost-to-go of this stage cost by default, or a weight of its own (`TerminalCost`).

`Ru` pulls each input toward `u_t`, the steady input that holds the reference under the estimated or measured disturbance. It damps the input and leaves no offset. At run time, `set_input_target()` replaces `u_t` with an input target of your own, and `clear_input_target()` returns to `u_t`.

Note

Compare with MATLAB®'s `mpc` `Weights.OV`, `Weights.MVRate`, `Weights.MV`, and `Weights.ECR`.

## Fields

```cpp
design::MPCCost{.Qy = …, .Rdu = …, .Ru = …, .slack_weight = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Qy` | `TQy` | Output-error weight (NY × NY, or scalar for 1 output): per step on discrete plants, per second on continuous plants (default: identity). |
| `.Rdu` | `TRdu` | Move weight on Δu (NU × NU, or scalar for 1 input): per step on discrete plants, or on rate Δu/Ts per second on continuous plants (default: identity). |
| `.Ru` | `TRu` | Weight on the input's deviation u − u_t from the target's input or the runtime's input target (NU × NU, or scalar for 1 input): per step on discrete plants, per second on continuous plants (default: 0). |
| `.slack_weight` | `T` | Penalty ρ on squared soft-constraint slack: a violation v [signal units] with softness V incurs cost ρ·(v/V)²; finite and > 0, not rescaled by Ts (default 10⁵). |

## Designs

- `design::mpc` its `cost` argument
