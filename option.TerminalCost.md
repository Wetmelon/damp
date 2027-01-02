# TerminalCost

Ends an MPC's horizon with a plain output weight on the last step, and no cost past it.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::Terminal, Category Model predictive control

## Description

It opts out of the DARE terminal cost. `Qy` weights the last predicted output on a discrete plant, or the last period's output integral on a continuous one. It is a scalar on a plant with one output, or an `NY × NY` `Matrix` (another size does not compile), symmetric and positive semidefinite (`DesignStatus::bad_weights` otherwise). Left out, it is `MPCCost::Qy`, as on every other step, which is MATLAB®'s default until `setterminal`. Examples are `TerminalCost{}`, `TerminalCost{.Qy = 10.0}`, and `TerminalCost{.Qy = lqr.S}`, an LQR's cost-to-go set by hand on a plant with `C = I`.

Nothing weights the state left at step `NP`, so the loop is stable only if `NP·Ts` covers its settling. The design checks the loop it closes with no limit active. It refuses one that is not Schur stable (`not_stabilizable`), and weights that do not see a mode on the unit circle (`bad_weights`), as the DARE cost does. An input with no `Ru` whose first move reaches no output within `NP` steps is refused (`invalid_parameter`). So is a Hessian that is not positive definite (`singular`): `Rdu` and `Ru` can both be zero if the output weights alone make it positive definite.

## Fields

```cpp
design::TerminalCost{.Qy = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Qy` | `TQ` | Output-error weight on final step NP (or final period for continuous plants), NY × NY or scalar (default: `MPCCost::Qy`). |

## Designs

- `design::mpc`

`DARECost`, `InvariantSet`, and `TerminalCost`: The terminal option, at most one. Left out, it is `DARECost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights` otherwise). For example, with `Ru = 0` they do not see an input combination that moves no weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows, in room for `NT_max` of them, and needs `NC = NP`, no `StateLimits`, and no `CoupledLimits`. A `TerminalCost` opts out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step and nothing is weighted past it, so the loop is stable only if the horizon covers its settling. With any of them, the design certifies the loop the law closes while no limit is active (see Algorithm).
