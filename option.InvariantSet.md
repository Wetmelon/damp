# InvariantSet

Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::Terminal, Category Model predictive control

## Description

It adds to `DARECost` the maximal positively invariant set of the terminal law `Δu′ = −K·z`, as hard rows on the last state's `z`: `InvariantSet<64>{.target_margin = 0.05}`. The set is augmented with the constant target (MPC for tracking), so one set is valid for every target that keeps `target_margin` of each half-range clear of the bounds in `ActuatorLimits` and `OutputLimits`. The target moves each row's offset at run time. A design takes at most one terminal option.

`NT_max` is the room the QP keeps for the set's rows. You name it because the number of rows is known only once the set is computed. A target-augmented set has more of them than one for a zero target: about 48 on a 2-state double integrator. A set that does not fit, that the Gilbert–Tan iteration has not closed within 32 steps, or that is empty is refused with `DesignStatus::not_converged`. Make this design at initialization: constant-evaluated, it exceeds GCC's default `-fconstexpr-ops-limit`.

The rows are hard, and the target is the steady state of `y_ref`, of its last value with a `Preview`, and under the last value of a `MeasuredPreview`. The QP is then feasible only from states that can reach the set within `NP` steps for that target. A reference step outside that region makes every tick `Infeasible`, and the runtime holds its input. Size `NP` for the range of your references.

`InvariantSet<0>` and `InvariantSet{}` without its `NT_max` do not compile. Neither does a design with `NC < NP`, since the stability argument needs a free move at every step, or one with a `StateLimits` or a `CoupledLimits`, whose rows the set does not cover. A `target_margin` outside `(0, 1)` is refused with `DesignStatus::invalid_parameter`. At run time, `set_limits()` refuses a change of the limits the set was built for: `ActuatorLimits`, `ActuatorRateLimits`, and `OutputLimits`. The `DisturbanceLimits` of an MPC with a disturbance model still move.

## Fields

```cpp
design::InvariantSet<NT_max>{.target_margin = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.target_margin` | `T` | Fraction of each input/output limit half-range kept clear by tracked targets, in (0, 1) (default 0.05). |

## Designs

- `design::mpc`

`DARECost`, `InvariantSet`, and `TerminalCost`: The terminal option, at most one. Left out, it is `DARECost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights` otherwise). For example, with `Ru = 0` they do not see an input combination that moves no weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows, in room for `NT_max` of them, and needs `NC = NP`, no `StateLimits`, and no `CoupledLimits`. A `TerminalCost` opts out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step and nothing is weighted past it, so the loop is stable only if the horizon covers its settling. With any of them, the design certifies the loop the law closes while no limit is active (see Algorithm).

## References

- "Linear Systems with State and Control Constraints: The Theory and Application of Maximal Output Admissible Sets" (Gilbert & Tan, 1991)
- "MPC for Tracking Piecewise Constant References for Constrained Linear Systems" (Limón, Alvarado, Alamo & Camacho, 2008), Automatica 44(9): the target-augmented set
