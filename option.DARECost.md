# DARECost

Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default).

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::Terminal, Category Model predictive control

## Description

A design without a terminal option uses this one, and `DARECost{}` names it. A design takes at most one of `DARECost`, `InvariantSet`, and `TerminalCost`.

It replaces the last step's output weight with $V_f = z_N^\top P z_N$ on $z = [x - x_t;\, u'_{prev} - u'_t] $, the infinite-horizon cost-to-go of the MPC's own stage cost. `P` solves a DARE on `z` with the move as input, so $V_f$ is a control Lyapunov function of the Δu form. It needs `Rdu + Ru ≻ 0` (`DesignStatus::bad_weights` otherwise).

The stability argument shifts the last plan by one step and appends the terminal move, so it needs a free move at every step, `NC = NP`. There the law with no limit active is the LQR of that stage cost. With `NC < NP` the argument does not hold, and the design's own check of the loop's poles with no limit active takes its place.

On a discrete plant $V_f$ replaces the last sampled output's weight. On a continuous plant every period keeps its output integral on `Qy`, the last included, and $V_f$ is the cost-to-go from $z_{NP}$. It is solved once at design time, adds nothing to the tick, and is cheap enough for a `constinit` design.

## Spelling

```cpp
design::DARECost{}
```

## Designs

- `design::mpc`

`DARECost`, `InvariantSet`, and `TerminalCost`: The terminal option, at most one. Left out, it is `DARECost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights` otherwise). For example, with `Ru = 0` they do not see an input combination that moves no weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows, in room for `NT_max` of them, and needs `NC = NP`, no `StateLimits`, and no `CoupledLimits`. A `TerminalCost` opts out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step and nothing is weighted past it, so the loop is stable only if the horizon covers its settling. With any of them, the design certifies the loop the law closes while no limit is active (see Algorithm).
