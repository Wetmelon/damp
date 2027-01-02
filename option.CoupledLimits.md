# CoupledLimits

Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two actuators or an octagon inside a current circle.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::CoupledLimits, Category Limits

## Description

Each row limits one combination of the signals at the same instant,

$$
\text{lower} \le E_u u_k + E_{\Delta u} \Delta u_k + E_y y_k \le \text{upper} .
$$

`CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}}` keeps `u₀ + u₁` at or below 5. The limits that an `ActuatorLimits` or an `OutputLimits` cannot give are of this kind: a power or flow budget that several actuators share, two actuators that may differ by only so much, or a voltage limit that depends on the speed.

```cpp
// The two current commands of a motor, i_d² + i_q² ≤ i_max², as the octagon inside the circle
constexpr double kCos = 0.9238795325112867; // cos(π/8), the distance to a side of an octagon of radius 1
constexpr double kHalf = 0.7071067811865476;
constexpr double kSide = 10.0 * kCos; // i_max = 10 A
constexpr design::CoupledLimits kOctagon{
    .Eu = Matrix{{1.0, 0.0}, {0.0, 1.0}, {kHalf, kHalf}, {kHalf, -kHalf}},
    .lower = {-kSide, -kSide, -kSide, -kSide},
    .upper = {kSide, kSide, kSide, kSide},
};
```

Give the matrices that the limit needs, each with one row per limit. `Eu` and `Edu` have a column for each input, and `Ey` one for each output of the plant. One left out is zero, and a floating-point number is a matrix with one entry. Each end has one entry per row, and an end left out is unbounded. Another size does not compile, and neither does an option with none of the three.

What the rows read:

- `u` is the command, in the units of an `ActuatorLimits`. With an `InputDelay`, it is the command sent, not the input that arrives.

- `Δu` is the move as its rate `Δu / Ts`, in u's units per second on every plant, as an `ActuatorRateLimits` bounds it. A discrete plant's `Ts` is its period.

- `y` is the plant's output that the QP predicts, with the `d̂` of an output disturbance, as an `OutputLimits` bounds it. An output that `Ey` reads must have `D = 0`.

A row of inputs and moves holds in every period of the plan. A row with an output holds at every sample from the present one, where it limits the next command by the output now, to the end of the horizon. The QP leaves out a sample that repeats the one before it, or that no planned move reaches, so a row of inputs alone costs one row for each of the `NC` moves.

A row of inputs and moves alone is hard by default, as an `ActuatorLimits` is, and a row with an output is soft, as an `OutputLimits` is. A disturbance then cannot make the QP infeasible through an output. Give `.softness` to choose for every row: `0` is hard, and a larger value gives more readily, in the row's own units. An end left out of a `.softness` is `1`, as in an `OutputLimits`. The soft rows share the slack of the `OutputLimits` and the `StateLimits`, and its penalty, `SlackWeight`. A softness near the row's range, `upper − lower`, is a good first value (`Softness` gives the reasons).

The law clamps its command into an `ActuatorLimits` on every tick, but it holds these limits through its QP. When the QP has no plan (`QPStatus::Infeasible`, for example after `set_limits()` lowers a budget below the input applied), the law moves the input it holds onto the hard rows, as far as the `ActuatorRateLimits` allows in a tick.

At run time, the law's `set_limits()` takes this option, and `coupled_limits()` returns it, with all three matrices. It moves the ends, so a limit can start unbounded: the matrices and the softness are the design's, and an option with others is refused. About an operating point the limits are on the absolute signals, except `Δu`, which has no point.

An `InvariantSet` beside it does not compile, since the set's rows do not cover these. The design refuses an end that is not finite, a lower end above its upper one, a matrix with an entry that is not finite, a row of zeros, and a hard row of inputs alone that no input inside the `ActuatorLimits` meets, such as `u₀ + u₁ ≥ 5` with each input within ±1, with `DesignStatus::invalid_parameter`, and so does it hard rows of inputs alone that conflict there, such as `u₀ + u₁ ≥ 1.5` beside `u₀ + u₁ ≤ 1`. A negative or non-finite softness is refused with `DesignStatus::bad_weights`. `set_limits()` refuses the same limits, but it tests each row alone: rows that conflict only with one another are in force, and `last_qp_status()` then reads `Infeasible`.

Note

Compare with MATLAB®'s `setconstraint(mpcobj, E, F, G, V)`, whose rows are soft by default (`V = 1`). A lower and an upper end are two of its rows.

## Fields

```cpp
design::CoupledLimits{.Eu = …, .Edu = …, .Ey = …, .lower = {…}, .upper = {…}, .softness = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Eu` | `TEu` | What each limit reads of the inputs, one row per limit and one column per input (default: zero). |
| `.Edu` | `TEdu` | What it reads of the moves, one column per input: the rate Δu/Ts per second, on every plant (default: zero). |
| `.Ey` | `TEy` | What it reads of the outputs, one column per output of the plant (default: zero). |
| `.lower` | `T[NCL]` | Lower bound of each combination [its units]; left out, unbounded. |
| `.upper` | `T[NCL]` | Upper bound of each combination [its units]; left out, unbounded. |
| `.softness` | `Softness<NCL, T>` | Softness of each row's ends [its units], finite and ≥ 0, sized near upper − lower (0 = hard; default 0 on a row of inputs and moves, 1 on one with an output). |

## Designs

- `design::mpc`

Limits on combinations of the inputs, the moves, and the outputs, such as a budget that two actuators share. They are rows of the QP, hard where a row reads inputs and moves alone and soft where it reads an output, and `set_limits()` moves them at run time. They are on `u` as the command and `y` as the QP predicts it, with `d̂` through `C_d`. Beside an `InvariantSet`, whose rows do not cover them, they do not compile.
