# OutputLimits

Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::OutputLimits, Category Limits

## Description

`OutputLimits{.outputs = {1, 2}, .lower = {-0.4, -0.26}, .upper = {0.4, 0.26}}` bounds outputs 1 and 2 and leaves the others free. The indices are zero-based rows of `C`, as in a `TrackedOutputs` and a disturbance model. `NYC` is deduced from `.outputs`, which lists at least one output (`OutputLimits<0>` does not compile): leave the option out when no output is bounded. An end on one output may be a bare number, `OutputLimits{.outputs = {0}, .upper = 1.02}`. An end left out is unbounded, and an output not listed adds no rows to the QP.

The limits are soft by default. `softness.lower(i)` and `softness.upper(i)` say how readily each end gives, finite and ≥ 0, and `1` when left out. `0` makes that end hard, and a larger value relaxes it more readily than the others. One slack `ε`, with the penalty `SlackWeight`, relaxes every soft row by its softness times `ε`, in the output's own units. A limit that is too tight then degrades the plan instead of making the QP infeasible. Where outputs of very different sizes share the slack (a speed in rpm and an angle in rad), give each a softness about its range. At the default slack weight, a softness of 0.001 to 10 times the signal's range `upper − lower` works, and the range itself is a good first value: the default `1` suits a range between 0.1 and 1000 (`Softness` gives the reasons).

At run time, the law's `set_limits()` takes this option, and `output_limits()` returns it. It moves the ends: `.outputs` and `.softness` are the design's, and an option with others is refused. A listed output with both ends left out still has its rows, so its limits can be given at run time. An index out of range or listed twice is refused with `DesignStatus::bad_index_lists`, and an end that is not finite, or a lower end above its upper one, with `DesignStatus::invalid_parameter`. A negative or non-finite softness is refused with `DesignStatus::bad_weights`.

Note

Compare with MATLAB®'s `mpc` `OutputVariables` `Min` and `Max`, with `MinECR` and `MaxECR`.

## Fields

```cpp
design::OutputLimits{.outputs = {…}, .lower = …, .upper = …, .softness = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.outputs` | `size_t[NYC]` | Zero-based indices of the plant outputs it bounds (rows of C), each once. |
| `.lower` | `ColVec<NYC, T>` | Lower bound per listed output [units of y], relaxed by softness.lower (default: unbounded). |
| `.upper` | `ColVec<NYC, T>` | Upper bound per listed output [units of y], relaxed by softness.upper (default: unbounded). |
| `.softness` | `Softness<NYC, T>` | Softness per end [units of y], finite and ≥ 0, sized near upper − lower (0 = hard; default 1). |

## Designs

- `design::mpc`

Without `Ts`: Limits on the listed outputs over the whole prediction horizon, soft by default. They are on the absolute outputs the QP predicts, as MATLAB®'s are on the plant's. A limit that should follow the reference (a speed window around the commanded speed) is moved at run time with `set_limits()`. With a disturbance model the predicted outputs carry `d̂` through `C_d`.

With `Ts`: Holds at the samples. Nothing bounds the output between them.
