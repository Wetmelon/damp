# RestTolerance

Widens what a design accepts as rest: the drift |ẋᵢ| allowed per state, and the error allowed per output from 0 or from a trim's target.

Header <damp/design/linearization.hpp>, Kind design::kind::RestTolerance, Category Operating point and trim

## Description

Without one, a point is at rest when every $|\dot x_i|$ is within the rounding of the terms that form it, a bound relative to their size at the point (`LinearizationResult::at_rest()`). `design::trim` certifies its point to half that bound. The bound does not see terms of the model that cancel at the point and depend on neither `x` nor `u`, such as two large constants, a saturated function, or a table's step. Their rounding can be larger than the bound, and a true equilibrium is then refused with `not_at_rest`, or its trim is `not_converged`.

A `RestTolerance` states how much drift is rest. The check becomes $|\dot x_i| \le \max(\text{bound},\, \text{drift}[i])$, and each output is checked against `output[i]` in the same way. It only widens the bound: an entry below the bound, or 0, changes nothing.

Entries are absolute, in x's units per second for `.drift` and in y's units for `.output`. The counts come from flat brace lists, numbers for one entry, or `ColVec`s: `RestTolerance{.drift = {1e-6, 1e-6}}` for two states, or `RestTolerance{.drift = {}, .output = 1e-3}` for one output alone. A field left out is 0, which leaves the bound alone. A count other than the model's states or outputs does not compile, and neither does an `.output` on a trim without a measurement. An entry that is negative or not finite is refused with `DesignStatus::invalid_parameter`.

Size the tolerance to the rounding of the model's own evaluation, not to what the loop can tolerate: a law or a filter about the point treats any drift it lets through as 0.

```cpp
// ẋ = (c + p) − c − x with c = 1e8: x = p rests, but c + p rounds at c's resolution, 1.5e-8 in double
const auto lin = design::linearize(
    f, design::OperatingPoint{.x = 0.3, .u = 0.0}, design::RestTolerance{.drift = 1e-7});
```

Note

Compare with MATLAB®'s findop and python-control's `find_operating_point`, which take only their solvers' stopping tolerances, and with Drake's Linearize, whose only test is one absolute bound on every entry of ẋ (`equilibrium_check_tolerance`, 1e-6 by default). Damp keeps the bound relative to ẋ's terms, and `RestTolerance` widens it per state or output.

## Fields

```cpp
design::RestTolerance{.drift = …, .output = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.drift` | `ColVec<NX, T>` | Largest \|ẋᵢ\| accepted as rest, per state, in x's units per second, finite and ≥ 0 (left out, 0: the rounding bound alone). |
| `.output` | `ColVec<NY, T>` | Largest \|yᵢ\| accepted as 0 at the origin, and \|yᵢ − targetᵢ\| accepted by a trim, per output, in y's units, finite and ≥ 0 (left out, 0: the rounding bound alone). |

## Designs

- `design::linearize`

The result keeps it (`LinearizationResult::rest_tolerance`), and `at_rest()` and `reads_zero()` read it, so every design on the result makes the same decision. Only `reads_zero()` reads its `.output`, and a design asks that only of a linearization without an `OperatingPoint`.

- `design::nmpc`

For a model that does not come to rest at the point within rounding.

- `design::trim`

Widens the certificate, with `.drift` for each ẋ equation and `.output` for each output held, against its target. It does not end the search, which still goes on to the residual's rounding, so the point is as near the root as the model resolves. An equation can stall inside its tolerance, for example on a quantized output whose steps pull every iteration their way. The trim then holds that equation, to first order, and drives the others to their rounding. Give `design::linearize` the same tolerance, and the certified point passes `at_rest()`.
