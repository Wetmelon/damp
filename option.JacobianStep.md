# JacobianStep

Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian.

Header <damp/design/linearization.hpp>, Kind design::kind::JacobianStep, Category Operating point and trim

## Description

Each entry pᵢ of the point (a state or an input) is moved by hᵢ = ε·max(|pᵢ|, 1) either way, so the step is relative to an entry far from 0 and absolute near it. Example: `JacobianStep{1e-6}`, as in `design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::JacobianStep{1e-6})`. Left out, ε is $\sqrt[3]{\varepsilon_{\text{mach}}}$ of the design's scalar type, which balances the $O(h^2)$ truncation error of a central difference against round-off. A Jacobian the model supplies (its `jacobian(x, u)`) takes no step. An ε that is not finite and positive is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::JacobianStep{.epsilon = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.epsilon` | `T` | Relative step ε applied to max(\|pᵢ\|, 1), finite and > 0 (default ∛ε of the scalar type, about 6e-6 in double). |

## Designs

- `design::linearize`

- `design::trim`
