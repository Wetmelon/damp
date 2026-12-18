# JacobianStep

Sets the relative perturbation step for central-difference Jacobians in `design::linearize` and `design::trim`: hᵢ = ε·max(|pᵢ|, 1).

Header <damp/design/linearization.hpp>, Kind design::kind::JacobianStep, Category Operating point and trim

## Description

Example: `JacobianStep{1e-6}`. Left out, ε is $\sqrt[3]{\varepsilon_{\text{mach}}}$ of the design's scalar type, which balances the $O(h^2)$ truncation error of a central difference against round-off. A Jacobian the model supplies (its `jacobian(x, u)`) takes no step. An ε that is not finite and positive is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::JacobianStep{.epsilon = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.epsilon` | `T` | Relative step ε applied to max(\|pᵢ\|, 1), finite and > 0. |

## Designs

- `design::linearize`

- `design::trim`
