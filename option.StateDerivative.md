# StateDerivative

Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0).

Header <damp/design/trim.hpp>, Kind design::kind::StateDerivative, Category Operating point and trim

## Description

Give one entry per state: `StateDerivative{0.0, 1.5}` or `StateDerivative{{0.0, 1.5}}`. The count comes from the list, and the scalar from its first entry (`double` for an integer). Left out, the trim solves for $\dot x = 0$. A count other than the model's states does not compile, and an entry that is not finite is refused with `DesignStatus::invalid_parameter`.

The point found is then not at rest, on purpose. `design::linearize` there keeps that ẋ as its `drift`, and a design that builds a law or a filter about the point refuses the linearization with `DesignStatus::not_at_rest`. Its Jacobians are for analysis, or for a law about a trajectory.

## Fields

```cpp
design::StateDerivative{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.values` | `T[NX]` | ẋ, one entry per state, in x's units per second. |

## Designs

- `design::trim`
