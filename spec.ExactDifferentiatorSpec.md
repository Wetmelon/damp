# ExactDifferentiatorSpec

Sets an exact differentiator from a bound L on its signal's second derivative.

Header <damp/filters/differentiator.hpp>, Category PLL and differentiator specs

## Description

Pass it to `design::exact_differentiator`. `RobustExactDifferentiator::gains()` and `set_gains()` read and retune it at run time.

## Fields

```cpp
design::ExactDifferentiatorSpec{.second_derivative = …, .lambda0 = …, .lambda1 = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.second_derivative` | `T` | Upper bound L on \|f̈\|, > 0: an acceleration for a position signal. |
| `.lambda0` | `T` | Gain λ₀ on √\|e\|·sign(e), e the error of the signal's estimate, > 0 (default 1.5). |
| `.lambda1` | `T` | Gain λ₁ on sign(e), > 0 (default 1.1). |

## Designs

- `design::exact_differentiator` its `spec` argument
