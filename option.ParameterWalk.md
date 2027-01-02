# ParameterWalk

Says how fast each estimated parameter may drift, as the density of a random walk.

Header <damp/identification/parameter_estimator.hpp>, Kind design::kind::ParameterWalk, Category Adaptive control

## Description

A parameter with a walk q is expected to move by $\sigma = \sqrt{q \tau}$ in $\tau$ seconds, so choose $q = \sigma^2 / \tau$ from how far it may move in a given time. A larger walk lets the estimate follow a change sooner, and passes more of the readings' noise into it. Left out, or 0 on a parameter, the parameter is taken as constant, and its estimate settles for good. Give one to a parameter that starts far from its value too: the filter is linear about its estimate, and without a walk it can grow sure of a wrong value on the way.

Write it as a list with one entry per parameter, `ParameterWalk{.walk = {1e-2, 1e-4}}`, as a number for one parameter, or as a matrix, `ParameterWalk{.walk = diag(1e-2, 1e-4)}`, as a disturbance model's `.walk` is written. A count other than the number of parameters does not compile, and a walk that is negative or not finite is refused with `DesignStatus::bad_weights`.

## Fields

```cpp
design::ParameterWalk{.walk = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.walk` | `Walk` | The walk of each parameter, a density in (units of the parameter)²/s (default 0). |

## Designs

- `design::parameter_estimator`

How fast each parameter drifts. Left out, they are taken as constant: the estimator identifies them once, and then follows a change ever more slowly.
