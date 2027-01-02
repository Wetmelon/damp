# SlackWeight

Prices the violation of an MPC's soft limits against the rest of its cost.

Header <damp/controllers/mpc_types.hpp>, Kind design::kind::SlackWeight, Category Model predictive control

## Description

Every soft limit of the design shares one slack ε, whose square costs this weight: a limit of softness V that is passed by v costs weight·(v/V)². A larger one lets the limits give less. The default, 10⁵, suits weights near 1 on signals of ordinary size. It is not scaled by `Ts`, and a design whose limits are all hard does not read it. One that is not finite and positive is refused with `DesignStatus::bad_weights`.

```cpp
constexpr auto kSoft = design::mpc<20, 5>(plant, kTs, design::MPCCost{.Qy = 50.0, .Rdu = 0.1},
                                          design::OutputLimits{.outputs = {0}, .upper = 1.0}, design::SlackWeight{1e6});
```

Note

Compare with MATLAB®'s `mpc` `Weights.ECR`.

## Fields

```cpp
design::SlackWeight{.weight = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.weight` | `T` | Weight on the squared slack, finite and > 0 (default 10⁵). |

## Designs

- `design::mpc`
