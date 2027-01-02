# InnovationDOBSpec

Tunes an innovation DOB in physical units, by its bandwidth and its leak time.

Header <damp/estimation/dob.hpp>, Category Kalman filters and observers

## Description

`design::innovation_dob` takes it, as in `design::innovation_dob({.bandwidth = 50.0, .leak_time = 2.0}, kTs)`, and `InnovationDOB::gains()` and `InnovationDOB::set_gains(g)` read and write it.

Each update is d̂ ← (1 − leak)·d̂ + `innovation_weight`·ν, with the innovation ν = y − ŷ that the caller forms. When the caller's prediction ŷ carries d̂, ν is d − d̂, and d̂ follows d as a first-order lag at the bandwidth. The weight is then $1 - e^{-\omega_b T_s}$ and the pole $e^{-\omega_b T_s}$, exact for a d held over the period. The leak is given as a time constant τ, with $\text{leak} = 1 - e^{-T_s/\tau}$. With no innovation d̂ decays as $e^{-t/\tau}$.

## Fields

```cpp
design::InnovationDOBSpec{.bandwidth = …, .leak_time = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.bandwidth` | `T` | Bandwidth ωb at which d̂ follows d [rad/s], finite and > 0. |
| `.leak_time` | `T` | Time constant τ with which d̂ decays between innovations [s], ≥ 0; 0 (the default) or `max()` is no leak, an integrator. |

## Example call

```cpp
constexpr auto kRes = design::innovation_dob(design::InnovationDOBSpec{.bandwidth = …, .leak_time = …}, kTs);
```

## Designs

- `design::innovation_dob` its `spec` argument

## Runtimes

- `InnovationDOB` its `set_gains`
