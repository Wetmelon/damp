# LQRCost

Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant.

Header <damp/design/lqr_cost.hpp>, Kind design::kind::GainSpec, Category LQ and MPC specs

## Description

`Q` weights the plant states `x`, `R` the inputs `u`, and `N` the cross term `2xᵀNu`, in the plant's own time domain. On a continuous plant they are the weights of the integral, which a design at `Ts` discretizes exactly. On a discrete plant they are weights per step.

```cpp
// A mass on a spring: x = [position, speed], u = force [N]
constexpr double kTs = 0.01; // [s]
constexpr StateSpace plant{
    .A = Matrix{{0.0, 1.0}, {-1.0, -0.5}},
    .B = Matrix{{0.0}, {1.0}},
    .C = Matrix{{1.0, 0.0}},
};
// 10 on the position, 1 on the speed, 0.1 on the force: the weights of the integral of the cost
constexpr auto cost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};
static constexpr auto kRes = design::state_feedback(plant, kTs, cost); // the sampled-data LQR at kTs
static constinit Law<kRes, float> law;                                  // each tick: u = law.step(x);
```

The sizes are deduced from the fields: `LQRCost{.Q = diag(1.0, 0.1), .R = 0.5}` is an `LQRCost<2, 1>`. A scalar weights one input (`.R = 0.5`, or `.R = {0.5}`) or one state (`.Q = 1.0`). `Q` gives the scalar type, `double` for an integer, and the design converts it to the plant's. A cost of another size than the plant's does not compile.

The deduction guides read the fields in order, not by name, and tell them apart by their shapes. A lone weight, `Q` or `R`, is square either way, so it sizes both: `LQRCost{.R = diag(1.0, 2.0)}` is an `LQRCost<2, 2>` with `Q` zero, a cost for a plant with as many states as inputs. On any other plant give both weights, or name the type: `LQRCost<3, 2>{.R = diag(1.0, 2.0)}`. `Q` alone leaves `R` zero: cheap control on a discrete or sampled plant, and refused on a continuous one's gain.

`R` is positive semidefinite. A singular one is the gain's only on a discrete or sampled plant, where `R + BᵀSB` is what the gain divides by; the gain alone of a continuous plant divides by `R` and needs it positive definite. An `R` that is indefinite, or not finite, is refused with `DesignStatus::bad_weights`. The integrators' cost is not here but in `IntegralAction{.Q, …}`, and the command's limits are in `ActuatorLimits`, both among the design's options. `design::discretize_lqr_cost(plant, kTs, cost)` returns the discrete cost of a continuous one, an `LQRCost` in its result's `cost`.

## Fields

```cpp
design::LQRCost{.Q = …, .R = …, .N = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Q` | `Matrix<NX, NX, T>` | State cost weight on x (NX × NX, positive semidefinite; default 0). |
| `.R` | `Matrix<NU, NU, T>` | Input cost weight on u (NU × NU, positive semidefinite; positive definite for a continuous plant's gain; default 0). |
| `.N` | `Matrix<NX, NU, T>` | Weight on the cross term 2xᵀNu (NX × NU; default 0). |

## Designs

- `design::discretize_lqr_cost` its `cost` argument

- `design::state_feedback` its `spec` argument
