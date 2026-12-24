# design::discretize_lqr_cost

Converts a continuous LQ cost to the weights per step that give the same cost when the input is held over each period. The result's `cost` is an `LQRCost` in discrete time.

Header <damp/design/riccati.hpp>, Category State feedback (MIMO)

## Example

```cpp
constexpr double     kTs = 0.01; // [s]
constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr auto       kStep = design::discretize_lqr_cost(plant, kTs, design::LQRCost{.Q = diag(1.0, 0.1), .R = 0.5});
static_assert(kStep.success); // kStep.cost.Q, .R, and .N, the weights per step
```

## Description

- `design::discretize_lqr_cost(plant, Ts, cost);`: Converts a continuous plant's LQ cost to the weights per step of its sampled form, at Ts.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Cost>
constexpr LQRCostResult<NX, NU, T> design::discretize_lqr_cost(
    const StateSpace<NX, NU, NY, T, NW, NV>& plant,
    T Ts,
    const Cost& cost);
```

The continuous cost and its sampled form are

$$
J = \int_0^\infty \big( x^\top Q x + 2 x^\top N u + u^\top R u \big)\, dt
     = \sum_k \big( x_k^\top Q_d x_k + 2 x_k^\top N_d u_k + u_k^\top R_d u_k \big).
$$

The conversion is exact for a zero-order hold. The continuous weights used as they are on the discretized plant are accurate only to first order in $T_s$. Even with $N = 0$ the sampled cost has a cross term $N_d$, because the state moves under the held input within a period.

`design::state_feedback` and `design::mpc` do this themselves for a continuous plant. Call it when you need the weights per step on their own, for example for `dare()`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `StateSpace<NX, NU, NY, T, NW, NV>` | The continuous plant ẋ = A·x + B·u. |
| `Ts` | `T` | Sample period [s], finite and positive. |
| `cost` | `LQRCost` | The continuous cost, an `LQRCost` sized to the plant: `.Q`, `.R`, and `.N` weigh the integral. Its scalar is converted to the plant's. |

## Output arguments

The weights per step and the status, as an `LQRCostResult`.

- `LQRCostResult`: Holds the weights per step of a continuous LQ cost, and the status of the conversion.

`design::discretize_lqr_cost` returns it. `cost` is an `LQRCost` in discrete time, for a design on the sampled plant or for `dare()`.

| Member | Meaning |
| --- | --- |
| `cost` | The weights per step, Q, R, and N (zero when refused). |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the conversion was refused. |

#### Functions

- `as<U>();`: The same result in the scalar `U`.

```cpp
template<typename U>
constexpr LQRCostResult<NX, NU, U> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive, or the plant is not continuous: a discrete plant's cost is per step already. |
| `non_finite_model` | An entry of the plant is not finite. |
| `bad_weights` | An entry of `Q`, `R`, or `N` is not finite. The weights' definiteness is not checked here: the design that takes them does. |
| `not_converged` | An unstable mode overflows over the period. |

## Algorithm

The held input joins the state as constant states, $\bar A = [A\;B;\,0\;0] $ with the weight $\bar Q = [Q\;N;\,N^\top\;R] $, and the weights per step are the blocks of one integral:

$$
\begin{bmatrix} Q_d & N_d \\ N_d^\top & R_d \end{bmatrix}
     = \int_0^{T_s} e^{\bar A^\top \tau}\, \bar Q\, e^{\bar A \tau}\, d\tau.
$$

Van Loan's method reads it off a single matrix exponential,

$$
\exp\!\left( \begin{bmatrix} -\bar A^\top & \bar Q \\ 0 & \bar A \end{bmatrix} T_s \right)
     = \begin{bmatrix} M_{11} & M_{12} \\ 0 & M_{22} \end{bmatrix}, \quad
   \begin{bmatrix} Q_d & N_d \\ N_d^\top & R_d \end{bmatrix} = M_{22}^\top M_{12},
$$

but that product cancels on a fast stable mode. The integral is computed here from its own series over a fraction of the period, then doubled up to $T_s$. The weights are then accurate to working precision even for a model that keeps a fast mode, such as an electrical pole under a slowly sampled outer loop.

## Compare with MATLAB®

Compare with MATLAB®'s `lqrd(A, B, Q, R, Ts)`, which discretizes its cost in this way.

## References

- "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3), https://doi.org/10.1109/TAC.1978.1101743
