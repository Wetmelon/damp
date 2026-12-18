# design::discretize_lqr_cost

Converts a continuous LQ cost to the weights per step that give the same cost when the input is held over each period. The result is an `LQRCost` in discrete time.

Header <damp/design/riccati.hpp>, Category State feedback and MPC

## Description

- `design::discretize_lqr_cost(A, B, Q, R, Ts, N);`: Converts a continuous LQ cost to the exact weights per step of its sampled form.

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr damp::optional<LQRCost<NX, NU, T>> design::discretize_lqr_cost(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    T Ts,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{});
```

The continuous cost and its sampled form are

$$
J = \int_0^\infty \big( x^\top Q x + 2 x^\top N u + u^\top R u \big)\, dt
     = \sum_k \big( x_k^\top Q_d x_k + 2 x_k^\top N_d u_k + u_k^\top R_d u_k \big).
$$

The conversion is exact for a zero-order hold. The continuous weights used as they are on the discretized plant are accurate only to first order in $T_s$. Even with $N = 0$ the sampled cost has a cross term $N_d$, because the state moves under the held input within a period.

`design::state_feedback` and `design::mpc` do this themselves for a continuous plant. Call it when you need the weights per step on their own, for example for `dare()`.

```cpp
constexpr double kTs = 0.01;
constexpr Matrix A{{0.0, 1.0}, {0.0, 0.0}};
constexpr Matrix B{{0.0}, {1.0}};
constexpr auto kStep = design::discretize_lqr_cost(A, B, Matrix{{1.0, 0.0}, {0.0, 0.1}}, Matrix{{0.5}}, kTs);
static_assert(kStep.has_value()); // kStep->Q, kStep->R and kStep->N, the weights per step
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `A` | `Matrix<NX, NX, T>` | Continuous state matrix (NX × NX). |
| `B` | `Matrix<NX, NU, T>` | Continuous input matrix (NX × NU). |
| `Q` | `Matrix<NX, NX, T>` | Continuous state cost (NX × NX, positive semidefinite). |
| `R` | `Matrix<NU, NU, T>` | Continuous input cost (NU × NU, positive definite). |
| `Ts` | `T` | Sample period [s], finite and positive. |
| `N` | `Matrix<NX, NU, T>` | Continuous cross-term cost (NX × NU, default zero). |

## Output arguments

The weights per step as an `LQRCost`, or an empty optional when an entry is not finite, when `Ts` is not finite and positive, or when an unstable mode overflows over the period. The weights' definiteness is not checked here: the design that takes them does.

| Member | Meaning |
| --- | --- |
| `Q` | State cost weight on x (NX × NX, positive semidefinite; default 0). |
| `R` | Input cost weight on u (NU × NU, positive definite; required, default 0 is refused). |
| `N` | Weight on the cross term 2xᵀNu (NX × NU; default 0). |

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

Compare with MATLAB®'s lqrd(A, B, Q, R, Ts), which discretizes its cost in this way.

## References

- "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3), https://doi.org/10.1109/TAC.1978.1101743
