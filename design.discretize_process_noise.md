# design::discretize_process_noise

Converts a process-noise density on a continuous plant to the covariance per step of its sampled model, by Van Loan's method. `design::kalman`, `design::observer`, and `design::mhe` do this themselves on a continuous plant. Use this function to give a design on a discrete plant its Q.

Header <damp/estimation/kalman.hpp>, Category Kalman filters and observers

## Example

```cpp
// A double integrator: x = [position, speed], noise on the acceleration
constexpr double     kTs = 0.01;
constexpr StateSpace plant{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr Matrix     G{{0.0}, {1.0}};
constexpr Matrix     Qc{{0.5}}; // the acceleration's density [(m/s²)²·s]
constexpr auto       kPlantD = discretize(plant, kTs);                            // optional: the model
constexpr auto       kQd = design::discretize_process_noise(plant.A, G, Qc, kTs); // optional: its Q per step, 2 × 2
static_assert(kPlantD.has_value() && kQd.has_value());
```

## Description

- `design::discretize_process_noise(A, G, Qc, Ts);`: Computes the covariance that a continuous process noise adds to a sampled model over one period.

```cpp
template<size_t NX, size_t NW, typename T>
constexpr damp::optional<Matrix<NX, NX, T>> design::discretize_process_noise(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NW, T>& G,
    const Matrix<NW, NW, T>& Qc,
    T Ts);
```

Take the model from `discretize` at the same Ts:

The result is a full NX × NX covariance on the states, so the discrete model has G = I.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `A` | `Matrix<NX, NX, T>` | State matrix of the continuous plant (NX × NX). |
| `G` | `Matrix<NX, NW, T>` | Input matrix of the process noise (NX × NW). |
| `Qc` | `Matrix<NW, NW, T>` | Density of the process noise on the inputs of G, (units of w)²·s, NW × NW, positive semidefinite. |
| `Ts` | `T` | Sample period [s], finite and positive. |

## Output arguments

The covariance per step (NX × NX, symmetric), or `damp::nullopt` when an entry or the result is not finite, or when `Ts` is not finite and positive.

## Algorithm

For $\dot x = A x + G w$ with white $w$ of intensity (power spectral density) $Q_c$, the noise a sampled model accumulates over one period has covariance

$$
Q_d = \int_0^{T_s} e^{A\tau} G Q_c G^\top e^{A^\top \tau}\, d\tau .
$$

One matrix exponential gives it exactly (Van Loan, 1978):

$$
\exp\!\left( \begin{bmatrix} -A & G Q_c G^\top \\ 0 & A^\top \end{bmatrix} T_s \right)
     = \begin{bmatrix} M_{11} & M_{12} \\ 0 & M_{22} \end{bmatrix}, \quad
   Q_d = M_{22}^\top M_{12}.
$$

For a short period $Q_d \approx G Q_c G^\top T_s$; the exact form keeps the correlation the dynamics build between states within a sample (a double integrator's position picks up $T_s^3/3$ of the velocity noise). It is computed without that exponential, whose product cancels on a fast stable mode: by the integral's own series over a fraction of the period, then doubled up to $T_s$.

## Compare with MATLAB®

Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which does this step inside.

## References

- "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3), https://doi.org/10.1109/TAC.1978.1101743
- "Optimal State Estimation" (Simon, 2006), §8.1

## See also

- `design::discretize_lqr_cost`, the same construction for an LQR cost integral
