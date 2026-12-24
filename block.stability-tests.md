# Stability tests

Tests a linear model's stability, controllability, and observability, and computes its Gramians.

Header <damp/design/stability.hpp>, Category Model checks and reduction

## Overview

Check a plant before you design on it. Each test takes a `StateSpace` and reads its time domain from `.Ts`: a continuous model is stable when every eigenvalue of A has Re λ < 0, a discrete one when every eigenvalue has |λ| < 1.

#### Example

```cpp
// An inverted pendulum's upright, θ from vertical: unstable, and the torque reaches both states
constexpr StateSpace upright{.A = {{0.0, 1.0}, {9.81, -0.2}}, .B = {{0.0}, {2.0}}, .C = {{1.0, 0.0}}};
static_assert(!stability::is_stable(upright));
static_assert(stability::is_controllable(upright) && stability::is_observable(upright));
constexpr double margin = stability::stability_margin(upright); // about −3.0: a pole 3 rad/s into the right half plane
```

Which test for which question:

- `is_stable` and `stability_margin`: does the model decay, and by how much?

- `is_controllable` and `is_stabilizable`: can a state feedback place every pole, or at least move every unstable one? A design refuses a plant that is not stabilizable.

- `is_observable`: can a filter estimate every state from the readings?

- `controllability_gramian` and `observability_gramian`: how strongly, for a stable model; the balanced reduction of `design::balanced_reduction` starts from them.

- `controllability_matrix` and `observability_matrix`: the Kalman matrices, for teaching and for small models. The tests above decide the rank without forming them.

The eigenvalues come from `mat::compute_eigenvalues`: closed form to N = 2, Francis QR above.

## Functions

- `stability::controllability_matrix(A, B);`: Forms the controllability matrix [B, AB, A²B, …, Aⁿ⁻¹B].

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr Matrix<NX, NX * NU, T> controllability_matrix(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B);
```

The pair (A, B) is controllable if and only if it has full row rank. Its columns line up with the dominant mode as n grows, so `is_controllable` decides the rank another way.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |
| `B` | Input matrix. |

Returns: The NX × NX·NU controllability matrix.

Note

Compare with MATLAB®'s ctrb.

- `stability::observability_matrix(A, C);`: Forms the observability matrix [C; CA; CA²; …; CAⁿ⁻¹].

```cpp
template<size_t NX, size_t NY, typename T = double>
constexpr Matrix<NX * NY, NX, T> observability_matrix(
    const Matrix<NX, NX, T>& A,
    const Matrix<NY, NX, T>& C);
```

The pair (A, C) is observable if and only if it has full column rank; `is_observable` decides the rank another way.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |
| `C` | Output matrix. |

Returns: The NX·NY × NX observability matrix.

Note

Compare with MATLAB®'s obsv.

- `stability::controllability_gramian(sys);`: Computes the controllability Gramian W_c of a model, in its time domain.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<Matrix<NX, NX, T>> controllability_gramian(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Solves the Lyapunov equation that measures how strongly each state direction is excited by the input, continuous or discrete as `sys.Ts` says:

- continuous (Ts = 0): $A W_c + W_c A^\top + B B^\top = 0$

- discrete (Ts > 0): $A W_c A^\top - W_c + B B^\top = 0$ $W_c$ is positive definite if and only if $(A,B)$ is controllable. The Gramian is finite only for a stable $A$ (Hurwitz / Schur); an unstable $A$ returns `damp::nullopt` even when the Lyapunov equation itself is solvable. Only A, B, and Ts are read.

```cpp
constexpr StateSpace sys{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr auto       Wc = stability::controllability_gramian(sys); // continuous: Ts = 0
```

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete. |

Returns: W_c (NX × NX), or `damp::nullopt` if A is not stable, the solve is singular, or Ts gives no time domain (negative or not finite).

Note

Compare with MATLAB®'s `gram(sys, 'c')`.

#### See also

- `observability_gramian`, `lyap`, and `dlyap`.

- `stability::observability_gramian(sys);`: Computes the observability Gramian W_o of a model, in its time domain.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<Matrix<NX, NX, T>> observability_gramian(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Solves the dual Lyapunov equation that measures how strongly each state direction shows up in the output, continuous or discrete as `sys.Ts` says:

- continuous (Ts = 0): $A^\top W_o + W_o A + C^\top C = 0$

- discrete (Ts > 0): $A^\top W_o A - W_o + C^\top C = 0$ $W_o$ is positive definite if and only if $(A,C)$ is observable. The Gramian is finite only for a stable $A$; an unstable $A$ returns `damp::nullopt`. Only A, C, and Ts are read.

| Argument | Meaning |
| --- | --- |
| `sys` | Model, continuous or discrete. |

Returns: W_o (NX × NX), or `damp::nullopt` if A is not stable, the solve is singular, or Ts gives no time domain (negative or not finite).

Note

Compare with MATLAB®'s `gram(sys, 'o')`.

#### See also

- `controllability_gramian`, `lyap`, and `dlyap`.

- `stability::rank(M);`: Returns the numerical rank of a matrix, as `mat::rank` does.

```cpp
template<size_t R, size_t C, typename T>
constexpr size_t rank(const Matrix<R, C, T>& M);
```

| Argument | Meaning |
| --- | --- |
| `M` | Input matrix. |

Returns: The number of singular values above the default tolerance.

- `stability::rank(M, tol);`: Returns the numerical rank of a matrix to a relative tolerance: singular values ≤ tol·σ_max count as zero.

```cpp
template<size_t R, size_t C, typename T>
constexpr size_t rank(const Matrix<R, C, T>& M, T tol);
```

- `stability::is_controllable(A, B);`: Returns whether the pair (A, B) is controllable.

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr bool is_controllable(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B);
```

The controllable subspace, built by the staircase construction, has dimension NX. The tolerance NX·64·eps is relative to the plant's fastest rate and to B, so the answer is invariant to the signal and time units.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |
| `B` | Input matrix. |

Returns: true if (A, B) is controllable.

- `stability::is_observable(A, C);`: Returns whether the pair (A, C) is observable.

```cpp
template<size_t NX, size_t NY, typename T = double>
constexpr bool is_observable(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C);
```

Dual of `is_controllable()`: the controllable subspace of (Aᵀ, Cᵀ) has dimension NX.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |
| `C` | Output matrix. |

Returns: true if (A, C) is observable.

- `stability::is_controllable(sys);`: Returns whether a model's pair (A, B) is controllable: its input reaches every state.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr bool is_controllable(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

As `is_controllable`(A, B): controllability does not depend on the time domain, so Ts is not read.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space model; only A and B are used. |

Returns: true if (A, B) is controllable.

- `stability::is_observable(sys);`: Returns whether a model's pair (A, C) is observable: its readings show every state.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr bool is_observable(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

As `is_observable`(A, C): observability does not depend on the time domain, so Ts is not read.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space model; only A and C are used. |

Returns: true if (A, C) is observable.

- `stability::is_stabilizable(sys);`: Returns whether a model's pair (A, B) is stabilizable: every mode its input cannot reach is stable.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr bool is_stabilizable(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

(A, B) is stabilizable iff every uncontrollable eigenvalue of A is stable: |λ| < 1 (discrete, sys.Ts > 0) or Re λ < 0 (continuous, sys.Ts = 0). An eigenvalue λ is uncontrollable when rank([λI − A, B]) < n (the PBH test).

The pair is balanced first, by a diagonal scaling, so the verdict does not depend on the units of the states. An eigenvalue within √ε of the boundary (relative to ‖A‖ when continuous) counts as unstable: one on it (an integrator, a random-walk disturbance) is computed to roundoff on either side, and the Riccati certificates use the same band.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space model; only A, B and Ts are used. |

Returns: true if (A, B) is stabilizable.

#### References

- "Optimal Control" (Anderson & Moore, 1990), §2.4

- `stability::is_stable(sys);`: Returns whether a model is stable, in the time domain its Ts gives.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr bool is_stable(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Continuous (sys.Ts = 0): every eigenvalue of A has Re(λ) < 0. Discrete (sys.Ts > 0): every eigenvalue has |λ| < 1. An eigenvalue computation that does not converge reports unstable.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space model; only A and Ts are used. |

Returns: true if every pole is inside the domain's stability region.

Note

Compare with MATLAB®'s isstable(sys).

- `stability::stability_margin(sys);`: Returns the distance from a model's poles to its stability boundary, positive inside.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr T stability_margin(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Continuous (sys.Ts = 0): −max Re(λ), the distance to the imaginary axis. Discrete (sys.Ts > 0): 1 − max |λ|, the distance to the unit circle. Positive is stable; a non-converged eigenvalue computation returns −1. A system with no states (a static gain) returns 1 when discrete and the largest finite T when continuous.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space model; only A and Ts are used. |

Returns: Stability margin (positive = stable, negative = unstable).

- `stability::closed_loop_poles(A, B, K);`: Computes the poles of a plant under state feedback u = −K·x, the eigenvalues of A − B·K.

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr damp::optional<damp::array<damp::complex<T>, NX>> closed_loop_poles(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NU, NX, T>& K);
```

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |
| `B` | Control input matrix. |
| `K` | State feedback gain matrix (u = -K*x). |

Returns: The closed-loop pole locations (eigenvalues as complex numbers), or `damp::nullopt` when the eigenvalue computation does not converge.
