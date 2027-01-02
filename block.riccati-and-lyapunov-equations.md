# Riccati and Lyapunov equations

Solves the discrete and continuous algebraic Riccati equations, `damp::dare` and `damp::care`, for their stabilizing solutions. Solves the continuous and discrete Lyapunov equations, `damp::lyap` and `damp::dlyap`, for X or for its Cholesky factor.

Header <damp/design/riccati.hpp>, Header <damp/design/lyapunov.hpp>, Category Matrices

## Overview

The algebraic Riccati equations are the steady state of an LQ regulator and of a Kalman filter: their stabilizing solution X is the cost-to-go matrix of the one and the error covariance of the other. `dare` and `care` are math tools: they return X, certified, and no gain. To design an LQ law on a plant, call `design::state_feedback`, which solves through them and returns the gain and the runtime; for a filter, `design::kalman`. MATLAB®'s bare gains [K, S, e] are `matlab::lqr`, `matlab::dlqr`, and `matlab::lqry`.

The solvers are `damp::dare` and `damp::care`, in namespace damp, not `design::`, although the header is in design/.

#### Example

```cpp
constexpr double kTs = 0.01;
constexpr Matrix A{{1.0, kTs}, {0.0, 1.0}}; // a double integrator, sampled at kTs
constexpr Matrix B{{kTs * kTs / 2.0}, {kTs}};
constexpr Matrix Q{{1.0, 0.0}, {0.0, 1.0}};
constexpr Matrix R{{1.0}};
constexpr auto   X = dare(A, B, Q, R); // optional: the stabilizing solution
static_assert(X.has_value());

constexpr Matrix Ac{{0.0, 1.0}, {0.0, 0.0}}; // the same plant, continuous
constexpr Matrix Bc{{0.0}, {1.0}};
constexpr auto   Xc = care(Ac, Bc, Q, R);
```

Each returns an empty optional when the weights are not valid, the plant is not stabilizable, or no solution passes the certificate: a matrix that does not solve the equation is never returned. The solvers iterate, a number of steps that depends on the data, under fixed caps: call them in a design, not on a tick. They work in float and in double.

A Lyapunov equation is linear in X, and its solution measures a stable system: the controllability and observability Gramians, the steady-state covariance of a state driven by white noise, and the matrix P of a quadratic Lyapunov function V(x) = xᵀ P x, whose existence proves A stable. `stability::controllability_gramian` and `stability::observability_gramian` solve these for a model's Gramians.

#### Example

```cpp
constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}}; // Hurwitz: poles −1 and −2
constexpr Matrix B{{0.0}, {1.0}};
constexpr Matrix BBt = B * B.transpose();
constexpr auto   Wc = lyap(A, BBt);              // A Wc + Wc Aᵀ + B Bᵀ = 0: the controllability Gramian
constexpr auto   R = lyapunov_cholesky(A, B);    // Wc = Rᵀ R, without forming Wc
constexpr auto   P = lyap(A.transpose(), Matrix{{1.0, 0.0}, {0.0, 1.0}}); // V(x) = xᵀ P x, V̇ = −xᵀ x
```

As the Riccati solvers are, `damp::lyap` and `damp::dlyap` are in namespace damp, not `design::`, although the header is in design/. Each returns an empty optional when the equation has no unique solution or the Schur reduction does not converge. The Schur reduction iterates, a number of steps that depends on the data: call these in a design or an analysis, not on a tick. Where X is ill-conditioned, as the Gramian of a nearly uncontrollable system is in float, solve for its Cholesky factor with `lyapunov_cholesky`, which keeps the small eigenvalues that X loses.

## Functions

- `dare(A, B, Q, R, N, method);`: Solves the discrete algebraic Riccati equation (DARE) for its stabilizing solution X, without a gain.

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr damp::optional<Matrix<NX, NX, T>> dare(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{},
    DAREMethod method = DAREMethod::Auto);
```

Finds the unique stabilizing solution X of the control-form equation

$$
A^\top X A - X - (A^\top X B + N)(R + B^\top X B)^{-1}(B^\top X A + N^\top) + Q = 0,
$$

the cost-to-go matrix of the LQ regulator with weights Q, R, and N. The LQ law around it, its gain and its runtime, is `design::state_feedback`'s; this is the equation alone.

The steady-state Kalman filter solves the same equation on the dual plant. For $x_{k+1} = A x_k + G w_k$ and $y_k = C x_k + v_k$, with w of covariance W and v of covariance V, `dare(A.transpose(), C.transpose(), G * W * G.transpose(), V)` returns P, the steady-state covariance of the predicted estimate. `design::kalman` returns P with the filter's gain; call the dual form only when P itself is the goal.

Returns `damp::nullopt`, never an X that does not solve the equation, when:

- Q is not symmetric positive semidefinite (Q − N R⁻¹ Nᵀ when R > 0);

- R is not symmetric positive semidefinite (positive definite for SDA), or the joint weight [[Q, N], [Nᵀ, R]] is not positive semidefinite;

- (A, B) is not stabilizable, or a mode on the unit circle is unseen by Q;

- no answer passes the certificate: a small residual and a Schur-stable closed loop A − BK.

Warning

Iterative (data-dependent step count): design time, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | State transition matrix (NX × NX). |
| `B` | Input matrix (NX × NU); for the filter dual, pass Cᵀ. |
| `Q` | State cost / process weight (NX × NX, positive semidefinite). |
| `R` | Input cost / measurement weight (NU × NU; for dual, NY × NY). |
| `N` | Cross-term matrix (NX × NU, default: zero). |
| `method` | `DAREMethod::Auto` (default) selects SDA when R > 0, QZ when R is singular. `DAREMethod::SDA` forces SDA (requires R positive definite). `DAREMethod::QZ` forces QZ (handles R positive semidefinite). |

Returns: Solution matrix X (NX × NX, positive semidefinite) or `damp::nullopt` on failure.

#### Algorithm

Two solvers, each doing what the other does not. SDA, the structure-preserving doubling algorithm, converges quadratically and needs R > 0. QZ finds the stable deflating subspace of the extended symplectic pencil by its ordered generalized Schur form; it inverts neither R nor A, so it takes a singular or tiny R and a singular A. Either answer is polished by Newton steps (Hewer's iteration) to the n·ε rounding floor of the residual. With `DAREMethod::Auto`, an SDA answer that does not certify on a stabilizable pair (a tiny R, or Q = 0 with an unstable A) is retried with QZ, and where QZ's does not either (in float, a large R on an unstable plant), with Hewer's iteration from the solution for Q = 0.

The result is certified: its relative residual must be at most 32·n·ε times its rounding floor, and A − BK must be Schur stable with no pole on the unit circle to within roundoff, so a non-stabilizing fixed point (SDA's X = 0 for Q = 0 with an unstable A, or the maximal solution when Q does not see a marginal mode) is refused. A Schur-stable A − BK is itself the proof that (A, B) is stabilizable; only a closed-loop pole within √ε of the unit circle gets the PBH rank tests, on (A, B) and on the cost's dual, so an uncontrollable marginal mode, or one Q does not see, is refused wherever roundoff puts its pole in that band, without a rank test per open-loop pole.

Note

Compare with MATLAB®'s idare(A, B, Q, R, N).

#### References

- "Optimal Control" (Anderson & Moore, 1990), Chapter 4
- "Structure-Preserving Algorithms for Periodic Discrete-Time Algebraic Riccati Equations" (Chu et al., 2004)
- "A Generalized Eigenvalue Approach for Solving Riccati Equations" (Van Dooren, 1981), SIAM J. Sci. Stat. Comput. 2(2)
- "An iterative technique for the computation of the steady state gains for the discrete optimal regulator" (Hewer, 1971)

#### See also

- `design::kalman` — the filter's DARE and its steady-state gain (this dual)
- `design::state_feedback` — the LQ law: the control DARE, its gain K, and the runtime

- `care(A, B, Q, R, N);`: Solves the continuous algebraic Riccati equation (CARE) for its stabilizing solution X, without a gain.

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr damp::optional<Matrix<NX, NX, T>> care(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NX, NX, T>& Q,
    const Matrix<NU, NU, T>& R,
    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{});
```

Finds the unique stabilizing solution X of

$$
A^\top X + X A - (X B + N) R^{-1} (B^\top X + N^\top) + Q = 0,
$$

the continuous-time counterpart of `dare()`. It gives the continuous gain of `design::state_feedback` on a continuous plant with no Ts (and `matlab::lqr`); the sampled LQ designs (LQR, LQI, LQG, and LQGI) discretize the plant and solve `dare()` instead.

Returns `damp::nullopt`, never an X that does not solve the equation, when:

- Q is not symmetric positive semidefinite, or Q − N R⁻¹ Nᵀ is not;

- R is not symmetric positive definite;

- no stabilizing solution exists ((A, B) not stabilizable, or a mode on the imaginary axis unseen by Q), or none passes the certificate: a small residual and a Hurwitz closed loop A − BK.

Warning

Iterative (data-dependent iteration count): design time, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix (NX × NX). |
| `B` | Input matrix (NX × NU). |
| `Q` | State cost matrix (NX × NX, positive semidefinite). |
| `R` | Input cost matrix (NU × NU, positive definite). |
| `N` | Cross-term matrix (NX × NU, default: zero). |

Returns: Stabilizing solution X (NX × NX, symmetric positive semidefinite) or `damp::nullopt` on failure.

#### Algorithm

Laub's Schur method: the Hamiltonian $H = \begin{bmatrix} A & -G \\ -Q & -A^\top \end{bmatrix}$, $G = B R^{-1} B^\top$ (the cross term N folded into A and Q first), is balanced by Benner's symplectic scaling, reduced to real Schur form, and reordered so its NX stable eigenvalues lead. The leading Schur vectors $[U_{11}; U_{21}] $ span the stabilizing subspace, and $X = U_{21} U_{11}^{-1}$, mapped back from the balanced scaling. X is then polished by Newton steps (Kleinman's iteration) to the n·ε rounding floor of its residual, and certified as `dare()`'s is: a relative residual at most 32·n·ε times its rounding floor, and a Hurwitz A − BK with no pole on the imaginary axis to within roundoff.

Note

Compare with MATLAB®'s icare(A, B, Q, R) and care(A, B, Q, R).

#### References

- "Optimal Control" (Anderson & Moore, 1990), §3.3
- "A Schur method for solving algebraic Riccati equations" (Laub, 1979), IEEE TAC, https://doi.org/10.1109/TAC.1979.1102178
- "Symplectic Balancing of Hamiltonian Matrices" (Benner, 2001), SIAM J. Sci. Comput. 22(5), https://doi.org/10.1137/S1064827500367993
- "On an iterative technique for Riccati equation computations" (Kleinman, 1968)

#### See also

- `dare()` — the discrete-time counterpart

- `lyap(A, Q);`: Solves the continuous Lyapunov equation A X + X Aᵀ + Q = 0.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<Matrix<NX, NX, T>> lyap(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NX, T>& Q);
```

The unique solution exists iff $A$ and $-A$ share no eigenvalue ($\lambda_i + \lambda_j \neq 0$ for all $i, j$). For a Hurwitz $A$ and symmetric positive-semidefinite $Q$, $X$ is symmetric positive semidefinite and equals $\int_0^\infty e^{At} Q\, e^{A^\top t}\,dt$: the continuous controllability Gramian when $Q = BB^\top$, and the observability Gramian of `lyap(A.transpose(), C.transpose() * C)` (`stability::controllability_gramian` and `stability::observability_gramian` call it so). Q need not be symmetric.

Warning

Runs a Schur form (data-dependent iteration count): design time, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix (NX × NX). |
| `Q` | Right-hand side (NX × NX). |

Returns: Solution X (NX × NX), exactly symmetric when Q is, or `damp::nullopt` if A and −A share an eigenvalue (to 64·NX·ε of the Schur form's largest entry), the Schur reduction fails, an entry of X overflows, or the residual stays large.

#### Algorithm

Bartels–Stewart: A is balanced and reduced to complex Schur form, the equation is solved column by column on the triangular factor, and X is mapped back. O(NX³). The residual is then checked entry by entry in balanced units, and where it is not small, up to three more solves on the same Schur form refine X. So a companion matrix keeps its digits however slow or fast its poles are.

Note

Compare with MATLAB®'s lyap(A, Q), which solves the same equation.

#### References

- "Solution of the Matrix Equation AX + XB = C" (Bartels & Stewart, 1972), Comm. ACM 15(9)
- "Matrix Computations" (Golub & Van Loan, 2013), §7.6.3.

#### See also

- `dlyap()` — the discrete-time counterpart; `lyapunov_cholesky()` for the factor of X.

- `dlyap(A, Q);`: Solves the discrete Lyapunov (Stein) equation A X Aᵀ − X + Q = 0.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<Matrix<NX, NX, T>> dlyap(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NX, T>& Q);
```

The unique solution exists iff no product of eigenvalues satisfies $\lambda_i \lambda_j = 1$. For a Schur-stable $A$ (all $|\lambda| < 1$) and symmetric positive-semidefinite $Q$, $X = \sum_{k=0}^{\infty} A^k Q (A^\top)^k$: the discrete controllability Gramian when $Q = BB^\top$, and the steady-state covariance of $x_{k+1} = A x_k + w_k$ when Q is the covariance of the white noise w.

Warning

Runs a Schur form (data-dependent iteration count): design time, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | State transition matrix (NX × NX). |
| `Q` | Right-hand side (NX × NX). |

Returns: Solution X (NX × NX), exactly symmetric when Q is, or `damp::nullopt` if some λᵢλⱼ = 1, the Schur reduction fails, an entry of X overflows, or the residual stays large.

#### Algorithm

Bartels–Stewart on the complex Schur form, as `lyap()`. O(NX³).

Note

Compare with MATLAB®'s dlyap(A, Q), which solves the same equation.

#### References

- "Solution of the Matrix Equation AX + XB = C" (Bartels & Stewart, 1972), Comm. ACM 15(9)

#### See also

- `lyap()` — the continuous-time counterpart; `discrete_lyapunov_cholesky()` for the factor of X.

- `lyapunov_cholesky(A, B);`: Computes the Cholesky factor R of the continuous Lyapunov solution, A X + X Aᵀ + B Bᵀ = 0 with X = RᵀR.

```cpp
template<size_t NX, size_t NU, typename T>
constexpr damp::optional<Matrix<NX, NX, T>> lyapunov_cholesky(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B);
```

Hammarling's method computes R directly, never forming X, for a Hurwitz A. X is a Gramian when B is the input matrix (or Cᵀ with Aᵀ for the observability Gramian), and a Gramian of a nearly uncontrollable system is too ill-conditioned for `cholesky(lyap(…))` in floating point: its small eigenvalues are lost in X, while R carries them. R is upper triangular with a nonnegative diagonal; B may have any number of columns.

Warning

Runs a Schur form (data-dependent iteration count): design time, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix (NX × NX), Hurwitz. |
| `B` | Input matrix (NX × NU). |

Returns: R (NX × NX), or `damp::nullopt` if A is not Hurwitz, the Schur reduction fails, an entry of R overflows, or an entry of RᵀR is off by more than √ε where A and B do not account for it.

Note

Compare with MATLAB®'s lyapchol(A, B), which returns the same R.

#### References

- "Numerical Solution of the Stable, Non-negative Definite Lyapunov Equation" (Hammarling, 1982), IMA J. Numer. Anal. 2(3)

- `discrete_lyapunov_cholesky(A, B);`: Computes the Cholesky factor R of the discrete Lyapunov solution, A X Aᵀ − X + B Bᵀ = 0 with X = RᵀR.

```cpp
template<size_t NX, size_t NU, typename T>
constexpr damp::optional<Matrix<NX, NX, T>> discrete_lyapunov_cholesky(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B);
```

Hammarling's method for a Schur-stable A (all |λ| < 1), as `lyapunov_cholesky()`.

Warning

Runs a Schur form (data-dependent iteration count): design time, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | State transition matrix (NX × NX), Schur stable. |
| `B` | Input matrix (NX × NU). |

Returns: R (NX × NX), or `damp::nullopt` as `lyapunov_cholesky()`, A not Schur stable in place of not Hurwitz.

Note

Compare with MATLAB®'s dlyapchol(A, B), which returns the same R.

#### References

- "Numerical Solution of the Stable, Non-negative Definite Lyapunov Equation" (Hammarling, 1982), IMA J. Numer. Anal. 2(3), §6

## DAREMethod

Selects the solver `dare()` uses.

| Value | Meaning |
| --- | --- |
| `Auto` | SDA when R > 0, QZ when R is singular or SDA fails, then Newton steps from the solution for Q = 0. |
| `SDA` | Structure-preserving doubling: needs R > 0. |
| `QZ` | Ordered generalized Schur form of the extended symplectic pencil: R ≥ 0. |

## Algorithm

Each solver balances A and reduces it once to the complex Schur form A = D·U·S·Uᴴ·D⁻¹ (D the balancing diagonal, U unitary, S upper triangular) and then solves column by column on S, so every pivot is a scalar: Bartels and Stewart's method for X, Hammarling's for its Cholesky factor. The cost is O(NX³) time and O(NX²) storage.

## References

- "Solution of the Matrix Equation AX + XB = C" (Bartels & Stewart, 1972), Comm. ACM 15(9)
- "Numerical Solution of the Stable, Non-negative Definite Lyapunov Equation" (Hammarling, 1982), IMA J. Numer. Anal. 2(3)
