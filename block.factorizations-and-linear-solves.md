# Factorizations and linear solves

Solves the linear system AX = B: `mat::solve` picks Cholesky or LU, and the Cholesky, LDLᵀ, LU, and triangular solves can be called by name. Factors a matrix: Cholesky, LDLᵀ with rook pivoting, LU with partial pivoting, and thin and full QR by Householder reflections.

Header <damp/matrix/solve.hpp>, Header <damp/matrix/decomposition.hpp>, Category Matrices and matrix operations

## Overview

Use a solve wherever a formula has an inverse in it. $A^{-1} b$ is a solve, not an inverse and a product: the solve does less work and loses fewer digits. Solve, don't invert. Which call for which problem:

- a square A: `mat::solve(A, B)`, which takes Cholesky when A is symmetric positive definite and LU with partial pivoting otherwise;

- a symmetric positive definite A, such as a covariance or a cost Hessian: `mat::cholesky_solve(A, B)`, about half the work of LU;

- a symmetric A that is not definite, such as a KKT system: `mat::ldlt_solve(A, B)`;

- many right-hand sides that arrive at different times: factor once with `mat::cholesky` or `mat::lu_decomposition`, then solve each with the substitutions, `mat::forward_substitute` and `mat::backward_substitute_transpose` on a Cholesky factor;

- more equations than unknowns, in the least-squares sense: `mat::qr_decompose(A)`, then `mat::solve(qr.R.upper_triangle(), qr.Q.transpose() * b)`, or `mat::pseudo_inverse(A)` when A may lose rank.

#### Example

```cpp
constexpr Matrix K{{4.0, 1.0}, {1.0, 3.0}};
constexpr ColVec b{1.0, 2.0};
constexpr auto   x = mat::solve(K, b);          // optional: empty where K is singular
constexpr auto   xc = mat::cholesky_solve(K, b); // K symmetric positive definite: half the work
static_assert(x.has_value() && xc.has_value());

// A line y = c0 + c1·t through three readings, in the least-squares sense
constexpr Matrix A{{1.0, 0.0}, {1.0, 1.0}, {1.0, 2.0}};
constexpr ColVec y{1.0, 2.9, 5.1};
constexpr auto   qr = mat::qr_decompose(A);
constexpr auto   c = mat::solve(qr.R.upper_triangle(), qr.Q.transpose() * y); // optional: c0, c1
```

Every solve returns a `damp::optional`, empty when A is singular to working precision or holds a NaN or ±Inf: test it with `if (x)` before reading `x.value()`. No solve returns a matrix of NaN. The solves do not iterate: each runs a fixed number of steps set by the sizes, so they are as safe on a tick as in a design, in float, double, or `damp::complex`. `mat::inverse` is there for the rare case where the inverse matrix itself is the result.

Factor a matrix yourself when you need the factor, or when you solve with one matrix many times. A Cholesky factor L of a covariance P = L Lᵀ draws correlated noise and is the square root a square-root filter carries; LDLᵀ counts a symmetric matrix's negative eigenvalues; QR gives an orthonormal basis of a matrix's columns and solves least squares; LU and Cholesky, factored once, solve for each new right-hand side with two substitutions.

#### Example

```cpp
constexpr Matrix A{{2.0, 1.0, 1.0}, {4.0, 3.0, 3.0}, {8.0, 7.0, 9.0}};
constexpr auto   lu = mat::lu_decomposition(A); // optional: P·A = L·U
static_assert(lu.has_value());
constexpr auto   L = damp::get<0>(lu.value()); // unit lower triangular
constexpr auto   U = damp::get<1>(lu.value()); // upper triangular
constexpr auto   piv = damp::get<2>(lu.value()); // row i of P·A is row piv[i] of A

constexpr Matrix P{{4.0, 2.0}, {2.0, 3.0}};
constexpr auto   C = mat::cholesky(P); // optional: P = C·Cᵀ, empty unless P is positive definite
```

Each factorization returns an optional, empty when the matrix cannot be factored stably: singular to working precision, not positive definite for Cholesky, or holding a NaN or ±Inf. The tests are relative to the entries, so scaling the matrix does not change the verdict. None of them is a rank test: decide rank with `mat::rank`. The factorizations do not iterate: each runs a fixed number of steps set by the sizes, in float, double, or `damp::complex`.

## Functions

- `mat::solve(A, B);`: Solves AX = B for a square A, by Cholesky when A is symmetric (Hermitian) and by LU otherwise.

```cpp
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> solve(const Matrix<N, N, T>& A, const Matrix<N, M, T>& B);
```

The one call for a square system. Use it wherever a formula reads $A^{-1} B$: it is cheaper and more accurate than `inverse()` and a product. B holds one right-hand side per column, a `ColVec` for one. Returns `damp::nullopt` when A is singular to working precision or holds a NaN or ±Inf.

```cpp
constexpr Matrix A{{2.0, 1.0}, {1.0, 3.0}};
constexpr ColVec b{3.0, 5.0};
constexpr auto   x = mat::solve(A, b); // optional: x = (0.8, 1.4)
static_assert(x.has_value());
```

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |
| `B` | Right-hand sides, one per column. |

Returns: X, or `damp::nullopt` if both factorizations refuse A.

#### Algorithm

Cholesky reads only the lower triangle, so its backward error includes the asymmetry of A. The Cholesky path is therefore taken only when each pair aᵢⱼ, conj(aⱼᵢ) agrees to 4·ε of its scale (the tolerance of `is_symmetric_or_hermitian()` is N·64·ε, meant for validating inputs); any other A goes to LU, which is backward stable. A symmetric A that Cholesky refuses falls back to LU. An A symmetric only to N·64·ε (a product such as C·P·Cᵀ + R) that LU refuses falls back to Cholesky, whose per-pivot floor 16·(i+1)·ε is up to 4N times looser than LU's N·64·ε; its backward error is then bounded by that asymmetry.

Note

Compare with MATLAB®'s mldivide(A, B) and linsolve(A, B).

#### See also

- `cholesky_solve()`, `lu_solve()`

- `mat::solve(L, B);`: Solves LX = B for a lower-triangular L by forward substitution.

```cpp
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, damp::remove_const_t<T>>> solve(
    const LowerTriangle<N, T>& L,
    const Matrix<N, M, damp::remove_const_t<T>>& B);
```

Pass the lower triangle of a named matrix as `M.lower_triangle()`: only the lower triangle and the diagonal are read. On a temporary, `lower_triangle()` returns a full copy, which the general `solve(A, B)` takes instead. Returns `damp::nullopt` when a diagonal entry is zero or not finite, under -ffast-math too.

| Argument | Meaning |
| --- | --- |
| `L` | Lower-triangular view, `M.lower_triangle()`. |
| `B` | Right-hand sides, one per column. |

Returns: X, or `damp::nullopt` for a zero or non-finite diagonal entry.

- `mat::solve(U, B);`: Solves UX = B for an upper-triangular U by backward substitution.

```cpp
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, damp::remove_const_t<T>>> solve(
    const UpperTriangle<N, T>& U,
    const Matrix<N, M, damp::remove_const_t<T>>& B);
```

Pass the upper triangle of a named matrix as `M.upper_triangle()`, such as the R of `mat::qr_decompose`: only the upper triangle and the diagonal are read. On a temporary, `upper_triangle()` returns a full copy, which the general `solve(A, B)` takes instead. Returns `damp::nullopt` when a diagonal entry is zero or not finite, under -ffast-math too.

| Argument | Meaning |
| --- | --- |
| `U` | Upper-triangular view, `M.upper_triangle()`. |
| `B` | Right-hand sides, one per column. |

Returns: X, or `damp::nullopt` for a zero or non-finite diagonal entry.

- `mat::cholesky_solve(A, B);`: Solves AX = B for a symmetric (Hermitian) positive definite A, by Cholesky, A = L Lᴴ.

```cpp
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> cholesky_solve(
    const Matrix<N, N, T>& A,
    const Matrix<N, M, T>& B);
```

About half the work of `lu_solve()`, for a covariance, a Gramian, or a cost Hessian. Only the lower triangle of A is read. Returns `damp::nullopt` when `cholesky()` refuses A: not positive definite to working precision, or a NaN or ±Inf entry.

Note

Prefer this over forming $A^{-1}$ then multiplying.

| Argument | Meaning |
| --- | --- |
| `A` | Symmetric (Hermitian) positive definite matrix. |
| `B` | Right-hand sides, one per column. |

Returns: X, or `damp::nullopt` when A is not positive definite.

#### See also

- `cholesky()`, `solve()`

- `mat::lu_solve(A, B);`: Solves AX = B for a square A by LU with partial pivoting.

```cpp
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> lu_solve(
    const Matrix<N, N, T>& A,
    const Matrix<N, M, T>& B);
```

Takes any square A, symmetric or not. Returns `damp::nullopt` when `lu_decomposition()` refuses A: singular to working precision, or a NaN or ±Inf entry.

Note

Prefer this over forming $A^{-1}$ then multiplying.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |
| `B` | Right-hand sides, one per column. |

Returns: X, or `damp::nullopt` when A is singular or not finite.

#### See also

- `lu_decomposition()`, `solve()`

- `mat::inverse(A);`: Inverts a square matrix by solving AX = I.

```cpp
template<size_t N, typename T>
constexpr damp::optional<Matrix<N, N, T>> inverse(const Matrix<N, N, T>& A);
```

Solves $A X = I$ as `solve()` does: Cholesky when A is symmetric positive definite, else LU with partial pivoting. Prefer `solve()` (or `cholesky_solve()` and `lu_solve()`) wherever the inverse is only a step to a product, $A^{-1} b$ or $A^{-1} B$: a solve is cheaper and more accurate than forming the inverse and multiplying by it. Use this only when the inverse matrix itself is the result.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: A⁻¹, or `damp::nullopt` if both factorizations refuse A (A singular or not finite).

Note

Compare with MATLAB®'s inv(A).

#### See also

- `solve()`, `cholesky_solve()`, `lu_solve()`

- `mat::forward_substitute(L, b);`: Solves Lx = b by forward substitution, without checking L's diagonal.

```cpp
template<size_t N, typename T>
constexpr ColVec<N, T> forward_substitute(const Matrix<N, N, T>& L, const ColVec<N, T>& b);
```

For a factor already accepted: the L of `mat::cholesky`, or the unit lower-triangular L of `mat::lu_decomposition`. Only the lower triangle and the diagonal are read. A zero diagonal entry divides by zero; when the factor may be singular, call `mat::solve(L.lower_triangle(), b)`, which returns an empty optional instead.

| Argument | Meaning |
| --- | --- |
| `L` | Nonsingular lower-triangular factor. |
| `b` | Right-hand side. |

Returns: x with Lx = b.

- `mat::backward_substitute_transpose(L, b);`: Solves Lᴴx = b (Lᵀx = b for real T) by backward substitution on a lower factor L, without checking its diagonal.

```cpp
template<size_t N, typename T>
constexpr ColVec<N, T> backward_substitute_transpose(
    const Matrix<N, N, T>& L,
    const ColVec<N, T>& b);
```

Reads Lᴴ(i, j) as `conj(L(j, i))`, so no transposed copy is made. With `forward_substitute()` it solves L Lᴴ x = b on a Cholesky factor, one right-hand side at a time:

```cpp
constexpr Matrix P{{4.0, 1.0}, {1.0, 3.0}};
constexpr auto   L = mat::cholesky(P); // factor once
constexpr ColVec b{1.0, 2.0};
constexpr auto   x = mat::backward_substitute_transpose(L.value(), mat::forward_substitute(L.value(), b)); // P x = b
```

L must come from a successful `mat::cholesky`: a zero diagonal entry divides by zero.

| Argument | Meaning |
| --- | --- |
| `L` | Nonsingular lower-triangular factor. |
| `b` | Right-hand side. |

Returns: x with Lᴴx = b.

- `mat::ldlt_solve(A, B);`: Solves AX = B for a symmetric (Hermitian) A that need not be definite, by pivoted LDLᴴ.

```cpp
template<size_t N, size_t M, typename T>
constexpr damp::optional<Matrix<N, M, T>> ldlt_solve(
    const Matrix<N, N, T>& A,
    const Matrix<N, M, T>& B);
```

For the symmetric matrices `cholesky_solve()` refuses: saddle-point and KKT systems $\begin{bmatrix} H & A^\top \\ A & -E \end{bmatrix}$, and any other nonsingular indefinite matrix. Only the lower triangle of A is read. Returns `damp::nullopt` when `ldlt()` refuses A: singular to working precision, or a NaN or ±Inf entry.

Note

Prefer this over forming $A^{-1}$ then multiplying.

| Argument | Meaning |
| --- | --- |
| `A` | Symmetric (Hermitian) nonsingular matrix. |
| `B` | Right-hand sides, one per column. |

Returns: X, or `damp::nullopt` when A is singular or not finite.

#### Algorithm

A is factored as P·A·Pᵀ = L·D·Lᴴ (`ldlt()`). Each column of B is permuted, swept through L, D (a 2×2 block solved scaled by its off-diagonal), and Lᴴ, and permuted back.

#### See also

- `ldlt()`, `solve()`

- `mat::is_symmetric_or_hermitian(A);`: Tests whether A equals its transpose (real) or its conjugate transpose (complex), to roundoff.

```cpp
template<size_t N, typename T>
constexpr bool is_symmetric_or_hermitian(const Matrix<N, N, T>& A);
```

Each pair may differ by N·64·ε times its own scale max(|aᵢⱼ|, |aⱼᵢ|, √|aᵢᵢ aⱼⱼ|), so the test does not depend on the scale of A, and a graded (diagonally scaled) matrix passes. A matrix with a NaN or ±Inf entry is not symmetric. `cholesky()`, `ldlt()`, and `symmetric_eigen()` read only the lower triangle: test with this first when the upper one may differ.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: Whether A is symmetric (Hermitian) to roundoff.

- `mat::cholesky(A);`: Factors a symmetric (Hermitian) positive definite A as L Lᴴ, with L lower triangular.

```cpp
template<size_t N, typename T>
constexpr damp::optional<Matrix<N, N, T>> cholesky(const Matrix<N, N, T>& A);
```

For a covariance A, L·w has covariance A when w is white with unit variance: that is how correlated noise is drawn, and L is the square root a square-root filter carries. The strict upper triangle of L is zero.

Reads only the lower triangle of A and assumes the upper mirrors it: symmetry is not checked. When A may not be symmetric, test it with `is_symmetric_or_hermitian()` first, as `solve()` does. Returns `damp::nullopt` when A is not positive definite to working precision, or a NaN or ±Inf reaches a pivot, under -ffast-math too. A singular positive semidefinite A is usually refused, since its factor would hold entries near 1/√ε, but not always: the refusal is no rank test. Decide rank with `mat::rank`.

| Argument | Meaning |
| --- | --- |
| `A` | Symmetric positive-definite (real) or Hermitian positive-definite (complex) matrix. |

Returns: Lower-triangular L, or `damp::nullopt` if A is not positive definite.

#### Algorithm

The Cholesky–Banachiewicz recursion, row by row. A pivot $a_{ii} - \sum_k |l_{ik}|^2$ is refused when it does not exceed 16·(i+1)·ε times $|a_{ii}| + \sum_k |l_{ik}|^2$, the magnitude of the i+1 terms that formed it. A singular positive semidefinite matrix leaves a roundoff-sized last pivot of either sign, and a positive one would factor into entries of 1/√ε. The floor grows with each pivot's own term count, not with N, so the early pivots of a large graded matrix (an MPC Hessian, whose first-move diagonal is 10⁴ times the last) are not refused for roundoff they do not carry. No floor separates singular from positive definite exactly, since the last pivot of a singular matrix also carries the forward error of the leading block. The test does not depend on the scale of A. A pivot that is not finite is refused by its bit pattern (`damp::isfinite`) before the floor is read.

Note

Compare with MATLAB®'s chol(A, 'lower').

#### References

- "Matrix Computations" (Golub & Van Loan, 2013), §4.2

- `mat::ldlt(A);`: Factors a symmetric (Hermitian) A, definite or not, as P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks.

```cpp
template<size_t N, typename T>
constexpr damp::optional<LDLT<N, T>> ldlt(const Matrix<N, N, T>& A);
```

Factors any symmetric matrix that is nonsingular to working precision, without square roots: the saddle-point and KKT matrices `cholesky()` refuses, for `ldlt_solve()`. Every 2×2 block of D has a negative determinant, so A has as many negative eigenvalues as D has negative 1×1 pivots plus 2×2 blocks (Sylvester's law of inertia): a test of definiteness that needs no eigenvalues.

Reads only the lower triangle and assumes the upper mirrors it. Returns `damp::nullopt` when A is singular to working precision, or for a NaN or ±Inf entry, under -ffast-math too.

| Argument | Meaning |
| --- | --- |
| `A` | Symmetric (real) or Hermitian (complex) matrix. |

Returns: L, D (d, e), and P (perm), or `damp::nullopt` for a singular or non-finite A.

#### Algorithm

Each step takes a 1×1 or a 2×2 pivot by the rook search of Ashcraft, Grimes, and Lewis (their bounded Bunch–Kaufman) with Bunch and Kaufman's $\alpha = (1 + \sqrt{17})/8 \approx 0.64$. With $\omega_i$ the largest off-diagonal magnitude in column i of the active matrix, the search starts at the next column i. If $|a_{ii}| \ge \alpha\,\omega_i$, i is a 1×1 pivot; otherwise the search moves to the row r of $\omega_i$ and stops on the 2×2 pivot (i, r) once $a_{ri}$ is the largest off-diagonal entry of column r too. The ω it meets rise strictly, so no column is visited twice: a step scans at most N − k columns (under two on average), and the work stays O(N³).

The pivot test alone bounds both factors, for every matrix:

- A 1×1 pivot has multipliers $|a_{ri}|/|a_{ii}| \le 1/\alpha$ and grows the active entries by at most $1 + 1/\alpha \approx 2.56$.

- A 2×2 pivot $E = \begin{bmatrix} a & \bar w \\ w & c \end{bmatrix}$ has $|a|, |c| < \alpha|w|$ with |w| the largest entry of both its columns, so $|\det E| > (1 - \alpha^2)|w|^2$, its multipliers are at most $(1 + \alpha)/(1 - \alpha^2) = 1/(1 - \alpha) \approx 2.78$, and it grows the active entries by at most $1 + 2/(1 - \alpha) = (1 + 1/\alpha)^2$, the balance that fixes α.

The computed factors satisfy $PAP^\top + \Delta A = LDL^H$ with $|\Delta A| \le p(n)\,\varepsilon\,(|A| + |L||D||L^H|)$ (Higham, §11.1). With |L| at most 2.78, each entry of the second term is at most $2 \cdot 2.78^2\, n \max|D|$, so the factors and `ldlt_solve()` are backward stable up to the growth of D alone, the guarantee of LU with partial pivoting. Bunch–Kaufman partial pivoting (LAPACK's xSYTRF) stops the search at the second column: D grows no faster, but |L| is unbounded. On $\begin{bmatrix} \delta^2 & \delta & 0 \\ \delta & 0 & 1 \\ 0 & 1 & 1 \end{bmatrix}$ it takes the 1×1 pivot δ² and l = 1/δ, and Higham (1997) bounds its |L||D||Lᵀ| in norm only, through small entries of D offsetting large ones of L.

An entry of the active matrix that does not exceed 16·(k+1)·ε of the magnitude of the k+1 terms that formed it is cancellation roundoff (the floor of `cholesky()` and `lu_decomposition()`): the search counts it as zero, and one too large for the bound on L is eliminated as zero, a perturbation within its rounding bound. A column of the active matrix that is roundoff throughout makes A singular to working precision. Finiteness is tested on the bit pattern, so a NaN is refused under -ffast-math. The tests compare entries to the terms that formed them and so do not depend on the scale of A; the pivot choice compares absolute sizes, so a graded matrix pivots on its large-unit entries first.

A 2×2 block is solved scaled by its off-diagonal: neither its determinant nor |w|² is formed.

Note

Compare with MATLAB®'s [L, D, P] = ldl(A), whose P'·A·P = L·D·L' makes its P the Pᵀ here.

#### References

- "Accurate Symmetric Indefinite Linear Equation Solvers" (Ashcraft, Grimes & Lewis, 1998), §2–3
- "Some Stable Methods for Calculating Inertia and Solving Symmetric Linear Systems" (Bunch & Kaufman, 1977)
- "Accuracy and Stability of Numerical Algorithms" (Higham, 2002), §11.1
- "Stability of the Diagonal Pivoting Method with Partial Pivoting" (Higham, 1997)
- "Matrix Computations" (Golub & Van Loan, 2013), §4.4

#### See also

- `ldlt_solve()`, `cholesky()`

- `mat::lu_decomposition(A);`: Factors PA = LU with partial pivoting: L unit lower triangular, U upper triangular.

```cpp
template<size_t N, typename T>
constexpr damp::optional<damp::tuple<Matrix<N, N, T>, Matrix<N, N, T>, damp::array<size_t, N>>> lu_decomposition(
    const Matrix<N, N, T>& A);
```

Factor once with this and solve for each new right-hand side as it comes; for one solve, `lu_solve()` does both steps. P is held as the pivot vector piv: row i of PA is row `piv[i]` of A. U is exactly upper triangular. Returns `damp::nullopt` when A is singular to working precision, for a NaN or ±Inf entry, or when the elimination overflows.

```cpp
constexpr Matrix A{{1.0, 2.0}, {3.0, 4.0}};
constexpr auto   lu = mat::lu_decomposition(A);
constexpr auto   U = damp::get<1>(lu.value()); // {{3, 4}, {0, 2/3}}: row 1 of A pivots first
```

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: The tuple (L, U, piv), in that order: `damp::get<0>(lu.value())` is L, `damp::get<1>(lu.value())` is U, and `damp::get<2>(lu.value())` is piv; `damp::nullopt` for a singular or non-finite A.

#### Algorithm

Each entry of the active column at step i is measured against the magnitude $m_{ij} = |a_{ij}| + \sum_k |l_{ik}||u_{kj}|$ of the i+1 terms that formed it. An entry that does not exceed $16 (i+1)\,\varepsilon\, m_{ij}$ (the rounding bound of those terms, the floor `cholesky()` uses) is cancellation roundoff: it is not a pivot candidate, and when it is larger than the pivot it is taken as zero. The pivot is the largest entry that is not roundoff, eliminated with |lᵢⱼ| ≤ 1, and A is refused when the pivot does not exceed $64 N \varepsilon\, m_{ij}$ (the column is lost to cancellation, or an entry that still carries digits is too small to pivot on), or when the elimination overflowed it to a non-finite value. The roundoff test does not depend on row and column scaling, so graded but well-posed systems such as [[1, 10¹⁶], [0, 1]] still factor when their cancellation residues stay within the bound, and a row whose largest entry is cancellation roundoff does not hide a genuine pivot below it. The pivot choice by absolute size does: in a row-graded matrix, an entry that carries a few digits and outranks a clean pivot in a smaller row is refused.

Note

Compare with MATLAB®'s [L, U, P] = lu(A) (row-permutation form).

#### References

- "Matrix Computations" (Golub & Van Loan, 2013), §3.2, §3.3.1

- `mat::qr_decompose(A, rel_tol);`: Factors A = QR with a thin Q, by Householder reflections.

```cpp
template<typename T, size_t N, size_t M>
constexpr QRDecomposition<T, N, M> qr_decompose(const Matrix<N, M, T>& A,
                                                scalar_type_t<T> rel_tol = static_cast<scalar_type_t<T>>(N) * scalar_type_t<T>{64} * eps<T>());
```

For an N × M matrix A with N ≥ M, Q is N × M with orthonormal columns and R is M × M upper triangular with a real, non-negative diagonal. Use it to solve least squares, more equations than unknowns: x = `mat::solve(qr.R.upper_triangle(), qr.Q.transpose() * b)` minimizes ‖A x − b‖ (`Q.conjugate_transpose()` for a complex A). Q's columns are an orthonormal basis of the range of A when A has full column rank. Q is orthonormal to working precision whatever the conditioning of A.

When the part of column j orthogonal to the columns before it, |R(j, j)|, is at most `rel_tol` times ‖A(:, j)‖, it is roundoff and R(j, j) is stored as zero, so a triangular solve on R returns an empty optional instead of dividing by it. That zero is not a rank test: without column pivoting a near-dependency can hide in the column order. Decide rank with `mat::rank`, and solve a problem that may lose rank with `mat::pseudo_inverse`. Columns past N (M > N) have R(j, j) = 0 and a zero Q column.

| Argument | Meaning |
| --- | --- |
| `A` | Input matrix. |
| `rel_tol` | Relative column-norm floor below which R(j, j) is roundoff (default N·64·ε). |

Returns: Thin QR factors.

#### Algorithm

A is reduced to upper-triangular form by reflections $H_0 \cdots H_{s-1}$, $s = \min(M, N-1)$, and the thin $Q = H_0 \cdots H_{s-1} \begin{bmatrix} I \\ 0 \end{bmatrix}$ is formed by backward accumulation. $\|Q^H Q - I\|$ is a modest multiple of ε, where modified Gram–Schmidt loses orthogonality in proportion to κ(A)·ε. Each column of Q and row of R is then rotated by the phase of its diagonal entry, so R has a real, non-negative diagonal (the convention Gram–Schmidt produces) and QR is unchanged. Q keeps an orthonormal column where R(j, j) is dropped as roundoff, so QR reconstructs A to within that roundoff. Without column pivoting each column is measured against the ones before it only: for A = [a₀, a₀ + 10⁻⁴·a₂, a₂] with σ₃/σ₁ = 10⁻¹⁷ every |R(j, j)| clears its floor, while the same columns in the order [a₀, a₂, a₀ + 10⁻⁴·a₂] zero the last one.

Note

Compare with MATLAB®'s [Q, R] = qr(A, 0) (economy size).

#### References

- "Matrix Computations" (Golub & Van Loan, 2013), §5.1.6 (backward accumulation) and §5.2.2
- "Accuracy and Stability of Numerical Algorithms" (Higham, 2002), §19.3 (Householder QR) and §19.8 (MGS orthogonality loss)

- `mat::full_qr(A);`: Factors A = QR with a square unitary Q, by Householder reflections.

```cpp
template<typename T, size_t N, size_t M>
constexpr FullQR<T, N, M> full_qr(const Matrix<N, M, T>& A);
```

For A with full column rank M ≤ N, the first M columns of Q are an orthonormal basis of the range of A and the last N − M columns an orthonormal basis of its complement: each of those is orthogonal to every column of A. Use it for that complement; `qr_decompose` is cheaper when the thin Q is enough. Takes real or `damp::complex` T, and does not iterate.

```cpp
constexpr Matrix B{{1.0}, {1.0}, {0.0}};
constexpr auto   f = mat::full_qr(B); // f.Q's columns 1 and 2: an orthonormal basis orthogonal to B
```

| Argument | Meaning |
| --- | --- |
| `A` | Input matrix. |

Returns: Q (N × N) and R (N × M).

#### Algorithm

Unitary reflections, not Gram–Schmidt, so Q is orthonormal to working precision. The Householder vector uses a complex phase so v[k] avoids cancellation; for real T this reduces to the usual sign choice and the reflector to I − 2·v·vᵀ/(vᵀv).

Note

Compare with MATLAB®'s [Q, R] = qr(A).

#### References

- "Matrix Computations" (Golub & Van Loan, 2013), §5.2 and §5.1.13 (complex Householder)

## LDLT

Holds the factors of P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks.

D is Hermitian with real diagonal d. A 2×2 block on rows k, k+1 keeps its off-diagonal D(k+1, k) in e[k], the block's largest entry in magnitude and never zero; every other entry of e is zero. (P·A·Pᵀ)(i, j) = A(perm[i], perm[j]), the convention of `lu_decomposition()`'s pivot vector.

| Field | Type | Meaning |
| --- | --- | --- |
| `L` | `Matrix<N, N, T>` | Unit lower-triangular factor, \|lᵢⱼ\| ≤ 1/(1 − α) ≈ 2.78. |
| `d` | `damp::array<scalar_type_t<T>, N>` | Diagonal of D (real). |
| `e` | `damp::array<T, N>` | Subdiagonal of D: e[k] = D(k+1, k), nonzero only on the first row of a 2×2 block. |
| `perm` | `damp::array<size_t, N>` | Row i of P·A·Pᵀ is row perm[i] of A. |

- `as<U>();`: Converts the factors to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr LDLT<N, U> as() const;
```

## QRDecomposition

Holds a thin QR factorization A = QR: Q with orthonormal columns, R upper triangular.

$Q$ is $N \times M$ with orthonormal columns; $R$ is $M \times M$ upper-triangular with a real, non-negative diagonal.

| Field | Type | Meaning |
| --- | --- | --- |
| `Q` | `Matrix<N, M, T>` | Orthonormal columns (thin Q). |
| `R` | `Matrix<M, M, T>` | Upper-triangular factor. |

- `as<U>();`: Converts the factors to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr QRDecomposition<U, N, M> as() const;
```

## FullQR

Holds a full QR factorization A = QR: Q square and unitary, R upper triangular.

A = Q·R with Q an N×N unitary (orthogonal, for real T) matrix and R N×M upper-triangular. Unlike `qr_decompose` (thin, N×M Q), this keeps the full unitary factor: for A of full column rank, its first M columns span the range of A and its last N − M columns the orthogonal complement, the null space of Aᴴ.

| Field | Type | Meaning |
| --- | --- | --- |
| `Q` | `Matrix<N, N, T>` | Unitary factor (full N×N). |
| `R` | `Matrix<N, M, T>` | Upper-triangular factor (N×M). |

- `as<U>();`: Converts the factors to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr FullQR<U, N, M> as() const;
```
