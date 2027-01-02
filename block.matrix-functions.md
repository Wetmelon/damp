# Matrix functions

Computes the matrix exponential, square root, and logarithm, the matrix trig functions, norms, the determinant, and the rank.

Header <damp/matrix/functions.hpp>, Category Matrices

## Overview

A matrix function applies a scalar function to a square matrix through its power series: $e^{At}$ moves the state of ẋ = Ax over a time t, $\sqrt{A}$ and $\log A$ undo a product and an exponential. The norms, the determinant, and the rank measure a matrix: its size, its volume, and how many independent directions it has.

#### Example

```cpp
constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
constexpr double kT = 0.5;
constexpr auto   Phi = mat::expm(A * kT); // optional: e^{A·t}, the state transition over 0.5 s
constexpr auto   n1 = mat::one_norm(A);   // 4: the largest column sum
constexpr auto   r = mat::rank(A);        // 2
```

To sample a plant, call `discretize(sys, kTs)`, not `expm(A * kTs)`: it forms the input matrix too, the integral of $e^{A\tau} B$ over the period, and checks the result. `expm` is for analysis, such as the state transition between two times.

`expm`, `sqrt`, `log`, and `pow` return an optional, empty when they fail; the trig functions return a matrix. The norms take a square matrix; `A.norm()` is the Frobenius norm of any shape. The determinant is no test of singularity: decide that with `mat::rank` or by whether `mat::solve` succeeds. `sqrt`, `log`, the rank, and the 2-norm run an iteration (a Schur form or an SVD), and `expm` squares a number of times set by ‖A‖: call them in a design or an analysis, not on a tick.

## Functions

- `mat::expm(A);`: Computes the matrix exponential exp(A) by scaling and squaring.

```cpp
template<typename T, size_t N>
constexpr damp::optional<Matrix<N, N, T>> expm(const Matrix<N, N, T>& A);
```

The sum of the series

$$
\exp(A) = I + A + \frac{A^2}{2!} + \frac{A^3}{3!} + \cdots
$$

For the linear ODE $\dot x = A x$, the solution is $x(t) = \exp(A t)\, x(0)$, so `expm(A * t)` is the state transition over a time t. To sample a plant, call `discretize(sys, kTs)` instead: it forms the input matrix with the exponential, checks the model, and keeps the digits of an entry far below the others, where the error here is relative to the largest of the balanced matrix. Returns `damp::nullopt` for a NaN or ±Inf entry, a column sum past the floating-point range, or a failed Padé solve.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: exp(A), or `damp::nullopt` if the input is non-finite or the Padé solve fails.

#### Algorithm

An A that is not triangular is balanced first, an exact diagonal similarity by powers of two, $\exp(A) = D \exp(D^{-1} A D) D^{-1}$, as in `log()`, so entries far apart in size, such as $\omega^2$ beside 1 in a companion form, cost no digits. D is kept only where it lowers the error bound, and an exact zero stays one through it.

Then Al-Mohy and Higham's scaling and squaring: a Padé degree m ∈ {3, 5, 7, 9, 13} and a power-of-two scale s are chosen from the norms $\|A^k\|_1^{1/k}$, and $\exp(A) = \left(r_m(A/2^s)\right)^{2^s}$. The Padé step solves $(V-U) R = V+U$ by LU, with no explicit inverse. `mat::solve` would take Cholesky where V − U is symmetric to a few ε, as it is for a small A, and Cholesky reads one triangle: the entries of A of that size would be lost. A triangular argument rewrites its diagonal from the scalar exponential while squaring, so a huge off-diagonal does not erase a small diagonal.

Note

Compare with MATLAB®'s expm(A).

#### References

- "A New Scaling and Squaring Algorithm for the Matrix Exponential" (Al-Mohy & Higham, 2009), SIAM J. Matrix Anal. Appl.
- "Functions of Matrices" (Higham, 2008), §10.3
- "On matrix balancing and eigenvector computation" (James, Langou & Lowery, 2014), §4

- `mat::sqrt(A);`: Computes the principal square root of a matrix, the X with X·X = A, by the real Schur method.

```cpp
template<typename T, size_t N>
constexpr damp::optional<Matrix<N, N, T>> sqrt(const Matrix<N, N, T>& A);
```

The principal root has every eigenvalue in the open right half-plane. The residual $\|X^2 - A\|$ is a small multiple of $\varepsilon \|X\|^2$, and graded units cost no accuracy. Returns `damp::nullopt` for a NaN or ±Inf entry, a real eigenvalue that is not positive (no real principal root, or A singular), a Schur form that did not converge, or a result whose residual $\|X^2 - A\|_F$, taken on the balanced matrix, exceeds $64 N \varepsilon \|X\|_F^2$.

A `damp::complex` matrix takes the Denman–Beavers iteration instead, which returns `damp::nullopt` on a singular iterate or when it does not converge within 50 steps; its iterates carry the condition number κ(A).

```cpp
constexpr Matrix A{{4.0, 0.0}, {0.0, 9.0}};
constexpr auto   X = mat::sqrt(A); // optional: {{2, 0}, {0, 3}}
```

Warning

Runs a Schur form (data-dependent iteration count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix (no eigenvalues on the closed negative real axis). |

Returns: Principal √A, or `damp::nullopt` on failure.

#### Algorithm

A real Schur form $D^{-1} A D = Z T Z^\top$ of the balanced matrix (balancing, Hessenberg reduction, and Francis double-shift QR, as in `eigenvalues`, with the permutation folded into Z) reduces the problem to the quasi-triangular T, and $\sqrt{A} = D \sqrt{D^{-1} A D}\, D^{-1}$. Each 1×1 or 2×2 diagonal block of T has a closed-form root, and each off-diagonal block of R solves a Sylvester equation of at most 4 unknowns,

$$
R_{ii} R_{ij} + R_{ij} R_{jj} = T_{ij} - \sum_{k=i+1}^{j-1} R_{ik} R_{kj},
$$

after which $X = Z R Z^\top$. The method is backward stable, and the forward error follows the condition number of the square root, not κ(A), where the Denman–Beavers iteration inverts iterates of condition κ(A).

Note

Compare with MATLAB®'s sqrtm(A).

#### References

- "Computing real square roots of a real matrix" (Higham, 1987), Linear Algebra Appl. 88/89
- "Functions of Matrices" (Higham, 2008), §6.2 (Schur method) and Alg. 6.7, §6.3 (Denman–Beavers)

- `mat::log(A);`: Computes the principal matrix logarithm, the X with exp(X) = A, by inverse scaling and squaring.

```cpp
template<typename T, size_t N>
constexpr damp::optional<Matrix<N, N, T>> log(const Matrix<N, N, T>& A);
```

The inverse of `expm()`: log(A_d) divided by the period gives back the continuous A of a sampled model, as MATLAB®'s d2c does. A must be invertible with no eigenvalues on the closed negative real axis. Graded units cost no accuracy. Returns `damp::nullopt` for a NaN or ±Inf entry, a Schur form that did not converge, or a square-root step that fails (an eigenvalue on the closed negative real axis, or a complex square root that does not converge).

```cpp
constexpr Matrix Ad{{0.5, 0.0}, {0.0, 0.25}};
constexpr auto   X = mat::log(Ad); // optional: diag(−ln 2, −2 ln 2)
```

Warning

Runs a Schur form and repeated square roots (data-dependent iteration count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: Principal log(A), or `damp::nullopt` on failure.

#### Algorithm

A is balanced first, an exact diagonal similarity by powers of two, $\log A = D \log(D^{-1} A D) D^{-1}$, as in `sqrt()`. A real A that is not already within 1/2 of I (∞-norm) then takes the real Schur form $D^{-1} A D = Z T Z^\top$ once (its D comes from a balance that first isolates the eigenvalues a permutation exposes), and the roots (`sqrt()`'s quasi-triangular recurrence) and the series run on T: $\log A = D Z \log(T) Z^\top D^{-1}$. A Schur form per root would repeat its roundoff at every step, amplified by $2^s$, and a rotation of a near-identity matrix mixes ε·I into its small entries. A `damp::complex` A takes `sqrt()` of the balanced matrix at each step. The roots continue until $\|A_{\mathrm{scaled}} - I\|_\infty \le 1/2$, at most 20 (at the cap the series still converges, since $\rho(Z) \lesssim 10^{-3}$ after 20 roots), and the result evaluates the Gregory (atanh) series

$$
\log(A) = 2 \sum_{k\ \mathrm{odd}} \frac{Z^k}{k},\quad Z = (A + I)^{-1}(A - I)
$$

and multiplies by $2^s$. With $\|Z\| \lesssim 1/3$ the odd-power series reaches double precision in about 15 terms, where the plain $\log(I + X)$ Taylor series at $\|X\| = 1/2$ stalls near 10⁻⁸.

Note

Compare with MATLAB®'s logm(A).

#### References

- "Functions of Matrices" (Higham, 2008), §11, §11.5 (inverse scaling and squaring, Schur)

#### See also

- `sqrt()` for the square-root step

- `mat::pow(Matrix<N, N, T> A, I p);`: Raises a square matrix to an integer power by repeated squaring.

```cpp
template<typename T, size_t N, typename I>
    requires damp::is_integral_v<I>
constexpr damp::optional<Matrix<N, N, T>> pow(const Matrix<N, N, T>& A, I p);
```

Computes $A^p$ in about 2·log₂|p| products; p = 0 gives I. For $p < 0$, returns $(A^{-1})^{|p|}$: inverting A first costs a condition number κ(A), where inverting $A^{|p|}$ would cost up to $\kappa(A)^{|p|}$. Returns `damp::nullopt` for p < 0 and a singular A.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |
| `p` | Integer exponent. |

Returns: Aᵖ, or `damp::nullopt` if p < 0 and A is singular.

Note

Compare with MATLAB®'s mpower(A, p) for integer `p`.

- `mat::pow(Matrix<N, N, T> A, scalar_type_t<T> p);`: Raises a square matrix to a real power, Aᵖ = exp(p·log(A)).

```cpp
template<typename T, size_t N>
constexpr damp::optional<Matrix<N, N, T>> pow(const Matrix<N, N, T>& A, scalar_type_t<T> p);
```

An exponent within `default_tol` of the nearest integer (from either side) takes the integer `pow`, with no logarithm. Other exponents need the principal logarithm, so A must have no eigenvalue on the closed negative real axis:

$$
A^p = \exp\bigl(p\,\log(A)\bigr)
$$

Warning

A non-integer p runs `log()`'s Schur form (data-dependent iteration count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix (real or `damp::complex`). |
| `p` | Real exponent, of A's real scalar type (not deduced: a double literal works on a float matrix). |

Returns: Aᵖ, or `damp::nullopt` if `log()` or `expm()` fails, or p is a negative integer and A is singular.

Note

Compare with MATLAB®'s mpower(A, p).

#### See also

- `log()`, `expm()`

- `mat::sin(A);`: Computes the matrix sine sin(A) by scaling and the double-angle formulas.

```cpp
template<typename T, size_t N>
constexpr Matrix<N, N, T> sin(const Matrix<N, N, T>& A);
```

A NaN or ±Inf entry gives a non-finite result.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: Matrix sine sin(A).

Note

Compare with MATLAB®'s funm(A, @sin).

#### References

- "Functions of Matrices" (Higham, 2008), §12.3

#### See also

- `sincos()` to compute both sin(A) and cos(A) in one call

- `mat::cos(A);`: Computes the matrix cosine cos(A) by scaling and the double-angle formula.

```cpp
template<typename T, size_t N>
constexpr Matrix<N, N, T> cos(const Matrix<N, N, T>& A);
```

cos(2X) = 2·cos²(X) − I needs no sine, so the sine series and its doubling are skipped. A NaN or ±Inf entry gives a non-finite result.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: Matrix cosine cos(A).

Note

Compare with MATLAB®'s funm(A, @cos).

#### References

- "Functions of Matrices" (Higham, 2008), §12.3

#### See also

- `sincos()` to compute both sin(A) and cos(A) in one call

- `mat::sincos(A);`: Computes sin(A) and cos(A) together, for about the cost of one.

```cpp
template<typename T, size_t N>
constexpr SinCos<Matrix<N, N, T>> sincos(const Matrix<N, N, T>& A);
```

One scaling and one shared Taylor series give both, where `sin()` and `cos()` called separately repeat them. A NaN or ±Inf entry gives a non-finite result; there is no optional to test.

```cpp
constexpr Matrix A{{0.0, 1.0}, {-1.0, 0.0}};
constexpr auto   sc = mat::sincos(A); // sc.sin is sin(A), sc.cos is cos(A)
const auto [S, C] = mat::sincos(A);  // or both by position, sine first
```

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: sin(A) and cos(A), `.sin` and `.cos`, as the scalar `damp::sincos` returns them.

#### Algorithm

A is scaled down so $\|A/2^s\|_\infty \le 1/2$, where the Taylor series converges accurately, and the result is recovered by s steps of the double-angle formulas

$$
\sin(2A) = 2 \sin(A) \cos(A), \qquad \cos(2A) = 2 \cos^2(A) - I.
$$

Since sin(A) and cos(A) are polynomials in A, they commute with each other, so the scalar double-angle formulas apply directly.

#### References

- "Functions of Matrices" (Higham, 2008), §12.3

- `mat::sinh(A);`: Computes the matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2.

```cpp
template<typename T, size_t N>
constexpr Matrix<N, N, T> sinh(const Matrix<N, N, T>& A);
```

For ‖A‖∞ ≤ 1/2, the Taylor series, so a small A keeps its relative accuracy where the exponential difference would cancel; for a larger A, (expm(A) − expm(−A))/2, which does not cancel there and keeps expm's accuracy. Where `expm()` fails, the series with the double-angle formulas gives the result instead, less accurately for a large A; a NaN or ±Inf entry carries into the result.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: sinh(A).

Note

Compare with MATLAB®'s funm(A, @sinh).

#### See also

- `expm()`, `cosh()`

- `mat::cosh(A);`: Computes the matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2.

```cpp
template<typename T, size_t N>
constexpr Matrix<N, N, T> cosh(const Matrix<N, N, T>& A);
```

For ‖A‖∞ ≤ 1/2, the even Taylor series; for a larger A, (expm(A) + expm(−A))/2. Where `expm()` fails, the series with the double-angle formula gives the result instead, less accurately for a large A; a NaN or ±Inf entry carries into the result.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: cosh(A).

Note

Compare with MATLAB®'s funm(A, @cosh).

#### See also

- `expm()`, `sinh()`

- `mat::det(A);`: Computes the determinant det(A) of a square matrix.

```cpp
template<typename T, size_t N>
constexpr T det(const Matrix<N, N, T>& A);
```

Returns 0 only for an exactly zero pivot column, so a nearly singular A keeps its small determinant. A NaN in A gives a NaN. Does not iterate.

Warning

The determinant is no test of singularity: det(0.1·I) is 10⁻²⁰ for N = 20, yet that matrix is perfectly conditioned, and scaling A by s scales det(A) by sᴺ. Decide singularity with `mat::rank`, or by whether `mat::solve` succeeds.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: Determinant of the matrix.

Note

Compare with MATLAB®'s det(A).

- `mat::rank(M, rel_tol);`: Computes the numerical rank of a matrix, the number of singular values above `rel_tol`·σₘₐₓ.

```cpp
template<size_t R, size_t C, typename T>
constexpr size_t rank(const Matrix<R, C, T>& M, scalar_type_t<T> rel_tol = /* computed */);
```

The number of independent rows or columns, to working precision: the test for controllability and observability matrices, and for whether a solve can succeed. Uses the SVD, the only rank-revealing factorization here; Gaussian elimination with partial pivoting, and QR without column pivoting, can miss a near-dependency. The threshold is relative to $\sigma_{\max}$, so scaling `M` never changes the result. The default $\max(R, C)\,\varepsilon$ is that of NumPy's `matrix_rank`, and up to twice MATLAB®'s. Works for rectangular and complex matrices.

Warning

Runs the SVD (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `M` | Input matrix. |
| `rel_tol` | Singular values ≤ `rel_tol`·σₘₐₓ count as zero (default max(R, C)·eps). |

Returns: Rank of the matrix (number of linearly independent rows/columns).

Note

Compare with MATLAB®'s rank(A).

- `mat::infinity_norm(A);`: Computes the infinity norm ‖A‖∞ of a square matrix, its largest absolute row sum.

```cpp
template<typename T, size_t N>
constexpr scalar_type_t<T> infinity_norm(const Matrix<N, N, T>& A);
```

Takes a square matrix only; `A.norm()` gives the Frobenius norm of any shape. Always returns a real scalar (`scalar_type_t<T>`), including for complex element types where each entry contributes $|a_{ij}|$. Does not iterate.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: Infinity norm of the matrix.

Note

Compare with MATLAB®'s norm(A, inf).

- `mat::one_norm(A);`: Computes the one-norm ‖A‖₁ of a square matrix, its largest absolute column sum.

```cpp
template<typename T, size_t N>
constexpr scalar_type_t<T> one_norm(const Matrix<N, N, T>& A);
```

Takes a square matrix only; `A.norm()` gives the Frobenius norm of any shape. Always returns a real scalar (`scalar_type_t<T>`), including for complex element types where each entry contributes $|a_{ij}|$. Does not iterate.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: One-norm of the matrix.

Note

Compare with MATLAB®'s norm(A, 1).

- `mat::two_norm(A);`: Computes the spectral norm ‖A‖₂ = σₘₐₓ(A) of a square matrix, its largest gain.

```cpp
template<typename T, size_t N>
constexpr damp::optional<scalar_type_t<T>> two_norm(const Matrix<N, N, T>& A);
```

$$
\|A\|_2 = \sigma_{\max}(A) = \sqrt{\lambda_{\max}(A^{\mathrm{H}} A)}
$$

where $A^{\mathrm{H}}$ is the conjugate transpose: the most ‖Ax‖ can be for a unit x.

The largest singular value from `mat::singular_values`, which gives it for any shape; this call takes a square matrix only. The norm is a real scalar.

Warning

Runs the SVD (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Square matrix. |

Returns: Spectral norm, or `damp::nullopt` when the SVD fails (a non-finite entry in A, or the sweeps did not converge).

Note

Compare with MATLAB®'s norm(A, 2).
