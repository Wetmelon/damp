# Eigenvalues and singular values

Computes the eigenvalues and the Schur vectors of a real square matrix, and the eigenvalues and eigenvectors of a symmetric one. Computes the generalized eigenvalues of a real square pencil A − λB by the QZ algorithm. Computes the singular value decomposition by one-sided Jacobi, and from it the rank, the pseudoinverse, and an orthonormal null space.

Header <damp/matrix/eigen.hpp>, Header <damp/matrix/generalized_eigen.hpp>, Header <damp/matrix/svd.hpp>, Category Matrices

## Overview

Eigenvalues answer the questions of analysis: where a model's poles are, whether a closed loop is stable, how fast its slowest mode decays, whether a covariance or a Gramian is positive definite. Which call for which matrix:

- any real square A, such as a model's A or a closed loop's A − BK: `mat::eigenvalues`, complex values in conjugate pairs;

- a symmetric (Hermitian) A, such as a covariance, a Gramian, or a Hessian: `mat::symmetric_eigen` for real eigenvalues, ascending, with orthonormal eigenvectors, or `mat::symmetric_eigenvalues` without the vectors;

- a pencil A − λB, where B may be singular: `mat::generalized_eigenvalues`;

- singular values, the rank, the pseudoinverse, and the null space: the SVD below.

#### Example

```cpp
constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
constexpr auto   ev = mat::eigenvalues(A); // ev.values: −1 and −2, as complex<double>
static_assert(ev.success);

constexpr Matrix P{{2.0, 1.0}, {1.0, 2.0}};
constexpr auto   pe = mat::symmetric_eigen(P); // pe.values: 1, 3; pe.vectors: their axes
```

No call returns the eigenvectors of a nonsymmetric matrix. For a real eigenvalue λ they span the null space of A − λI: `mat::null_space(A - lambda * I)`. Each call reports `success`, false for a NaN or ±Inf entry or when the iteration did not converge; test it before reading the values. The eigenvalue routines iterate, a number of sweeps that depends on the data, under a fixed cap: call them in a design or an analysis, not on a tick. They work in float and in double; for a symmetric matrix in mixed units, `symmetric_eigen` keeps the small eigenvalues that `eigenvalues` loses below ε‖A‖.

The generalized eigenvalues are the λ with det(A − λB) = 0. They are the poles of a descriptor model E ẋ = A x, where E may be singular and E⁻¹A does not exist, and the eigenvalues of A when B = I. A singular B gives eigenvalues at infinity, generically one for each rank it loses: they are counted, not stored.

#### Example

```cpp
constexpr Matrix A{{1.0, 2.0, 0.0}, {0.0, 3.0, 1.0}, {1.0, 0.0, 2.0}};
constexpr Matrix B{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}};
constexpr auto   ev = mat::generalized_eigenvalues(A, B);
static_assert(ev.success && ev.n_finite == 2); // B has rank 2: one eigenvalue at infinity
```

The pencil must be regular, det(A − λB) not zero for every λ. The QZ iteration runs a number of sweeps that depends on the data: call it in a design or an analysis, not on a tick.

The singular values of a matrix of any shape measure how far it is from losing rank: the ratio of the largest to the smallest is its condition number, and the count above a tolerance is its numerical rank. Which call for which question:

- the singular values alone, for a condition number or a rank: `mat::singular_values`, or `mat::rank` and `mat::two_norm`;

- the full decomposition A = U·Σ·Vᴴ: `mat::svd`;

- least squares that may lose rank, the minimum-norm solution: `mat::pseudo_inverse`;

- the directions A sends to zero: `mat::null_space`;

- several of these from one decomposition: `mat::svd` once, then `mat::rank_from_svd`, `mat::pseudo_inverse_from_svd`, and `mat::null_space_from_svd`.

#### Example

```cpp
constexpr Matrix M{{1.0, 2.0}, {2.0, 4.0}}; // rank 1: the second row is twice the first
constexpr auto   s = mat::svd(M);           // s.singular_values: 5 and 0; s.singular_U, s.singular_V
static_assert(s.success && mat::rank_from_svd(s) == 1);
constexpr auto   ker = mat::null_space_from_svd(s); // ker->dim == 1: the last column of ker->vectors
```

A singular value counts as zero when it is at most `rel_tol` times the largest, max(M, N)·ε by default, as NumPy's `matrix_rank` does. MATLAB®'s `rank` takes max(M, N)·eps(σₘₐₓ), the spacing of the numbers at σₘₐₓ, which is up to twice smaller. Each call reports `success`, or returns an empty optional, for a NaN or ±Inf entry or when the sweeps did not converge. The sweeps iterate, a number that depends on the data, under a fixed cap: call these in a design or an analysis, not on a tick. The small singular values of a graded matrix keep their relative accuracy, in float as in double, down to about 1e-31 of the largest in float and 1e-292 in double, below which one comes back 0.

## Functions

- `mat::eigenvalues(A);`: Computes the eigenvalues of a real square matrix, and its Schur vectors.

```cpp
template<size_t N, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr EigenResult<N, T> eigenvalues(const Matrix<N, N, T>& A);
```

Returns every eigenvalue, real or in a complex-conjugate pair, as a complex value. An eigenvalue of a triangular A, a cascade, or an appended integrator is the diagonal entry itself, exactly. The others are accurate relative to the norm of the balanced A, not to its largest entry, so a state in metres next to one in counts does not cost the small eigenvalues their digits, nor does a companion matrix of slow poles, whose last entries are tiny; the overall scale of A, anywhere in the floating-point range, costs nothing either. `success` is false for a NaN or ±Inf entry, an eigenvalue past the largest finite number, or a QR iteration that ran out of steps.

`schur_vectors` holds nested invariant subspaces of A, the eigenvectors when A is symmetric; it does not hold the eigenvectors of a general A, and it is less accurate than the eigenvalues where A holds entries that are only roundoff (`EigenResult`). For a real eigenvalue λ, those span `mat::null_space(A - lambda * I)`. For a symmetric A, `symmetric_eigen()` is more accurate.

```cpp
constexpr Matrix A{{0.0, 1.0}, {-1.0, 0.0}};
constexpr auto   ev = mat::eigenvalues(A); // ev.values: +i and −i, the positive imaginary part first
```

Warning

Iterative (data-dependent iteration count, under a cap that scales with N): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Real square matrix. |

Returns: `EigenResult` with the complex eigenvalues, the Schur vectors, and `success`.

#### Algorithm

A 1×1 A is its own eigenvalue. A larger A is balanced (a permutation that isolates the eigenvalues it exposes, then a diagonal similarity by powers of two, whatever its condition: an eigenvalue needs no mapping back), brought to a safe scale, reduced to Hessenberg form, and run through Francis double-shift QR; a 2×2 block deflates at once through the cancellation-free quadratic. A subdiagonal entry deflates by the local Ahues–Tisseur criterion, so no tolerance is taken. Where that runs out of steps, as it can on a matrix with several Jordan blocks at one eigenvalue, a second pass from the Hessenberg form also deflates an entry within the roundoff of the reduction, n²·ε‖A‖. The Schur vectors are the real Schur basis Z of the balanced matrix mapped back, x = D·x_b, and normalized to unit columns.

Note

Compare with MATLAB®'s eig(A). Its [U, T] = schur(A) returns an orthogonal U and the Schur matrix T; `schur_vectors` is the Schur basis of the balanced A mapped back, with unit columns, and T is not returned.

- `mat::symmetric_eigen(A);`: Computes the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix.

```cpp
template<size_t N, typename T>
constexpr SymmetricEigenResult<N, T> symmetric_eigen(const Matrix<N, N, T>& A);
```

Real eigenvalues in ascending order and a unitary V with A = V·diag(λ)·Vᴴ: the principal axes of a covariance, the modes of a Gramian. Repeated eigenvalues keep an orthonormal basis. A positive definite matrix in mixed units keeps the digits and the sign of its small eigenvalues, which `eigenvalues()` loses below ε‖A‖.

Reads only the lower triangle and assumes the upper mirrors it, as `cholesky()` and `ldlt()` do; `mat::is_symmetric_or_hermitian` tells whether it does.

```cpp
constexpr Matrix J{{2.0, 1.0}, {1.0, 2.0}};
constexpr auto   principal = mat::symmetric_eigen(J); // λ = 1, 3 and their axes
```

Warning

Iterative (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Symmetric or Hermitian matrix. |

Returns: `SymmetricEigenResult`; success is false for a non-finite entry or an eigenvalue past the largest finite number.

#### Algorithm

Cyclic Jacobi rotations, accumulated into V.

Note

Compare with MATLAB®'s [V, D] = eig(A) of a symmetric A.

- `mat::symmetric_eigenvalues(A);`: Computes the eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors.

```cpp
template<size_t N, typename T>
constexpr SymmetricEigenvaluesResult<N, T> symmetric_eigenvalues(const Matrix<N, N, T>& A);
```

`symmetric_eigen()` without accumulating the vectors. A definiteness test alone is cheaper with `cholesky()`, which does not iterate.

Warning

Iterative (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Symmetric or Hermitian matrix; only its lower triangle is read. |

Returns: `SymmetricEigenvaluesResult`; success is false for a non-finite entry or an eigenvalue past the largest finite number.

Note

Compare with MATLAB®'s eig(A) of a symmetric A.

- `mat::generalized_eigenvalues(A, B);`: Computes the generalized eigenvalues of the real pencil A − λB, the λ with det(A − λB) = 0.

```cpp
template<size_t N, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr GeneralizedEigenResult<N, T> generalized_eigenvalues(
    const Matrix<N, N, T>& A,
    const Matrix<N, N, T>& B);
```

The finite eigenvalues are returned with their count; the rest are infinite, generically one for each rank B loses. With B = I they are the eigenvalues of A. A diagonal entry of B's triangular form at most $n \varepsilon \|B\|_F$ counts as zero and gives an infinite eigenvalue; rounding can leave that entry of an exactly singular B larger, and its eigenvalue then comes out finite, near ‖A‖/(ε‖B‖) or larger. Treat a finite eigenvalue of that size as infinite.

The pencil must be regular (det(A − λB) not identically zero): for a singular pencil every λ makes A − λB singular, and the values returned are not determined by it. A and B are each scaled by a power of two (exact), so any finite pencil whose eigenvalues fit in T can be solved, whatever ‖A‖/‖B‖. No balancing is applied, so the accuracy is relative to ‖A‖ and ‖B‖.

Warning

Iterative (data-dependent iteration count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Left matrix of the pencil. |
| `B` | Right matrix of the pencil. |

Returns: `GeneralizedEigenResult`; success is false for a non-finite entry, when the iteration budget runs out (the eigenvalues found by then are kept), or when a finite eigenvalue is too large for T.

#### Algorithm

Hessenberg–triangular reduction by reflections and rotations, then the implicit double-shift QZ iteration; each infinite eigenvalue is chased to the bottom of the active block and deflated there. An iteration that runs out of steps starts again and also deflates an entry within the roundoff of the reduction, as `mat::eigenvalues` does.

Note

Compare with MATLAB®'s eig(A, B), which runs the QZ algorithm of its qz(A, B) (MATLAB® reports an infinite eigenvalue as Inf; here it is counted, not stored).

#### References

- "An Algorithm for Generalized Matrix Eigenvalue Problems" (Moler & Stewart, 1973), SIAM J. Numer. Anal. 10(2)
- "Matrix Computations" (Golub & Van Loan, 2013), §7.7

- `mat::singular_values(A);`: Computes the singular values of a matrix, without the singular vectors U and V.

```cpp
template<size_t M, size_t N, typename T>
constexpr SingularValuesResult<M, N, T> singular_values(const Matrix<M, N, T>& A);
```

For a rank, a spectral norm, or a condition number σₘₐₓ/σₘᵢₙ, where only the singular values are needed: the same algorithm as `svd()`, without accumulating the vectors.

```cpp
constexpr Matrix A{{3.0, 0.0}, {0.0, 0.5}};
constexpr auto   sv = mat::singular_values(A); // 3 and 0.5: condition number 6
```

Warning

Iterative (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Input matrix (any shape). |

Returns: `SingularValuesResult` with descending singular values; success is false for non-finite input, unconverged sweeps, or a singular value above max(T).

Note

Compare with MATLAB®'s svd(A) (single output).

- `mat::svd(A);`: Computes the full singular value decomposition A = U·Σ·Vᴴ, by one-sided Jacobi.

```cpp
template<size_t M, size_t N, typename T>
constexpr SVDResult<M, N, T> svd(const Matrix<M, N, T>& A);
```

For a matrix of any shape: U is M × M and V is N × N, both unitary (orthogonal for real T), and the min(M, N) singular values come in descending order. The columns of V past the rank span the null space of A, and the columns of U up to the rank its range. Read `success` before the factors: a NaN or ±Inf entry gives success = false with every factor zero, and a singular value above the largest value of T gives success = false too. No NaN marks a failure.

Warning

Iterative (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Input matrix (any shape). |

Returns: `SVDResult` with unitary U (M×M), descending singular values, unitary V (N×N), and `success`.

#### Algorithm

One-sided Jacobi rotations of the columns. A tall A is first reduced by a row-sorted, column-pivoted Householder QR, and the sweeps run on its triangular factor. A wide A (M < N) is decomposed as Aᴴ and the factors swapped.

Note

Compare with MATLAB®'s [U, S, V] = svd(A).

- `mat::rank_from_svd(result, rel_tol);`: Counts the singular values of an SVD above `rel_tol`·σₘₐₓ: the numerical rank.

```cpp
template<size_t M, size_t N, typename T>
constexpr size_t rank_from_svd(const SVDResult<M, N, T>& result,
                               scalar_type_t<T> rel_tol = /* computed */);
```

`mat::rank(A)` on a decomposition already made, for a caller that reads the same SVD for more. Does not iterate.

| Argument | Meaning |
| --- | --- |
| `result` | SVD of the matrix. |
| `rel_tol` | Singular values ≤ `rel_tol`·σₘₐₓ are treated as zero (default max(M, N)·ε). |

Returns: The rank; 0 for a failed SVD (a non-finite entry, or the sweeps did not converge), so a full-rank test refuses it.

- `mat::pseudo_inverse_from_svd(s, rel_tol);`: Forms the Moore–Penrose pseudoinverse A⁺ from an SVD of A, as `pseudo_inverse(A)` does.

```cpp
template<size_t M, size_t N, typename T>
constexpr damp::optional<Matrix<N, M, T>> pseudo_inverse_from_svd(
    const SVDResult<M, N, T>& s,
    scalar_type_t<T> rel_tol = /* computed */);
```

For a caller that reads the same SVD for more (the rank, the null space). Does not iterate.

| Argument | Meaning |
| --- | --- |
| `s` | SVD of the matrix. |
| `rel_tol` | Singular values ≤ `rel_tol`·σₘₐₓ are treated as zero (default max(M, N)·ε), as in `rank_from_svd`. |

Returns: Pseudoinverse (N×M), or `damp::nullopt` for a failed SVD.

- `mat::pseudo_inverse(A, rel_tol);`: Computes the Moore–Penrose pseudoinverse A⁺ of a matrix of any shape, by the SVD.

```cpp
template<size_t M, size_t N, typename T>
constexpr damp::optional<Matrix<N, M, T>> pseudo_inverse(
    const Matrix<M, N, T>& A,
    scalar_type_t<T> rel_tol = /* computed */);
```

A⁺ = V·Σ⁺·Uᴴ, where Σ⁺ inverts each singular value above the tolerance and zeros the rest. x = A⁺·b is the least-squares solution of smallest norm: for an overdetermined system it minimizes ‖A·x − b‖, and for an underdetermined one it is the solution of smallest norm. It stays defined where A loses rank, where a solve on QR returns an empty optional. For a square nonsingular A, `mat::solve` is cheaper and does not iterate.

```cpp
constexpr Matrix A{{1.0, 0.0}, {1.0, 1.0}, {1.0, 2.0}};
constexpr ColVec y{1.0, 2.9, 5.1};
constexpr auto   Ap = mat::pseudo_inverse(A); // optional: 2 × 3
constexpr auto   c = Ap.value() * y;          // the least-squares line through the readings
```

Warning

Iterative (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Input matrix (any shape). |
| `rel_tol` | Singular values ≤ `rel_tol`·σₘₐₓ are treated as zero (default max(M, N)·ε). |

Returns: Pseudoinverse (N×M), or `damp::nullopt` when the SVD fails (a non-finite entry in A, or the sweeps did not converge).

Note

Compare with MATLAB®'s pinv(A).

- `mat::null_space_from_svd(s, rel_tol);`: Finds an orthonormal basis of the null space of a matrix from its SVD, as `null_space(A)` does.

```cpp
template<size_t M, size_t N, typename T>
constexpr damp::optional<NullSpace<N, T>> null_space_from_svd(
    const SVDResult<M, N, T>& s,
    scalar_type_t<T> rel_tol = /* computed */);
```

For a caller that reads the same SVD for more (the pseudoinverse). Does not iterate.

| Argument | Meaning |
| --- | --- |
| `s` | SVD of the matrix. |
| `rel_tol` | Singular values ≤ `rel_tol`·σₘₐₓ are treated as zero (default max(M, N)·ε), as in `rank_from_svd`. |

Returns: `NullSpace` whose last `dim` columns form an orthonormal kernel basis, or `damp::nullopt` for a failed SVD.

- `mat::null_space(A, rel_tol);`: Finds an orthonormal basis of the null space {x : A·x = 0} of a matrix, by the SVD.

```cpp
template<size_t M, size_t N, typename T>
constexpr damp::optional<NullSpace<N, T>> null_space(
    const Matrix<M, N, T>& A,
    scalar_type_t<T> rel_tol = /* computed */);
```

The right singular vectors whose singular value counts as zero span the kernel. The singular values come in descending order, so those vectors are the trailing columns of V: the basis is the last `dim` columns of `vectors`, and `dim` is 0 when A has full column rank. For a real eigenvalue λ of a square A, `null_space(A - lambda * I)` gives its eigenvectors.

Warning

Iterative (data-dependent sweep count): design-time analysis, not a tick.

| Argument | Meaning |
| --- | --- |
| `A` | Input matrix (any shape). |
| `rel_tol` | Singular values ≤ `rel_tol`·σₘₐₓ are treated as zero (default max(M, N)·ε). |

Returns: `NullSpace` whose last `dim` columns form an orthonormal kernel basis, or `damp::nullopt` when the SVD fails (a non-finite entry in A, or the sweeps did not converge).

Note

Compare with MATLAB®'s null(A) (which returns those columns directly).

## mat::EigenResult

Holds the eigenvalues of a real square matrix and its Schur vectors.

Returned by `eigenvalues()`. The eigenvalues are complex values in the order of the diagonal of the real Schur form; a complex pair occupies two consecutive entries, positive imaginary part first. `schur_vectors` is not a matrix of eigenvectors: it is the real Schur basis D·Z of the balanced matrix mapped back to A, with unit columns. Its leading k columns span an invariant subspace of A whenever k does not split a 2×2 block (a complex pair); it is orthogonal only when A needed no balancing. Column 0 is an eigenvector only when `values[0]` is real, and every column is an eigenvector when A is symmetric (the Schur form is then diagonal).

The balance serves the eigenvalues. Where A holds entries that are only roundoff, such as 10⁻¹⁶ below the diagonal of a nearly triangular A, it scales them up, and the columns mapped back can then be far from an invariant subspace of A although the eigenvalues are accurate.

| Field | Type | Meaning |
| --- | --- | --- |
| `values` | `damp::array<damp::complex<T>, N>` | Eigenvalues, in Schur-diagonal order. |
| `schur_vectors` | `Matrix<N, N, T>` | Real Schur basis D·Z with unit columns (nested invariant subspaces). |
| `success` | `bool` | Every eigenvalue deflated within the budget, from finite input. |

- `as<U>();`: Converts the eigenvalues and Schur vectors to the scalar `U`.

```cpp
template<typename U>
constexpr EigenResult<N, U> as() const;
```

## mat::SymmetricEigenResult

Holds the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix, A = V·diag(λ)·Vᴴ.

| Field | Type | Meaning |
| --- | --- | --- |
| `values` | `damp::array<scalar_type_t<T>, N>` | Eigenvalues, ascending. |
| `vectors` | `Matrix<N, N, T>` | Orthonormal eigenvectors, column i for values[i]. |
| `success` | `bool` | Finite input, and the rotations converged to values that fit in T. |

- `as<U>();`: Converts the decomposition to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr SymmetricEigenResult<N, U> as() const;
```

## mat::SymmetricEigenvaluesResult

Holds the eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors.

| Field | Type | Meaning |
| --- | --- | --- |
| `values` | `damp::array<scalar_type_t<T>, N>` | Eigenvalues, ascending. |
| `success` | `bool` | Finite input, and the rotations converged to values that fit in T. |

- `as<U>();`: Converts the eigenvalues to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr SymmetricEigenvaluesResult<N, U> as() const;
```

## mat::GeneralizedEigenResult

Holds the finite generalized eigenvalues of A − λB, and how many there are.

The finite eigenvalues are the first `n_finite` entries of `values`, in the order of their diagonal position in the generalized Schur form, top first; the entries past them are zero. The other N − `n_finite` eigenvalues are infinite (B singular). A complex pair occupies two consecutive entries, positive imaginary part first.

| Field | Type | Meaning |
| --- | --- | --- |
| `values` | `damp::array<damp::complex<T>, N>` | Finite eigenvalues λ with det(A − λB) = 0, the first `n_finite` entries. |
| `n_finite` | `size_t` | Number of finite eigenvalues; the other N − `n_finite` are infinite. |
| `success` | `bool` | The pencil is finite and every eigenvalue deflated within the iteration budget. |

- `as<U>();`: Converts the eigenvalues to the scalar `U`.

```cpp
template<typename U>
constexpr GeneralizedEigenResult<N, U> as() const;
```

## mat::SVDResult

Holds a full singular value decomposition A = U·Σ·Vᴴ.

U (M×M) and V (N×N) are unitary; `singular_values` holds the min(M, N) diagonal entries of Σ in non-increasing order. For real T, "unitary" means orthogonal and Vᴴ = Vᵀ.

| Field | Type | Meaning |
| --- | --- | --- |
| `singular_U` | `Matrix<M, M, T>` | Left singular vectors. |
| `singular_values` | `damp::array<scalar_type_t<T>, (M < N ? M : N)>` | Descending, ≥ 0. |
| `singular_V` | `Matrix<N, N, T>` | Right singular vectors. |
| `success` | `bool` | Finite input, the Jacobi sweeps converged, and every σ fits in T. |

- `as<U>();`: Converts the decomposition to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr SVDResult<M, N, U> as() const;
```

## mat::SingularValuesResult

Holds the singular values of a matrix, without U and V.

Holds the min(M, N) singular values in non-increasing order, skipping the accumulation of left and right singular vectors U and V.

| Field | Type | Meaning |
| --- | --- | --- |
| `singular_values` | `damp::array<scalar_type_t<T>, (M < N ? M : N)>` | Descending, ≥ 0. |
| `success` | `bool` | Finite input, the Jacobi sweeps converged, and every σ fits in T. |

- `as<U>();`: Converts the singular values to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr SingularValuesResult<M, N, U> as() const;
```

## mat::NullSpace

Holds an orthonormal basis of the null space (kernel) of a matrix: the last `dim` columns of `vectors`.

| Field | Type | Meaning |
| --- | --- | --- |
| `vectors` | `Matrix<N, N, T>` | Kernel basis = the last `dim` columns. |
| `dim` | `size_t` | Nullity (number of basis vectors). |

- `as<U>();`: Converts the basis to the scalar `U` (real matrices).

```cpp
template<typename U>
    requires damp::is_floating_point_v<T>
constexpr NullSpace<N, U> as() const;
```

## Algorithm

`eigenvalues` balances A (a permutation that isolates the eigenvalues it exposes, then a diagonal similarity by powers of two), brings it to a safe scale, reduces it to Hessenberg form by Householder reflections, and runs Francis double-shift QR, deflating a subdiagonal entry by the Ahues–Tisseur criterion, or, where that stalls, by the roundoff of the reduction. `symmetric_eigen` runs cyclic Jacobi rotations, which keep the small eigenvalues of a positive definite matrix accurate relative to their own size.

The pencil is reduced to Hessenberg–triangular form (A upper Hessenberg, B upper triangular) by Householder reflections and plane rotations, then the implicit double-shift QZ iteration drives A to quasi-triangular form while B stays triangular. Every transformation is orthogonal, so the computed eigenvalues are exact for a pencil within a few ε of (A, B) in norm. The arithmetic is real, as in `mat::eigenvalues`: a complex conjugate pair comes out of a 2×2 diagonal block as an exact conjugate pair.

A zero (or negligible) diagonal entry of B is an infinite eigenvalue. It is chased to the bottom of the active block by rotations and deflated there, so the finite eigenvalues are computed from a pencil whose B part is safely nonsingular. A diagonal entry of B counts as zero when it is at most $n \varepsilon \|B\|_F$: a perturbation of that size, which the backward error of the reduction already allows, makes it exactly zero. The converse does not hold: rounding in the reduction and the sweeps can leave the diagonal entry of an exactly singular B some ten to a hundred times $\varepsilon \|B\|_F$. That infinite eigenvalue then comes out finite, with |λ| of order ‖A‖/(ε‖B‖) or more, as with LAPACK's xGGEV.

The one-sided Jacobi SVD is chosen over the bidiagonal Golub–Kahan SVD because it is simple, constexpr-friendly, and computes small singular values with high relative accuracy, the property that makes the rank, the null space, and the pseudoinverse robust. A tall matrix is first reduced by Householder QR with sorted rows and pivoted columns, and the sweeps run on the triangular factor. For the matrix sizes typical of control design (n ≲ 20) its O(n³) cost per sweep is negligible.

## References

- "Balancing a Matrix for Calculation of Eigenvalues and Eigenvectors" (Parlett & Reinsch, 1969)
- "Matrix Computations" (Golub & Van Loan, 2013), §7.4–7.5 (Hessenberg reduction, Francis QR) and §8.5 (Jacobi)
- "A New Deflation Criterion for the QR Algorithm" (Ahues & Tisseur, 1997), LAPACK Working Note 122
- "Jacobi's method is more accurate than QR" (Demmel & Veselić, 1992), SIAM J. Matrix Anal. Appl. 13(4)
- "An Algorithm for Generalized Matrix Eigenvalue Problems" (Moler & Stewart, 1973), SIAM J. Numer. Anal. 10(2)
- "Matrix Computations" (Golub & Van Loan, 2013), §7.7 (the QZ method)
- "Matrix Computations" (Golub & Van Loan, 2013), §8.6 (Jacobi SVD)
- "Jacobi's method is more accurate than QR" (Demmel & Veselić, 1992), SIAM J. Matrix Anal. Appl. 13(4), https://doi.org/10.1137/0613074
- "New Fast and Accurate Jacobi SVD Algorithm: I" (Drmač & Veselić, 2008), SIAM J. Matrix Anal. Appl. 29(4)
