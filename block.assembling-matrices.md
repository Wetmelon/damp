# Assembling matrices

Assembles matrices from entries and blocks, the sizes deduced: diag, blkdiag, hcat, and vcat.

Header <damp/matrix/matrix.hpp>, Category Matrices

## Overview

Use these to write a weight, a noise covariance, or an augmented plant as you would on paper, with no size spelled. `diag` puts entries on a diagonal, and `blkdiag` puts matrices on one. `hcat` puts matrices side by side, and `vcat` stacks them. Each returns a `Matrix` whose size the compiler adds up from its arguments, so a block of the wrong size does not compile. They work in a `constexpr` design and at run time, and come with `control.hpp`, so firmware has them too.

#### Example

```cpp
constexpr auto Q = diag(1.0, 10.0);           // 2×2 weights
constexpr auto W = blkdiag(Q, Matrix{{0.5}}); // 3×3, the sizes deduced

// A plant with an integrator on its output: [A 0; −C 0]
constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
constexpr Matrix C{{1.0, 0.0}};
constexpr auto   Aa = vcat(hcat(A, Matrix<2, 1>{}), hcat(-C, Matrix<1, 1>{})); // 3×3
```

An argument is a `Matrix`, a vector, or a view, all of one scalar: a float block and a double one do not compile, as for the operators. `kron(A, B)` places a copy of B scaled by each entry of A, the Kronecker product. The entry-wise product of two matrices is `hadamard(A, B)`, and `mat::transform` applies a function to each entry of one.

## Functions

- `diag(xs...);`: Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)`.

```cpp
template<class... Ts>
constexpr auto diag(Ts xs);
```

The size is the number of arguments. Integer arguments give a double matrix, so `diag(10, 1, 100)` is a valid Q, and beside a float they give a float one. A float and a double do not mix: write both in one precision.

Note

Compare with MATLAB®'s diag([a b …]).

- `diag(d);`: Builds a square diagonal matrix from a `damp::array` of its diagonal entries.

```cpp
template<size_t N, typename T>
    requires is_matrix_element_v<T>
constexpr Matrix<N, N, T> diag(const damp::array<T, N>& d);
```

Note

Compare with MATLAB®'s diag(v).

- `diag(M v);`: Builds a square diagonal matrix from a column vector of two or more entries.

```cpp
template<MatrixLike M>
    requires(M::cols() == 1 && M::rows() != 1)
constexpr auto diag(const M& v);
```

A vector of one entry is a 1×1 matrix, which is square, so `diag` of it returns its diagonal: the same one entry.

Note

Compare with MATLAB®'s diag(v).

- `diag(M v);`: Builds a square diagonal matrix from a row vector of two or more entries.

```cpp
template<MatrixLike M>
    requires(M::rows() == 1 && M::cols() != 1)
constexpr auto diag(const M& v);
```

Note

Compare with MATLAB®'s diag(v).

- `diag(A);`: Returns the diagonal of a square matrix as a column vector, a copy.

```cpp
template<MatrixLike M>
    requires(M::rows() == M::cols())
constexpr auto diag(const M& A);
```

`A.diagonal()` is the same entries as a view, which writes them in place.

Note

Compare with MATLAB®'s diag(A).

- `blkdiag(m0, ms...);`: Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R].

```cpp
template<MatrixLike M0, MatrixLike... Ms>
    requires((SamePrecision<typename M0::value_type, typename Ms::value_type>) && ...)
constexpr auto blkdiag(const M0& m0, const Ms&... ms);
```

The blocks need not be square: the result has as many rows as theirs add up to, and as many columns. The blocks share one scalar, as the operators' operands do: a float block and a double one do not compile, so convert one with `.as<U>()`. A real block beside a complex one of its precision gives a complex result.

Note

Compare with MATLAB®'s blkdiag.

- `hcat(m0, ms...);`: Places matrices with the same number of rows side by side: `hcat(A, B)` is [A B].

```cpp
template<MatrixLike M0, MatrixLike... Ms>
    requires(((Ms::rows() == M0::rows()) && ...) && (SamePrecision<typename M0::value_type, typename Ms::value_type> && ...))
constexpr auto hcat(const M0& m0, const Ms&... ms);
```

The blocks share one scalar, as for `blkdiag`.

Note

Compare with MATLAB®'s horzcat, or [A B].

- `vcat(m0, ms...);`: Stacks matrices with the same number of columns, the first on top: `vcat(A, B)` is [A; B].

```cpp
template<MatrixLike M0, MatrixLike... Ms>
    requires(((Ms::cols() == M0::cols()) && ...) && (SamePrecision<typename M0::value_type, typename Ms::value_type> && ...))
constexpr auto vcat(const M0& m0, const Ms&... ms);
```

The blocks share one scalar, as for `blkdiag`.

Note

Compare with MATLAB®'s vertcat, or [A; B].

- `kron(a, b);`: Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each.

```cpp
template<MatrixLike A, MatrixLike B>
    requires SamePrecision<typename A::value_type, typename B::value_type>
constexpr auto kron(const A& a, const B& b);
```

An m × n A and a p × q B give an mp × nq `Matrix` whose block (i, j) is $a_{ij} B$. It assembles the matrices of a lifted model: `kron(Matrix<N, N>::identity(), A)` repeats A down the diagonal, and `kron(A, Matrix<2, 2>::identity())` gives each entry of A to two axes. A and B share one scalar, as the operators' operands do.

```cpp
constexpr Matrix A{{1.0, 2.0}, {3.0, 4.0}};
constexpr auto   K = kron(A, Matrix<2, 2>::identity()); // 4×4: [1·I 2·I; 3·I 4·I]
```

Note

Compare with MATLAB®'s kron(A, B).
