# Views and blocks

Reads and writes a block, a row, or a column of a matrix in place, without a copy. Views a matrix as its transpose, its diagonal, or a triangle, without a copy.

Header <damp/matrix/matrix.hpp>, Category Matrices and matrix operations

## Overview

A view is a small object that points into a matrix: reading it reads the matrix, and writing it writes the matrix. Use one to fill a part of a larger matrix, such as an augmented plant or a covariance with a block per sensor, to read a row or a column as a vector, or to read a matrix as its transpose or a triangle without copying it. A call on the matrix makes each one:

- `A.block<R, C>(i, j)`: the R × C block whose top-left entry is (i, j), a `Block`;

- `A.row(i)` and `A.col(j)`: one row or one column, a `RowView` or a `ColView`;

- `x.segment<L>(i)`, `A.head<R>()`, and `A.tail<R>()`: L entries of a vector, or the first or last R rows, each a `Block`;

- `A.diagonal()`: the diagonal of a square matrix, a `Diagonal`;

- `A.t()`: the transpose, a `TransposeView`;

- `A.lower_triangle()` and `A.upper_triangle()`: a `LowerTriangle` or an `UpperTriangle`, read-only.

#### Example

```cpp
Matrix<3, 3> P{};
P.block<2, 2>(0, 0) = Matrix{{1.0, 0.1}, {0.1, 2.0}}; // writes into P, no copy
P.block<2, 2>(0, 0) += Matrix<2, 2>::identity();      // adds in place
P.row(2) = RowVec{0.0, 0.0, 5.0};                     // a row, or a column with col(j)
P.diagonal()(2) = 6.0;                                // P(2, 2), through the diagonal
const double p01 = P.t()(1, 0);                       // the transpose, read in place: P(0, 1)
const Matrix top = P.block<2, 3>(0, 0);              // a copy of the first two rows
```

A view takes what its matrix takes: `v(i, j)` reads and writes an entry, `v = M` copies a matrix of the same shape into it, and a view goes wherever a matrix is read (`A.t() * B`, `x + A.col(0)`). A block also takes `+=`, `-=`, `*=`, and `/=`, and `= 0.0` sets every entry. A row, a column, and the diagonal take one subscript, `v(i)`. `Matrix top = view;` copies a view into a `Matrix` of its own.

A view points into its matrix and must not outlive it. On a temporary, such as the result of `A * B`, these calls return a copy instead of a view, so `(A * B).row(0)` is a `Matrix` that owns its entries. A view of a `const` matrix is read-only.

The transpose view writes through: `A.t() = B` writes the transpose of B into A. The diagonal takes a column, `P.diagonal() = ColVec{1.0, 2.0, 3.0}`, and `to_vector()` copies it out. The triangles are read-only, and exist for `mat::solve(L, B)` and `mat::solve(U, B)`, which solve a triangular system by substitution, as a Cholesky or an LU factor gives one (Factorizations and linear solves):

```cpp
constexpr Matrix L{{2.0, 0.0}, {1.0, 3.0}};
const auto       x = mat::solve(L.lower_triangle(), ColVec{2.0, 4.0}); // an optional: empty on a zero pivot
```

## Block

Reads and writes a Rows × Cols block of a matrix in place, made by `A.block<R, C>(i, j)`.

`b(i, j)` is the block's entry (i, j), from its top-left corner. Assign a matrix of the same shape to write it, add to it with `+=`, or set every entry with `b = 0.0`. `A.head<R>()`, `A.tail<R>()`, and a vector's `x.segment<L>(i)` make one too. It must not outlive its matrix.

- `Block(data_ptr_, offset_);`: Makes a view of the block whose top-left entry is entry `offset_` of the storage at `data_ptr_`.

```cpp
constexpr Block(T* data_ptr_, size_t offset_ = 0);
```

- `operator()(r, c);`: Returns the block's entry (r, c), to read or write: an entry of the matrix it points into.

```cpp
constexpr T& operator()(size_t r, size_t c);
```

- `data();`: Returns a pointer to the block's first entry; its rows are ParentCols apart.

```cpp
constexpr T* data();
```

- `block<Brows, Bcols>(start_row, start_col);`: Returns a view of a Brows × Bcols block of this block, at (`start_row`, `start_col`) from its top-left corner.

```cpp
template<size_t Brows, size_t Bcols>
constexpr Block<Brows, Bcols, ParentCols, T> block(size_t start_row, size_t start_col);
```

- `operator+=(other);`: Adds a matrix or a view of the same shape to the block, in place.

```cpp
template<class M>
    requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, value_type>)
constexpr Block& operator+=(const M& other);
```

- `operator-=(other);`: Subtracts a matrix or a view of the same shape from the block, in place.

```cpp
template<class M>
    requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, value_type>)
constexpr Block& operator-=(const M& other);
```

- `operator+=(scalar);`: Adds `scalar` to every entry of the block, in place.

```cpp
constexpr Block& operator+=(T scalar);
```

- `operator-=(scalar);`: Subtracts `scalar` from every entry of the block, in place.

```cpp
constexpr Block& operator-=(T scalar);
```

- `operator*=(scalar);`: Multiplies every entry of the block by `scalar`, in place.

```cpp
constexpr Block& operator*=(T scalar);
```

- `operator/=(scalar);`: Divides every entry of the block by `scalar`, in place.

```cpp
constexpr Block& operator/=(T scalar);
```

- `to_vector();`: Copies a block of one column into a `ColVec` of its own.

```cpp
template<size_t R = Rows, size_t C = Cols>
    requires(C == 1)
constexpr ColVec<R, value_type> to_vector() const;
```

- `to_vector();`: Copies a block of one row into a `RowVec` of its own.

```cpp
template<size_t R = Rows, size_t C = Cols>
    requires(R == 1 && C > 1)
constexpr RowVec<C, value_type> to_vector() const;
```

- `size();`: Returns the number of entries, Rows · Cols.

```cpp
static constexpr size_t size();
```

- `rows();`: Returns the number of rows.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns.

```cpp
static constexpr size_t cols();
```

## Diagonal

Reads and writes the diagonal of a square matrix in place, made by `A.diagonal()`.

`d(i)` is entry (i, i). Assign a column of N entries to set the whole diagonal, `P.diagonal() = ColVec{1.0, 2.0, 3.0}`, and copy it out with `to_vector()`. As a matrix it reads as the diagonal matrix, 0 off the diagonal. It must not outlive its matrix.

- `operator()(i);`: Returns diagonal entry i, the matrix's (i, i), to read or write.

```cpp
constexpr auto& operator()(size_t i);
```

- `to_vector();`: Copies the diagonal into a `ColVec` of its own.

```cpp
constexpr ColVec<N, damp::remove_const_t<T>> to_vector() const;
```

- `rows();`: Returns the number of rows, N.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns, N.

```cpp
static constexpr size_t cols();
```

- `size();`: Returns the number of diagonal entries, N.

```cpp
static constexpr size_t size();
```

## UpperTriangle

Reads the upper triangle of a square matrix in place, made by `A.upper_triangle()`, for `mat::solve(U, B)`.

`u(i, j)` is the matrix's entry on and above the diagonal, and 0 below it. It is read-only: `mat::solve(U, B)` on it solves $U X = B$ by back substitution, with no copy and no factorization. It must not outlive its matrix.

- `operator()(r, c);`: Returns entry (r, c) on or above the diagonal, and 0 below it.

```cpp
constexpr value_type operator()(size_t r, size_t c) const;
```

- `rows();`: Returns the number of rows, N.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns, N.

```cpp
static constexpr size_t cols();
```

## LowerTriangle

Reads the lower triangle of a square matrix in place, made by `A.lower_triangle()`, for `mat::solve(L, B)`.

`l(i, j)` is the matrix's entry on and below the diagonal, and 0 above it. It is read-only: `mat::solve(L, B)` on it solves $L X = B$ by forward substitution, with no copy and no factorization. It must not outlive its matrix.

- `operator()(r, c);`: Returns entry (r, c) on or below the diagonal, and 0 above it.

```cpp
constexpr value_type operator()(size_t r, size_t c) const;
```

- `rows();`: Returns the number of rows, N.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns, N.

```cpp
static constexpr size_t cols();
```

## RowView

Reads and writes one row of a matrix in place, made by `A.row(i)`.

`r(j)` and `r[j]` are entry j of the row. Assign a row or a column of Cols entries to write it, `A.row(2) = RowVec{0.0, 0.0, 5.0}`, and copy it out with `to_vector()`. As a matrix it is 1 × Cols. It must not outlive its matrix.

- `operator()(c);`: Returns entry c of the row, to read or write.

```cpp
constexpr auto& operator()(size_t c);
```

- `operator[](c);`: Returns entry c of the row, to read or write, as `r(c)` does.

```cpp
constexpr auto& operator[](size_t c);
```

- `data();`: Returns a pointer to the row's first entry; the row's entries are contiguous.

```cpp
constexpr auto* data();
```

- `to_vector();`: Copies the row into a `RowVec` of its own.

```cpp
constexpr RowVec<Cols, value_type> to_vector() const;
```

- `to_col_vector();`: Copies the row into a `ColVec` of its own, its transpose, for a product that takes a column.

```cpp
constexpr ColVec<Cols, value_type> to_col_vector() const;
```

- `size();`: Returns the number of entries, Cols.

```cpp
static constexpr size_t size();
```

- `rows();`: Returns the number of rows, 1.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns, Cols.

```cpp
static constexpr size_t cols();
```

## ColView

Reads and writes one column of a matrix in place, made by `A.col(j)`.

`c(i)` and `c[i]` are entry i of the column. Assign a column or a row of Rows entries to write it, `A.col(0) = ColVec{1.0, 2.0}`, and copy it out with `to_vector()`. As a matrix it is Rows × 1. Its entries are a row apart in the matrix's storage. It must not outlive its matrix.

- `operator()(r);`: Returns entry r of the column, to read or write.

```cpp
constexpr auto& operator()(size_t r);
```

- `operator[](r);`: Returns entry r of the column, to read or write, as `c(r)` does.

```cpp
constexpr auto& operator[](size_t r);
```

- `to_vector();`: Copies the column into a `ColVec` of its own.

```cpp
constexpr ColVec<Rows, value_type> to_vector() const;
```

- `size();`: Returns the number of entries, Rows.

```cpp
static constexpr size_t size();
```

- `rows();`: Returns the number of rows, Rows.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns, 1.

```cpp
static constexpr size_t cols();
```

## TransposeView

Reads and writes a matrix as its transpose, in place with no copy, made by `A.t()`.

`t(i, j)` is the matrix's entry (j, i). It goes wherever a matrix is read, so `A.t() * B` multiplies by the transpose without forming it, and assigning to it, `A.t() = B`, writes the transpose of B into A. `Matrix At = A.t();` copies it out, as `A.transpose()` does. It must not outlive its matrix.

- `operator()(r, c);`: Returns entry (r, c) of the transpose, the matrix's (c, r), to read or write.

```cpp
constexpr auto& operator()(size_t r, size_t c);
```

- `rows();`: Returns the number of rows, the viewed matrix's number of columns.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns, the viewed matrix's number of rows.

```cpp
static constexpr size_t cols();
```
