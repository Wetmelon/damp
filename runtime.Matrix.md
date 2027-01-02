# Matrix

Holds a fixed-size matrix on the stack, with its arithmetic, in constant expressions or at run time.

Header <damp/matrix/matrix.hpp>, Category Matrices

## Description

A literal gives every entry, row by row, and deduces the size and the scalar: `Matrix{{1.0, 2.0}, {3.0, 4.0}}` is a 2×2 matrix of double. The scalar `T` is double unless you name another, and a float matrix and a double one do not mix in an operator: `A.as<float>()` converts. The same code runs in a `constexpr` design and in a tick, with no heap.

The class has the entries, the arithmetic, the transpose, the norm, the trace, and views of a block, a row, a column, or the diagonal, which read and write the matrix in place (Views and blocks). `mat::transform`, `mat::all_of`, and `mat::any_of` apply a function or a test to every entry. The linear algebra is in its own modules (Factorizations and linear solves, Eigenvalues and singular values, Matrix functions), which solve where you might invert: `mat::solve(A, b)`, not an inverse times b.

#### Example

```cpp
constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}}; // 2×2 double, written by rows
constexpr ColVec x{1.0, 0.5};                 // a column, written flat
constexpr auto   y = A * x;                   // ColVec<2>
constexpr auto   P = (A.transpose() * A) + Matrix<2, 2>::identity();
constexpr double tr = P.trace();
const auto       r0 = A.row(0);               // the first row, a view of A
const auto       Af = A.as<float>();          // the same entries in float
```

## Construction

- `Matrix();`: Makes a matrix of zeros.

```cpp
constexpr Matrix();
```

- `Matrix(Matrix<Rows, Cols, U> other);`: Converts a matrix of another scalar, explicitly, as `other.as<T>()` does.

```cpp
template<typename U>
constexpr Matrix(const Matrix<Rows, Cols, U>& other);
```

It and `.as<U>()` are the only spellings of a change in precision.

- `Matrix(rows...);`: Makes a matrix from its rows, `Matrix{{a, b}, {c, d}}`, each row's length checked at compile time.

```cpp
template<size_t... Ns>
    requires(sizeof...(Ns) == Rows && ((Ns == Cols) && ...))
constexpr Matrix(const T (&... rows)[Ns]);
```

Rows rows of Cols entries each: a short or a long literal does not compile, and nothing is filled in. The size and the scalar are deduced from the literal; name them, `Matrix<2, 2, float>{{…}}`, only for entries of another type. To set a few entries, start from zeros, `Matrix<R, C>{}`. `A = {{…}}` assigns through it.

- `Matrix(arr);`: Makes a matrix from a `damp::array` of its entries, row by row.

```cpp
constexpr Matrix(const damp::array<T, Rows * Cols>& arr);
```

- `Matrix(value);`: Makes a 1×1 matrix from its one entry, implicitly, since a 1×1 matrix is its scalar.

```cpp
template<typename U>
    requires(Rows == 1 && Cols == 1 && damp::convertible_to<const U&, T>)
constexpr Matrix(const U& value);
```

A SISO weight or noise reads `.R = 1.0`. A template, so braces never reach it: `Matrix<1, 1>{{x}}` is the literal of its one row, as any matrix's.

- `Matrix(block);`: Copies a block of the same shape into a matrix of its own; explicit where the precision changes.

```cpp
template<size_t ParentCols, typename U>
constexpr Matrix(const Block<Rows, Cols, ParentCols, U>& block);
```

- `Matrix(M other);`: Copies a view or any other `MatrixLike` of the same shape into a matrix of its own; explicit where the precision changes.

```cpp
template<MatrixLike M>
    requires(M::rows() == Rows && M::cols() == Cols && !damp::is_same_v<damp::remove_cvref_t<M>, Matrix<Rows, Cols, T>>)
constexpr Matrix(const M& other);
```

## Object functions

| Member | What it is |
| --- | --- |
| `A(i, j)``A(i, j) = v` | Entry (i, j), counted from 0; writable on a matrix that is not const. |
| `A + B``A - B``-A` | The sum, the difference, and the negation, of one shape and one scalar. |
| `A * B``A * x` | The matrix product; a matrix times a `ColVec` gives a `ColVec`. |
| `A * s``A / s``A + s``A - s` | A scalar on every entry. |
| `A += B``A -= B``A *= s``A /= s` | The arithmetic in place; `+=` and `-=` also take a scalar. |
| `A == B``A != B` | Whether every entry is equal. |
| `A.t()``A.transpose()``A.conjugate_transpose()` | The transpose: a view of A, or a copy; and the conjugate transpose Aᴴ, a copy. |
| `A.as<U>()` | A copy in the scalar U: the one way to change precision. |
| `Matrix<R, C>::identity()``zeros()``constant(v)` | The identity, all zeros, and every entry v. |
| `A.block<R, C>(i, j)``A.row(i)``A.col(j)``A.head<N>()``A.tail<N>()``A.diagonal()` | Views that read and write A in place. |
| `A.upper_triangle()``A.lower_triangle()` | Read-only views of a triangle, the entries on the other side of the diagonal read as 0. |
| `A.row_vector(i)``A.col_vector(j)``A.reshape<R, C>()` | Copies: a row, a column, and the same entries in another shape, row by row. |
| `A.norm()``A.trace()``A.sum()``A.mean()``A.dot(B)` | The Frobenius norm, the sum of the diagonal, the sum of every entry, their mean, and the sum of the products of A's and B's entries. |
| `A.data()``A.begin()``A.end()``A.fill(v)` | The entries in row order, as an array, and every entry set to v. |
| `rows()``cols()` | The number of rows and of columns. |

- `operator()(row, col);`: Returns entry (row, col), to read or write: `A(0, 1) = 2.0;`.

```cpp
constexpr T& operator()(size_t row, size_t col);
```

| Argument | Meaning |
| --- | --- |
| `row` | Row, from 0. |
| `col` | Column, from 0. |

Returns: A reference to the entry.

- `operator+(a, b);`: Adds two matrices or views of the same shape and precision, entry by entry.

```cpp
template<MatrixLike A, MatrixLike B>
    requires(A::rows() == B::rows() && A::cols() == B::cols() && SamePrecision<typename A::value_type, typename B::value_type>)
constexpr auto operator+(const A& a, const B& b);
```

The shapes must be equal, as for `+=`: a column plus a row, or a matrix plus one of its rows, is a missing transpose and does not compile. An offset on every entry is `A + scalar`.

- `operator-(a, b);`: Subtracts two matrices or views of the same shape and precision, entry by entry.

```cpp
template<MatrixLike A, MatrixLike B>
    requires(A::rows() == B::rows() && A::cols() == B::cols() && SamePrecision<typename A::value_type, typename B::value_type>)
constexpr auto operator-(const A& a, const B& b);
```

The shapes must be equal, as for `+`. An offset on every entry is `A - scalar`.

- `operator-(a);`: Negates every entry of a matrix or a view.

```cpp
template<MatrixLike A>
constexpr auto operator-(const A& a);
```

- `operator+(a, scalar);`: Adds a scalar to every entry.

```cpp
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
constexpr auto operator+(const A& a, Scalar scalar);
```

- `operator-(a, scalar);`: Subtracts a scalar from every entry.

```cpp
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
constexpr auto operator-(const A& a, Scalar scalar);
```

- `operator-(scalar, a);`: Subtracts every entry from a scalar.

```cpp
template<typename Scalar, MatrixLike A>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
constexpr auto operator-(Scalar scalar, const A& a);
```

- `operator*(a, b);`: Multiplies two matrices or views of the same precision whose inner sizes agree.

```cpp
template<MatrixLike A, MatrixLike B>
    requires(A::cols() == B::rows() && SamePrecision<typename A::value_type, typename B::value_type>)
constexpr auto operator*(const A& a, const B& b);
```

An m × k times a k × n gives an m × n `Matrix`. A view multiplies in place, with no copy: `A.t() * B` is $A^\top B$. A matrix times a `ColVec` gives a `ColVec`.

- `operator*(a, scalar);`: Multiplies every entry by a scalar.

```cpp
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
constexpr auto operator*(const A& a, Scalar scalar);
```

- `operator*(scalar, a);`: Multiplies every entry by a scalar.

```cpp
template<typename Scalar, MatrixLike A>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
constexpr auto operator*(Scalar scalar, const A& a);
```

- `operator/(a, scalar);`: Divides every entry by a scalar.

```cpp
template<MatrixLike A, typename Scalar>
    requires(damp::is_arithmetic_v<Scalar> || is_matrix_element_v<Scalar>)
constexpr auto operator/(const A& a, Scalar scalar);
```

- `operator+=(other);`: Adds a matrix or a view of the same shape, in place.

```cpp
template<MatrixLike M>
    requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, T>)
constexpr Matrix& operator+=(const M& other);
```

- `operator-=(other);`: Subtracts a matrix or a view of the same shape, in place.

```cpp
template<MatrixLike M>
    requires(M::rows() == Rows && M::cols() == Cols && ConvertsExactly<typename M::value_type, T>)
constexpr Matrix& operator-=(const M& other);
```

- `operator+=(scalar);`: Adds `scalar` to every entry, in place.

```cpp
constexpr Matrix& operator+=(T scalar);
```

- `operator-=(scalar);`: Subtracts `scalar` from every entry, in place.

```cpp
constexpr Matrix& operator-=(T scalar);
```

- `operator*=(scalar);`: Multiplies every entry by `scalar`, in place.

```cpp
constexpr Matrix& operator*=(T scalar);
```

- `operator/=(scalar);`: Divides every entry by `scalar`, in place.

```cpp
constexpr Matrix& operator/=(T scalar);
```

- `operator==(other);`: Returns whether every entry equals the other matrix's.

```cpp
constexpr bool operator==(const Matrix& other) const;
```

Entries compare as their scalar does, so −0 equals 0. Under `-ffast-math` a NaN may compare either way: test for one with `damp::isfinite` or `mat::all_of`.

- `operator!=(other);`: Returns whether some entry differs from the other matrix's.

```cpp
constexpr bool operator!=(const Matrix& other) const;
```

- `transpose();`: Returns the transpose, a copy.

```cpp
constexpr Matrix<Cols, Rows, T> transpose() const;
```

Returns: The Cols × Rows matrix whose entry (j, i) is this one's (i, j).

#### See also

- `t()` for the transpose as a view, with no copy

- `t();`: Returns the transpose as a view, which reads and writes this matrix in place with no copy.

```cpp
constexpr TransposeView<Rows, Cols, T> t();
```

`A.t() * B` multiplies by the transpose without forming it. On a temporary it returns a copy, as `transpose()` does, since a view would dangle.

Returns: A `TransposeView`: its entry (i, j) is this matrix's (j, i).

- `conjugate_transpose();`: Returns the conjugate transpose Aᴴ, a copy.

```cpp
constexpr Matrix<Cols, Rows, T> conjugate_transpose() const;
```

Its entry (i, j) is $\overline{A_{ji}}$. For a real matrix it is the transpose.

Returns: The Cols × Rows conjugate transpose.

- `as<U>();`: Converts to the scalar U: the one way to change precision.

```cpp
template<typename U>
constexpr Matrix<Rows, Cols, U> as() const;
```

- `zeros();`: Returns a matrix of zeros, as `Matrix<R, C>{}` is.

```cpp
static constexpr Matrix zeros();
```

- `constant(value);`: Returns a matrix with every entry `value`.

```cpp
static constexpr Matrix constant(const T& value);
```

- `identity();`: Returns the identity matrix: ones on the diagonal, zeros elsewhere.

```cpp
static constexpr Matrix identity();
```

- `block<Brows, Bcols>(start_row, start_col);`: Returns a view of the Brows × Bcols block at (`start_row`, `start_col`), which reads and writes this matrix in place.

```cpp
template<size_t Brows, size_t Bcols>
constexpr Block<Brows, Bcols, Cols, T> block(size_t start_row, size_t start_col);
```

On a temporary, such as `(A * B).block<2, 2>(0, 0)`, it returns a copy instead, since a view of the temporary would dangle.

| Argument | Meaning |
| --- | --- |
| `start_row` | Row of the block's top-left entry, from 0. |
| `start_col` | Column of the block's top-left entry, from 0. |

Returns: A `Block` that reads and writes the entries in place.

- `diagonal();`: Returns a view of the diagonal of a square matrix, which reads and writes it in place.

```cpp
constexpr Diagonal<Rows, T> diagonal();
```

Returns: A `Diagonal`: `d(i)` is entry (i, i).

- `row(row_index);`: Returns a view of row `row_index`, which reads and writes it in place.

```cpp
constexpr RowView<Rows, Cols, T> row(size_t row_index);
```

On a temporary it returns a copy, a 1 × Cols matrix, since a view would dangle.

| Argument | Meaning |
| --- | --- |
| `row_index` | The row, from 0. |

Returns: A `RowView`: `r(j)` is entry (`row_index`, j).

- `col(col_index);`: Returns a view of column `col_index`, which reads and writes it in place.

```cpp
constexpr ColView<Rows, Cols, T> col(size_t col_index);
```

On a temporary it returns a copy, a Rows × 1 matrix, since a view would dangle.

| Argument | Meaning |
| --- | --- |
| `col_index` | The column, from 0. |

Returns: A `ColView`: `c(i)` is entry (i, `col_index`).

- `head<NewRows>();`: Returns a view of the first NewRows rows, which reads and writes them in place.

```cpp
template<size_t NewRows>
constexpr Block<NewRows, Cols, Cols, T> head();
```

On a column vector, the first NewRows entries: `x.head<2>()`; a `RowVec`'s `head` counts entries too. On a temporary it returns a copy.

Returns: A `Block` of the first NewRows rows.

- `tail<NewRows>();`: Returns a view of the last NewRows rows, which reads and writes them in place.

```cpp
template<size_t NewRows>
constexpr Block<NewRows, Cols, Cols, T> tail();
```

On a column vector, the last NewRows entries: `x.tail<2>()`; a `RowVec`'s `tail` counts entries too. On a temporary it returns a copy.

Returns: A `Block` of the last NewRows rows.

- `diagonal(diag);`: Returns a diagonal matrix with the entries of `diag` on its diagonal; the free `diag(a, b, …)` is the usual spelling.

```cpp
static constexpr Matrix diagonal(const damp::array<T, Rows>& diag);
```

The free `diag` deduces the size from its arguments: `diag(1.0, 10.0)` is 2×2.

| Argument | Meaning |
| --- | --- |
| `diag` | The diagonal entries, from the top left. |

Returns: The square matrix with `diag` on its diagonal and zeros elsewhere.

- `upper_triangle();`: Returns a read-only view of the upper triangle, the entries below the diagonal read as 0.

```cpp
constexpr UpperTriangle<Rows, T> upper_triangle() const;
```

`mat::solve(U, b)` on it solves the triangular system by back substitution.

Returns: An `UpperTriangle`.

- `lower_triangle();`: Returns a read-only view of the lower triangle, the entries above the diagonal read as 0.

```cpp
constexpr LowerTriangle<Rows, T> lower_triangle() const;
```

`mat::solve(L, b)` on it solves the triangular system by forward substitution.

Returns: A `LowerTriangle`.

- `reshape<NewRows, NewCols>();`: Returns the same entries in a NewRows × NewCols matrix, read and written row by row, as NumPy's C order does.

```cpp
template<size_t NewRows, size_t NewCols>
constexpr Matrix<NewRows, NewCols, T> reshape() const;
```

Note

Differs from MATLAB®'s reshape, which is column-major.

Returns: The reshaped matrix.

- `row_vector(row_index);`: Returns row `row_index` as a 1 × Cols matrix, a copy.

```cpp
constexpr Matrix<1, Cols, T> row_vector(size_t row_index) const;
```

| Argument | Meaning |
| --- | --- |
| `row_index` | The row, from 0. |

Returns: The row.

#### See also

- `row()` for a view of the row, which writes it in place

- `col_vector(col_index);`: Returns column `col_index` as a Rows × 1 matrix, a copy.

```cpp
constexpr Matrix<Rows, 1, T> col_vector(size_t col_index) const;
```

| Argument | Meaning |
| --- | --- |
| `col_index` | The column, from 0. |

Returns: The column.

#### See also

- `col()` for a view of the column, which writes it in place

- `trace();`: Returns the trace of a square matrix, the sum of its diagonal entries.

```cpp
constexpr T trace() const;
```

Returns: The trace.

- `norm();`: Returns the Frobenius norm, the square root of the sum of every entry's squared magnitude.

```cpp
constexpr scalar_type_t<T> norm() const;
```

$$
\|A\|_F = \sqrt{\textstyle\sum_{i,j} |a_{ij}|^2}
$$

For a vector it is the Euclidean length. It is real for a complex matrix too. No square overflows or underflows, under `-ffast-math` as well: the result overflows only when the norm itself is past the largest finite value. An entry that is NaN or ±Inf, in either part of a complex one, gives a norm that is not finite, so a check on a residual's norm cannot pass on a NaN.

Returns: The Frobenius norm, a real scalar.

#### Algorithm

The plain sum of squares, in one pass, when it is finite and neither overflows nor underflows; otherwise each entry is divided by the largest magnitude before it is squared, and the root multiplied back.

#### References

- "A portable Fortran program to find the Euclidean norm of a vector" (Blue, 1978), ACM TOMS 4(1)

#### See also

- `mat::two_norm()`, `mat::one_norm()`, and `mat::infinity_norm()` for the induced norms of a square matrix

- `dot(other);`: Returns the Frobenius inner product with `other`, the sum of the products of their entries.

```cpp
constexpr T dot(const Matrix& other) const;
```

$$
\langle A, B\rangle = \textstyle\sum_{i,j} \overline{a_{ij}}\, b_{ij} = \operatorname{tr}(A^H B)
$$

The conjugate is nothing on a real matrix, where it is the sum of $a_{ij} b_{ij}$.

| Argument | Meaning |
| --- | --- |
| `other` | The matrix of the same shape. |

Returns: The inner product.

- `sum();`: Returns the sum of every entry.

```cpp
constexpr T sum() const;
```

Returns: The sum.

- `mean();`: Returns the mean of every entry.

```cpp
constexpr T mean() const;
```

Returns: The sum over Rows · Cols.

- `data();`: Returns a pointer to the entries, row by row, to write.

```cpp
constexpr T* data();
```

- `begin();`: Returns a pointer to the first entry, so a range-for visits every entry, row by row.

```cpp
constexpr T* begin();
```

- `end();`: Returns a pointer past the last entry.

```cpp
constexpr T* end();
```

- `fill(value);`: Sets every entry to `value`.

```cpp
constexpr void fill(const T& value);
```

- `rows();`: Returns the number of rows.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns.

```cpp
static constexpr size_t cols();
```

## Related functions

- `hadamard(a, b);`: Multiplies two matrices or views of the same shape and precision entry by entry, the Hadamard product.

```cpp
template<MatrixLike A, MatrixLike B>
    requires(A::rows() == B::rows() && A::cols() == B::cols() && SamePrecision<typename A::value_type, typename B::value_type>)
constexpr auto hadamard(const A& a, const B& b);
```

Entry (i, j) of the result is $a_{ij} b_{ij}$. The shapes must be equal, as for `+`, and two vectors of one type give that type: `hadamard(w, x)` weighs each state of x by its entry of w. `A * B` is the matrix product.

```cpp
const ColVec w{1.0, 0.5, 0.0};
const ColVec x{2.0, 4.0, 8.0};
const ColVec y = hadamard(w, x); // {2, 2, 0}
```

Note

Compare with MATLAB®'s A .* B (times).

- `quadratic_form(m, x);`: Returns M X Mᵀ for a symmetric X, itself symmetric to the last bit.

```cpp
template<MatrixLike Mat, MatrixLike Sym>
    requires(Mat::cols() == Sym::rows() && Sym::rows() == Sym::cols() && SamePrecision<typename Mat::value_type, typename Sym::value_type>)
constexpr auto quadratic_form(const Mat& m, const Sym& x);
```

Use it to propagate a covariance, $A P A^\top$ or $C P C^\top$, where keeping the result exactly symmetric keeps it positive definite from one step to the next. Only the lower triangle of the outer product is computed and mirrored, about half the multiplies of a general triple product.

X must be symmetric: otherwise the result is the lower triangle of $M X M^\top$, mirrored, and not the product. For a complex scalar it takes the plain transpose, not the conjugate one.

Returns: The p × p symmetric matrix M X Mᵀ.

- `mat::transform(A, f);`: Applies `f` to every entry, B(i, j) = f(A(i, j)), as `std::transform` does to a range.

```cpp
template<size_t R, size_t C, typename T, typename F>
constexpr auto transform(const Matrix<R, C, T>& A, F f);
```

The result's scalar is what `f` returns, so the magnitudes of a complex matrix come back real; it must be a matrix scalar (`float`, `double`, or `damp::complex`).

```cpp
const auto absA = mat::transform(A, [](double v) { return damp::abs(v); }); // |A|, entrywise
```

| Argument | Meaning |
| --- | --- |
| `A` | Matrix. |
| `f` | Callable on one entry. |

Returns: f applied to each entry of A.

- `mat::all_of(A, p);`: Returns whether `p` holds for every entry of `A`, as `std::all_of` does on a range.

```cpp
template<size_t R, size_t C, typename T, typename P>
constexpr bool all_of(const Matrix<R, C, T>& A, P p);
```

Row by row, stopping at the first entry that fails.

```cpp
const bool finite = mat::all_of(x, [](double v) { return damp::isfinite(v); });
```

| Argument | Meaning |
| --- | --- |
| `A` | Matrix. |
| `p` | Predicate on one entry. |

Returns: true when p(A(i, j)) holds for every i, j.

- `mat::any_of(A, p);`: Returns whether `p` holds for some entry of `A`, as `std::any_of` does on a range.

```cpp
template<size_t R, size_t C, typename T, typename P>
constexpr bool any_of(const Matrix<R, C, T>& A, P p);
```

Row by row, stopping at the first entry that passes.

```cpp
const bool saturated = mat::any_of(u, [&](double v) { return damp::abs(v) >= u_max; });
```

| Argument | Meaning |
| --- | --- |
| `A` | Matrix. |
| `p` | Predicate on one entry. |

Returns: true when p(A(i, j)) holds for at least one i, j.

- `mat::block<R, C>(m, r, c);`: Returns the R × C block at (r, c), as `m.block<R, C>(r, c)` does, for a template, where the member call needs `.template`.

```cpp
template<size_t R, size_t C, typename M>
constexpr auto block(M&& m, size_t r, size_t c);
```

- `mat::segment<N>(v, i);`: Returns the N entries from i, as `v.segment<N>(i)` does, for a template, where the member call needs `.template`.

```cpp
template<size_t N, typename V>
constexpr auto segment(V&& v, size_t i);
```

- `mat::head<N>(m);`: Returns the first N rows (a row vector's first N entries), as `m.head<N>()` does, for a template.

```cpp
template<size_t N, typename M>
constexpr auto head(M&& m);
```

- `mat::tail<N>(m);`: Returns the last N rows (a row vector's last N entries), as `m.tail<N>()` does, for a template.

```cpp
template<size_t N, typename M>
constexpr auto tail(M&& m);
```

- `mat::reshape<R, C>(m);`: Returns the matrix reshaped to R × C, as `m.reshape<R, C>()` does, for a template.

```cpp
template<size_t R, size_t C, typename M>
constexpr auto reshape(const M& m);
```

- `mat::at<R, C>(m);`: Returns entry (R, C) of a pattern or a constant matrix, as `m.at<R, C>()` does, for a template.

```cpp
template<size_t R, size_t C, typename M>
constexpr auto at(M&& m);
```

- `mat::set_block<R, C>(m, b);`: Writes `b` into a pattern matrix at (R, C), as `m.set_block<R, C>(b)` does, for a template.

```cpp
template<size_t R, size_t C, typename M, typename B>
constexpr void set_block(M& m, const B& b);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Rows` | Number of rows. |
| `Cols` | Number of columns. |
| `T` | Scalar, double by default: `float`, `double`, or `damp::complex` of one of them. A matrix is not a scalar: for a matrix of blocks, use one matrix and its `block<R, C>(i, j)` views; for a table on several axes, `LUT1D`, `LUT2D`, or `LUT3D`. |

## Other names

| Name | What it is |
| --- | --- |
| `Mat2` | `Matrix<2, 2, T>` |
| `Mat3` | `Matrix<3, 3, T>` |
| `Mat3x4` | `Matrix<3, 4, T>` |
| `Mat4` | `Matrix<4, 4, T>` |
| `Mat4x3` | `Matrix<4, 3, T>` |
