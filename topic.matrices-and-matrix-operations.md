# Matrices and matrix operations

Fixed-size matrices and vectors, linear solves and the factorizations under them, eigenvalues and singular values, matrix functions, the Riccati and Lyapunov equations, and sparse and constant matrices. The ODE solvers of a simulation are under Analysis and simulation.

A design builds its matrices once, at compile time and in double; a tick multiplies by them each period, in float on most targets. The same `Matrix` serves both: `constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}};` in a design, `const auto y = C * x;` in a tick, and `.as<float>()` between the two. Float and double do not mix in one operator.

The pages run in the order you meet them: `Matrix`, `ColVec`, and `RowVec`; assembling weights and augmented plants with `diag`, `blkdiag`, `hcat`, and `vcat`; reading and writing parts of a matrix in place; solving linear systems; eigenvalues and the SVD; matrix functions such as `expm`; and the Riccati and Lyapunov equations under the LQ designs. Sparse and constant matrices come last: a Jacobian whose zeros are known, as an ESKF's.

All of it runs in a `constexpr` design. The products, factorizations, and solves have a fixed cost and run on a tick too; the eigenvalue, SVD, and Riccati solvers iterate, and belong in a design.

## Example

```cpp
// A mass on a spring and a damper: x = [position, speed], u = force, y = position
constexpr double kTs = 0.01; // [s]
constexpr Matrix A{{0.0, 1.0}, {-4.0, -0.8}};
constexpr Matrix B{{0.0}, {1.0}};
constexpr Matrix C{{1.0, 0.0}};

// Assemble: the plant with an integrator of the position, [ẋ; ż] = [A 0; C 0] [x; z] + [B; 0] u
constexpr auto Ai = vcat(hcat(A, Matrix<2, 1>{}), hcat(C, Matrix<1, 1>{}));
constexpr auto Bi = vcat(B, Matrix<1, 1>{});

// Solve, don't invert: where a 1 N force holds the mass, A x + B u = 0
constexpr auto x_ss = mat::solve(A, -B); // empty if A were singular; here [0.25; 0]

// Eigenvalues: the poles, −0.4 ± 1.96j, lightly damped
constexpr auto poles = mat::compute_eigenvalues(A);

// A matrix function: the transition over one period, x[k+1] = Φ x[k] with the force at 0
constexpr auto Phi = mat::expm(A * kTs);

// On the target, in float: the matrix converted once, a product each tick
constexpr auto kPhi = Phi->as<float>();

ColVec<2, float> free_response(const ColVec<2, float>& x) {
    return kPhi * x;
}
```

## Types

| Type | What it does |
| --- | --- |
| `Matrix` | Holds a fixed-size matrix on the stack, with its arithmetic, in constant expressions or at run time. |
| `ColVec` | Holds a column of N entries on the stack: an N×1 Matrix indexed by one subscript. |
| `RowVec` | Holds a row of N entries on the stack: a 1×N Matrix indexed by one subscript. |

## Blocks

| Block | What it does |
| --- | --- |
| Assembling matrices | Assembles matrices from entries and blocks, the sizes deduced: diag, blkdiag, hcat, and vcat. |
| Views and blocks | Reads and writes a block, a row, or a column of a matrix in place, without a copy. Views a matrix as its transpose, its diagonal, or a triangle, without a copy. |
| Factorizations and linear solves | Solves the linear system AX = B: `mat::solve` picks Cholesky or LU, and the Cholesky, LDLᵀ, LU, and triangular solves can be called by name. Factors a matrix: Cholesky, LDLᵀ with rook pivoting, LU with partial pivoting, and thin and full QR by Householder reflections. |
| Eigenvalues and singular values | Computes the eigenvalues and the Schur vectors of a real square matrix, and the eigenvalues and eigenvectors of a symmetric one. Computes the generalized eigenvalues of a real square pencil A − λB by the QZ algorithm. Computes the singular value decomposition by one-sided Jacobi, and from it the rank, the pseudoinverse, and an orthonormal null space. |
| Matrix functions | Computes the matrix exponential, square root, and logarithm, the matrix trig functions, norms, the determinant, and the rank. |
| Riccati and Lyapunov equations | Solves the discrete and continuous algebraic Riccati equations, `damp::dare` and `damp::care`, for their stabilizing solutions. Solves the continuous and discrete Lyapunov equations, `damp::lyap` and `damp::dlyap`, for X or for its Cholesky factor. |
| Sparse and constant matrices | Holds a matrix whose zeros and ones are known at compile time, so a product with it skips them. Holds a matrix known at compile time, whose product with a vector has no term for a 0 and no multiply for a 1. |
