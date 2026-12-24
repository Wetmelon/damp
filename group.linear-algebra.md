# Linear algebra

The matrices every design and tick runs on, the linear algebra a design calls, and the scalar math and rotations a tick calls.

Every matrix in Damp has its size in its type: `Matrix<R, C, T>`, `ColVec<N, T>`, and `RowVec<N, T>`, on the stack, with no heap. A literal gives every entry and deduces the size and the scalar, `Matrix{{1.0, 2.0}, {3.0, 4.0}}`, and the same code runs in a `constexpr` design and in a tick on the target.

Parts of a matrix are views: `block`, `row`, `col`, `diagonal`, and `t()` read and write in place, with no copy. `diag`, `blkdiag`, `hcat`, `vcat`, and `kron` assemble weights and augmented plants with their sizes deduced, and `hadamard` multiplies two matrices entry by entry.

Solve, don't invert: `mat::solve(A, b)` factors A the way it suits (Cholesky where it is symmetric positive definite) and returns an empty optional where the system is singular. The eigenvalues, the SVD, `expm`, and the Riccati and Lyapunov solvers are what the designs call; call them yourself for analysis. Each solver returns a result or an optional that says whether it succeeded.

Scalar math (`damp::sin`, `damp::sqrt`, and the rest) runs at compile time and at run time, where it goes through the math backend your profile picks (Configuration). An angle that grows without bound goes in turns, `TurnPhase` and `MultiTurn`; an attitude in `Quaternion` or `DCM`.

- Matrices and matrix operations: Fixed-size matrices and vectors, linear solves and the factorizations under them, eigenvalues and singular values, matrix functions, the Riccati and Lyapunov equations, and sparse and constant matrices. The ODE solvers of a simulation are under Analysis and simulation. (3 types, 7 pages of blocks)

- Scalar math and rotations: Scalar math in designs and ticks, complex numbers, angles in turns, 3D rotations, and the three-phase transforms. (3 pages of blocks)

## Matrices and matrix operations

Fixed-size matrices and vectors, linear solves and the factorizations under them, eigenvalues and singular values, matrix functions, the Riccati and Lyapunov equations, and sparse and constant matrices. The ODE solvers of a simulation are under Analysis and simulation.

Its example and every page of Matrices and matrix operations are on its topic page.

## Scalar math and rotations

Scalar math in designs and ticks, complex numbers, angles in turns, 3D rotations, and the three-phase transforms.

Its example and every page of Scalar math and rotations are on its topic page.
