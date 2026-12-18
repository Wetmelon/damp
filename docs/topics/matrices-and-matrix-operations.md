A design builds its matrices once, at compile time and in double; a tick multiplies by them each period, in float on most targets. The same `Matrix` serves both: `constexpr Matrix A{{0.0, 1.0}, {-2.0, -3.0}};` in a design, `const auto y = C * x;` in a tick, and `.as<float>()` between the two. Float and double do not mix in one operator.

The pages run in the order you meet them: `Matrix`, `ColVec`, and `RowVec`; assembling weights and augmented plants with `diag`, `blkdiag`, `hcat`, and `vcat`; reading and writing parts of a matrix in place; solving linear systems; eigenvalues and the SVD; matrix functions such as `expm`; and the Riccati and Lyapunov equations under the LQ designs. Sparse and constant matrices come last: a Jacobian whose zeros are known, as an ESKF's.

All of it runs in a `constexpr` design. The products, factorizations, and solves have a fixed cost and run on a tick too; the eigenvalue, SVD, and Riccati solvers iterate, and belong in a design.
