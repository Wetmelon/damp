# WarmStartActiveSetSolver

Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and `MHE`.

Header <damp/controllers/qp_solvers.hpp>, Category QP solvers and safety filters

## Description

`MPC law{res}` and `MHE estimator{res}` run on this solver without naming it, and `Law<kRes, T>` always does. It solves the QP of `design::solve_qp` exactly,

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
$$

It keeps between ticks what the next solve can use. Its answer does not depend on the last tick: a poor starting set costs iterations, never correctness.

Name another solver when you build the law, as in `MPC law{res, AdmmSolver{}}`:

| Solver | Pick it when |
| --- | --- |
| `WarmStartActiveSetSolver` | by default |
| `ActiveSetSolver` | a tick must keep nothing from the one before it, for example to check the default |
| `AdmmSolver` | every iteration must cost the same, and an answer to a set tolerance is accurate enough |
| `InteriorPointSolver` | many limits bind at once, or a tick that runs out of iterations must still come close to feasible |

With any of the others the law also holds both sides of every limit as rows of their own.

`WarmStartActiveSetSolver::On<NV, NI, T>` is the solver itself, for a QP of `NV` variables and `NI` rows. Hold one to solve a QP of your own on each tick (its members are under Object functions):

```cpp
WarmStartActiveSetSolver::On<2, 3> solver; // 2 variables, 3 rows; keep it between ticks

const auto answer = solver(H, f, A, b, 50); // each tick: f and b change, H and A do not
```

H and A must stay the same from call to call, as they do in an `MPC`. Call `reset()` when they change. One solver takes one form of rows, the one it was first given.

## Object functions

| Member | What it is |
| --- | --- |
| `solver(H, f, A, b, max_iterations)` | Solves on rows `A x ≤ b`, and returns a `design::QPResult` with a multiplier per row. |
| `solve_active_set(H, f, rows, b, max_iterations)` | Solves on two-sided rows, `l ≤ aᵀx ≤ u` (`design::TwoSidedRows` and a `Bounds`), and returns the active sides and their multipliers (`design::ActiveSetResult`). |
| `prepare(H, rows)` | Factors H and reads the rows before the first solve; false when H does not factor. |
| `reset()` | Forgets the last active set, the factor, and the rows; call it when H or A changes. |

## Algorithm

The dual method of Goldfarb and Idnani, as `design::solve_qp` runs it, with three savings between calls:

- The Cholesky factor of H is computed once and kept, with the reciprocals of its diagonal. A tick has no $O(N_V^3)$ factorization, and its triangular solves have no divisions.

- The 1-norm of each row, and whether A is finite, are found once.

- The last active set is tried first. While one of its constraints is violated, the next one is picked among them at a cost of $O(N_V)$ each, in place of a scan of all $N_I N_V$ entries, and fewer wrong constraints join and leave again.

It keeps one NV × NV factor, the reciprocals of its diagonal, a weight per row, and the last active set. On two-sided rows the scan forms each product $a^\top x$ once for both sides. An `MHE` runs the same method on the factor of its window's blocks, which it holds in place of a dense one.

## References

- "A numerically stable dual method for solving strictly convex quadratic programs" (Goldfarb & Idnani, 1983), Mathematical Programming 27, https://doi.org/10.1007/BF02591962

## See also

- `design::solve_qp()`, `ActiveSetSolver`, `AdmmSolver`, `InteriorPointSolver`
