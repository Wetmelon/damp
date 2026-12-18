# ActiveSetSolver

Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks.

Header <damp/controllers/qp_solvers.hpp>, Category QP solvers and safety filters

## Description

A solver policy of `MPC` and `MHE`, named without a size:

```cpp
MPC law{res, ActiveSetSolver{}};
```

Each call runs `design::solve_qp`,

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
$$

It factors H and starts from the unconstrained minimum. The default, `WarmStartActiveSetSolver`, gives the same answer with less work per tick. Pick this one when a tick must keep nothing from the one before it, for example to check the default against it. It does not save RAM in a law: the law then holds both sides of every limit as rows of their own, which the default does not need.

A solver of your own has the same call, `solver(H, f, A, b, max_iterations)`, and returns a `design::QPResult`. Its rows $A x \le b$ are the law's limits, the upper side of each one and then the lower side of each one. The law forms `A` once, when it is built. A solver that keeps state sized on the QP puts the class that holds it in a member template `On<NV, NI, T>`, as `AdmmSolver` does. The law sizes it, and its `qp_solver()` gives access to it.

## Object functions

- `operator()(H, f, A, b, max_iterations);`: Solves the QP of H, f, A, and b, and returns its `design::QPResult`.

```cpp
template<size_t NV, size_t NI, typename T>
constexpr design::QPResult<NV, NI, T> operator()(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>& f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>& b,
    size_t max_iterations) const;
```

## See also

- `design::solve_qp()`, `WarmStartActiveSetSolver`, `AdmmSolver`, `InteriorPointSolver`
