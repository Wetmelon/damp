# ActiveSetSolver

Solves an MPC's or an MHE's QP by the active-set method, from a cold start on every tick.

Header <damp/design/qp.hpp>, Category Model predictive control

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

A solver of your own has the same call, `solver(H, f, A, b, max_iterations)`, and returns a `QPResult`: the Solver section of `MPC` says how the law calls it.

## Object functions

- `operator()(H, f, A, b, max_iterations);`: Solves the QP of H, f, A, and b, and returns its `QPResult`.

```cpp
template<size_t NV, size_t NI, typename T>
constexpr QPResult<NV, NI, T> operator()(const Matrix<NV, NV, T>& H,
                                         const ColVec<NV, T>& f,
                                         const Matrix<NI, NV, T>& A,
                                         const ColVec<NI, T>& b,
                                         size_t max_iterations) const;
```

## See also

- `design::solve_qp()`, `WarmStartActiveSetSolver`, `ADMMSolver`, `InteriorPointSolver`
