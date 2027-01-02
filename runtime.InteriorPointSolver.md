# InteriorPointSolver

Solves a tick's QP by an interior-point method, in about as many steps however many limits bind.

Header <damp/design/qp.hpp>, Category Model predictive control

## Description

A solver policy of `MPC` and `MHE`, named without a size:

```cpp
MPC law{res, InteriorPointSolver{}};
```

Each call runs `design::solve_qp_interior_point`,

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
$$

Pick it in place of the default, `WarmStartActiveSetSolver`, when many limits bind at once, or when a tick that runs out of iterations must still come close to feasible. It keeps nothing between ticks, because an interior-point method gains little from the last solution.

A tick takes at most 50 Newton steps, or the design's iteration budget (`QPIterations`) where that is less. Each step factors a matrix of the size of H. The answer is to √ε of the scalar type, not exact.

## Object functions

- `operator()(H, f, A, b, max_iterations);`: Solves the QP of H, f, A, and b in at most 50 Newton steps, and returns its `QPResult`.

```cpp
template<size_t NV, size_t NI, typename T>
constexpr QPResult<NV, NI, T> operator()(const Matrix<NV, NV, T>& H,
                                         const ColVec<NV, T>& f,
                                         const Matrix<NI, NV, T>& A,
                                         const ColVec<NI, T>& b,
                                         size_t max_iterations) const;
```

## See also

- `design::solve_qp_interior_point()`, `WarmStartActiveSetSolver`, `ADMMSolver`
