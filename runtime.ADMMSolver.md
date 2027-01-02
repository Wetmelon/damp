# ADMMSolver

Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from the last tick's solution.

Header <damp/design/qp.hpp>, Category Model predictive control

## Description

A solver policy of `MPC` and `MHE`, named without a size. The settings are in the law's scalar, and left out they are the defaults of `ADMMSpec` in it.

```cpp
MPC law{res, ADMMSolver{}};
MHE estimator{res.as<float>(), ADMMSolver{ADMMSpec<float>{.rho = 0.5F}}};
```

It solves the QP of `design::solve_qp`,

$$
\min_x\; \tfrac{1}{2} x^\top H x + f^\top x \quad \text{s.t.} \quad A x \le b.
$$

Pick it when every iteration must cost the same and an answer to a set tolerance is accurate enough. The default, `WarmStartActiveSetSolver`, is exact, and an iteration of it changes one constraint. ADMM also takes an H that is only positive semidefinite.

The design's own iteration budget is sized for the default solver. ADMM may need more: give the design a `QPIterations`, or loosen `eps_abs` and `eps_rel`. It starts each tick from the last solution, so a problem that changes little between ticks takes fewer iterations.

`ADMMSolver<>::On<NV, NI, T>` is the solver itself, for a QP of `NV` variables and `NI` rows. Hold one to solve a QP of your own on each tick. H and A must stay the same from call to call, as they do in an `MPC`. Call `reset()` when they change. Its members are under Object functions.

## Construction

- `ADMMSolver(s);`: Takes its settings from `s`, in the scalar of the law it runs in.

```cpp
constexpr ADMMSolver(const ADMMSpec<S>& s);
```

## Object functions

| Member | What it is |
| --- | --- |
| `solver(H, f, A, b, max_iterations)` | Solves on rows `A x ≤ b`, and returns a `QPResult` with a multiplier per row. |
| `reset()` | Forgets the last solution, the penalties it adapted, and the factor; call it when H or A changes. |

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `settings` | `ADMMSpec<S>` | Penalty, tolerances, and relaxation. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `S` | Scalar type of the settings, deduced from them; `void` for the defaults. |

## Algorithm

The operator splitting of OSQP, with a penalty $\rho_i$ of its own on each row. The factor of $K = H + \sigma I + A^\top \mathrm{diag}(\rho_i) A$ is kept, and an iteration is a pair of triangular solves and a projection onto the bounds. It stops when the residuals $Ax - z$ and $Hx + f + A^\top y$ are within `eps_abs` plus `eps_rel` times the size of their terms.

A row's penalty is $\rho_i = \rho E_i^2$, and $w$ times that on a binding row. $E$ is the rows' part of Ruiz's equilibration of the matrix with the blocks H, $A^\top$, and A (OSQP, §5.1), ten passes where K is first factored. The scaled iteration, written in the QP's own variables, is the plain one with these penalties, so nothing else is scaled: not f or b on a tick, and not the residuals or the solution. The scaling of the variables would change only $\sigma$, and is dropped.

The best ρ depends on the sizes of H, A, and b, over six decades between an MPC and an MHE, and a wrong one does not converge. So every `adapt_every` iterations ρ moves to balance the residuals (OSQP, §5.2),

$$
\rho \leftarrow \rho \sqrt{\frac{\|Ax - z\|_\infty / \max(\|Ax\|_\infty, \|z\|_\infty)}
                           {\|Hx + f + A^\top y\|_\infty / s_d}},
$$

with $s_d$ the largest sum of the sizes of the terms of $Hx + f + A^\top y$ in one row. It moves only where that changes it fivefold or more, and K is then factored again.

One ρ, and any scaling of the rows, still leaves a soft limit slow: its row holds a slack with a weight of 10⁵ in H beside moves with one of 10. A row that binds converges in fewer iterations the larger its penalty, and one that does not the smaller (OSQP, §5.2). So at the same iterations the rows with a multiplier are weighted $w = 100$, and tenfold more each time they are the same rows as the last, up to 10⁴. After four changes in one solve the next ones come further and further apart, since the iteration converges only on penalties that settle.

The penalties persist across calls as the iterates do, so a law settles on its own in its first ticks, and factors again mostly where its binding rows change.

Infeasibility is detected from the differences of successive iterates, $\delta y^k = y^k - y^{k-1}$ and $\delta x^k = x^k - x^{k-1}$, which converge on every convex QP; a nonzero limit is a certificate. With $\hat y = \Pi(\delta y)$, which is $\delta y$ with its negative entries and the rows without a bound zeroed, each iteration that fails the convergence test checks

$$
\text{primal: } \|A^\top \hat y\|_\infty \le \epsilon \textstyle\sum_i \|a_i\|_\infty \hat y_i,
   \quad b^\top \hat y < -\epsilon \textstyle\sum_i |b_i| \hat y_i ,
$$

$$
\text{dual: } \|H\delta x\|_\infty \le \epsilon \textstyle\sum_j \|h_j\|_\infty |\delta x_j|,
   \quad a_i^\top \delta x \le \epsilon \|a_i\|_\infty \|\delta x\|_\infty,
   \quad f^\top \delta x < -\epsilon \textstyle\sum_j |f_j \delta x_j| ,
$$

the middle dual test on bounded rows only, with $\epsilon$ the setting `eps_infeasible`. The primal test runs first. Where it holds, no `x` meets the constraints, and the status is `Infeasible`. Where the dual one holds, the cost decreases without bound along a direction in which H is singular, and the status is `Unbounded`. Scaling a row $(a_i, b_i)$ or the whole problem does not change either test for given iterates. The variables are assumed to be of comparable size, as an `MPC` scales its moves. A certificate also clears the iterates and puts the penalties back where they start, since both diverge on such a problem, so the next call factors again. So does a solve that runs out of iterations with multipliers whose rounding alone is above the tolerance, as the two sides of an equality can build up in `float`.

Worst-case time: an iteration costs about $4 N_I N_V + 2 N_V^2$ multiply-adds. The certificates add at most half as much, behind a test that usually skips them. New penalties cost one more factorization, about $N_I N_V^2 + N_V^3/3$, at most once every `adapt_every` iterations. So budget 1.5 times the cost of an iteration for each of the `max_iterations`, and a factorization for every `adapt_every` of them.

## References

- "OSQP: an operator splitting solver for quadratic programs" (Stellato et al., 2020), Mathematical Programming Computation 12, https://doi.org/10.1007/s12532-020-00179-2
- "Infeasibility detection in the alternating direction method of multipliers for convex optimization" (Banjac, Goulart, Stellato & Boyd, 2019), §3.2 Prop. 3.1 (certificates), §5.1 Thm. 5.1 (limits of δx, δy), §5.2 (termination criteria, Remark 5.3 projection), JOTA 183(2), https://doi.org/10.1007/s10957-019-01575-y

## See also

- `design::solve_qp_admm()`, `ADMMSpec`, `WarmStartActiveSetSolver`
