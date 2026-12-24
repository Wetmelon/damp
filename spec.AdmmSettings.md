# AdmmSettings

Sets the penalty, the tolerances, and the relaxation of an ADMM solve.

Header <damp/controllers/qp_solvers.hpp>, Category QP solver settings

## Description

`design::solve_qp_admm` and `AdmmSolver` take it. The defaults follow OSQP's, with tighter tolerances: `eps_abs` and `eps_rel` are √ε of the scalar type, 1.5e-8 in `double` and 3.4e-4 in `float`, which iterates in that type can reach. Loosen them, to 1e-4 for example, for a cheaper solve.

An `AdmmSolver` needs its settings in the scalar of its law: `AdmmSolver{AdmmSettings<float>{.rho = 0.5F}}` for a `float` one. A setting that is NaN or ±Inf refuses every solve (`QPStatus::NonFinite`), and so does one out of its range below (`QPStatus::Refused`).

## Fields

```cpp
AdmmSettings{.rho = …, .sigma = …, .alpha = …, .eps_abs = …, .eps_rel = …, .eps_infeasible = …, .adapt_every = …, .adapt_rho = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.rho` | `T` | Penalty ρ on the constraints, > 0 (default 0.1). The solve adapts it from here, unless `adapt_rho` is false. |
| `.sigma` | `T` | Regularization σ added to H, > 0 (default 1e-6). |
| `.alpha` | `T` | Over-relaxation α, above 0 and below 2 (default 1.6). |
| `.eps_abs` | `T` | Absolute tolerance on both residuals, ≥ 0 (default √ε). |
| `.eps_rel` | `T` | Tolerance on both residuals relative to the size of their terms, ≥ 0 (default √ε). |
| `.eps_infeasible` | `T` | Tolerance of the certificates that a problem is infeasible or unbounded, relative to the size of their terms, ≥ 0 (default √ε). |
| `.adapt_every` | `size_t` | Iterations between updates of ρ, ≥ 1 (default 25). |
| `.adapt_rho` | `bool` | Whether the solve adapts ρ every `adapt_every` iterations; false keeps rho as given (default true). |

## Designs

- `design::solve_qp_admm` its `settings` argument
