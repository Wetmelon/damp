# QP solvers and safety filters

Quadratic programs, continuous and mixed-integer, and the projection of a command onto constraints.

## Designs

| Design | What it does |
| --- | --- |
| `solve_qp` | Solves a small, dense quadratic program exactly, to the rounding of its scalar type. |
| `solve_qp_admm` | Solves a convex quadratic program to a set tolerance, also where its Hessian is only positive semidefinite. |
| `solve_qp_interior_point` | Solves a quadratic program in about the same number of steps however many constraints bind, typically 10 to 30. |
| `solve_miqp` | Solves a quadratic program in which the variables you mark must be integers. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `ActionGovernor` | Projects a controller's command onto linear limits, and holds the last safe command when it cannot. |
| `WarmStartActiveSetSolver` | Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and `MHE`. |
| `ActiveSetSolver` | Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks. |
| `AdmmSolver` | Solves a tick's QP by ADMM to a set tolerance, starting from the last tick's solution. |
| `InteriorPointSolver` | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind. |

## More functions

| Function | What it does |
| --- | --- |
| `project_affine` | Finds the command nearest a desired one that meets a set of linear inequalities, for example limits that couple several actuators or the row of a control barrier function. |
| `cbf_relative_degree_1` | Builds the inequality on the command that keeps a system in its safe set, from a control barrier function of relative degree one. |
| `unbounded_bound` | Returns the sentinel to write in a bound vector where a row has no limit: the largest finite value of `T`. |

## Specs

| Spec | What it does |
| --- | --- |
| `AdmmSettings` | Sets the penalty, the tolerances, and the relaxation of an ADMM solve. |

These are the ones only this topic's designs take. The rest are under options and specs.
