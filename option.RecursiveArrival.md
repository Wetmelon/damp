# RecursiveArrival

Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹.

Header <damp/estimation/mhe_types.hpp>, Kind design::kind::ArrivalCost, Category Kalman filters and observers

## Description

Without this option the arrival weight is P∞⁻¹, the inverse of the steady-state Kalman covariance, and the QP's Hessian and its factor are constant. With it the runtime carries the arrival covariance P as a lower-triangular factor S, P = S Sᵀ. P starts from the design's P∞, or from the P₀ of an `InitialCovariance` beside it or of `MHE::reset(x0, P0)`, and takes one Kalman step each time a sample leaves the window:

$$
P^+ = P - P C^\top (C P C^\top + R)^{-1} C P, \qquad P \leftarrow A P^+ A^\top + Q .
$$

The measurement update is Carlson's, on S, with the departing reading y₀. The time update is a Householder triangularization of [A S, Q½], with the departing input u₀. The arrival mean moves by the same gain, and the new weight is (S Sᵀ)⁻¹.

The weight enters one block of the window Hessian's factor, n × n for the n states the window estimates at each sample. A tick factors that one block, whatever the window's length, in about n³ multiply-adds: a triangularization of the weight's factor beside the readings', so that no sum of the two is formed and states close to dependent keep their digits in `float`. It spends 2·n³ more on the covariance step. A steady-state weight costs neither. Every loop is bounded by the template sizes.

On a linear model this is the Riccati recursion of the Kalman filter. It reads no data and converges to P∞ from any P₀. Started at P∞, it gives the steady-state estimator, to rounding. The option is for the time before it has converged:

- From an `InitialCovariance` at start-up, or after `reset(x0, P0)` where an event moved the state by an unknown amount, with the uncertainty of the guess, the readings outweigh the guess at once. P∞⁻¹ would hold the guess as if it were known to P∞.

- After a reading it refuses (not finite), the covariance grows by the time update alone, and the weight loosens with it.

A step the covariance cannot take is refused, and `MHE::last_arrival_status()` reports it:

- A departing reading that is not finite, or that the update refuses: the prediction stands.

- A departing input that is not finite: the arrival stays as it was.

- A weight that is not finite, or so far below what the readings say that their rounding would pass for an estimate (below ε of it, for a mix of states that they leave open): the previous weight stays.

The default solver keeps its warm start through a change of the weight. Any other solver policy is reset and factors the whole Hessian on its next call.

Example: `design::mhe<8>(tank, noise, design::RecursiveArrival{})`.

## Spelling

```cpp
design::RecursiveArrival{}
```

## Designs

- `design::mhe`

## References

- "Constrained State Estimation for Nonlinear Discrete-Time Systems: Stability and Moving Horizon Approximations" (Rao, Rawlings & Mayne, 2003), IEEE TAC 48(2): the arrival cost and its approximation by the filter's covariance update
- "Model Predictive Control: Theory, Computation, and Design" (Rawlings, Mayne & Diehl, 2017), §4.3: the prior weighting of moving horizon estimation and its filtering update
- "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
