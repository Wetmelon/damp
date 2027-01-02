# design::explicit_mpc

Solves an MPC ahead of time over a range of states and references, so that each tick looks up its gains in place of solving a QP.

Header <damp/controllers/explicit_mpc.hpp>, Category Model predictive control

## Overview

The range is over the QP's parameter, $\theta = [x;\; u_\mathrm{prev};\; d;\; y_\mathrm{ref}]$: the state, the input held from the last tick, the disturbance channels, and the reference. On each polyhedral region of $\theta$ the optimal set of active limits is fixed, and the first move is affine in $\theta$ there. The law then finds the region and applies its map: no iterations, and a worst-case time set by the region, facet, and hyperplane counts. This suits a fast loop with a small problem, and a certification that wants no iterative solver on the target.

## Example

```cpp
constexpr double kTs = 0.01; // [s]
const auto res = design::mpc<10, 2>(plant, kTs, MPCCost{.Qy = 1.0, .Rdu = 0.1}, ActuatorLimits{.lower = -1.0, .upper = 1.0}, TrackedOutputs{});
const auto ex = design::explicit_mpc<32, 12>(res, ExplicitRange{
    .state = Bounds{.lower = ColVec{-2.0, -2.0}, .upper = ColVec{2.0, 2.0}},
    .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
    .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
});

MPC law{ex};
const double u = law.step(r, x); // a lookup, the same command as the online MPC's
```

## Description

- `design::explicit_mpc<NR_max, NF_max>(result, range);`: Solves an MPC ahead of time over a range of states and references, so that each tick looks up its gains in place of solving a QP.

```cpp
template<size_t NR_max, size_t NF_max, typename Art, typename Observer, typename Target, typename Range>
constexpr auto design::explicit_mpc(const MPCResult<Art, Observer, Target>& result,
                                    const Range& range);
```

The law runs on the design's limits: `set_limits` refuses a change of the u, Δu, output, state, and coupled limits. It takes a reference held over the horizon and Ru toward the target's input: a `Preview`, a `MeasuredPreview`, and a planned trajectory do not compile on it, and `set_input_target` refuses. A region is a fixed set of active limits, so the regions grow in number with θ's size, the control horizon, and the limits: practical for θ of about 6 to 8 entries, a control horizon of 1 to 3, and a few limits. A `HoldSteps` on the design spreads those few moves over a long horizon.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NR_max` | template argument, `size_t` | The regions the law has room for. |
| `NF_max` | template argument, `size_t` | The facets per region the law has room for. |
| `result` | `MPCResult<Art, Observer, Target>` | The MPC design (`design::mpc`'s result) it solves, on a held reference. |
| `range` | `ExplicitRange` | The range of θ to cover (`ExplicitRange`), sized on the design. |

## Output arguments

The design and its law (`ExplicitMPCResult`).

- `ExplicitMPCResult`: Holds an explicit MPC: the online design it solves and the piecewise-affine law that replaces its QP, with the status.

`MPC law{res}` runs it, and so does `Law<kRes, T>`. The law is the online MPC's (the filter, the target, `track`, `back_calculate`, and the clamp), with the table in place of the QP solver.

| Member | Meaning |
| --- | --- |
| `mpc` | The online design it solves (`design::mpc`'s result). |
| `regions` | The regions of θ and each one's first move (`PiecewiseAffineLaw`). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or why the regions were not found. |

#### Functions

- `as<U>();`: The design in another scalar.

```cpp
template<typename U>
constexpr as_t<U> as() const;
```

The result runs as `MPC`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | An end of the range is not finite, or a lower end is not below its upper one. |
| `not_converged` | The regions overflow `NR_max`, a region's facets overflow `NF_max`, the QP at the range's centre is infeasible, or a crossing of a facet found no region it could prove (a gap). Raise both rooms first: soft `OutputLimits` on 2 states, 1 input, and a reference take up to about 60 regions at a control horizon of 1, 105 at 2, and 230 at 3, of up to 26 facets each. |
| `singular` | The QP's Hessian does not factor. |

## Algorithm

Region exploration on the QP in the runtime's own form, its gradient and bounds affine in θ. From the range's centre, the QP's active set there gives the first region, its facets the multipliers' signs and the inactive limits. Each facet inside the range is crossed at the centre of its largest ball, and the QP a step past it gives the neighbour's active set; a degenerate crossing is retried at ten and a hundred times the step. Each region keeps the facets that hold a ball, found by small LPs (a dense simplex, each facet's started from its region's, and each answer proved on its data), and the first move and the slack as maps of θ. Every facet inside the range is crossed into a region or out of the QP's feasible set, the certificate that the regions cover the range. Where the limits active on a facet are dependent, several regions may lie past it: the part of the facet past the one found is crossed in turn, until regions lie past all of it, but for pieces thinner than 2.4e-7 of the range's half-width, in double. The facets' hyperplanes are then held once each, those of two regions that meet merged where they agree to far below the thinnest region kept. Run it in double and convert the result (`res.as<float>()`): the facets are scaled to the range, and the regions' tolerance to the scalar.

## Compare with MATLAB®

Compare with MATLAB®'s `generateExplicitMPC(mpcobj, range)`.

## References

- "An algorithm for multi-parametric quadratic programming and explicit MPC solutions" (Tøndel, Johansen & Bemporad, 2003), Automatica 39(3)
- "The explicit linear quadratic regulator for constrained systems" (Bemporad, Morari, Dua & Pistikopoulos, 2002), Automatica 38(1)

## Examples

current_loop

Current loop at 20 kHz: an explicit MPC, the online MPC's QP solved offline into a lookup
