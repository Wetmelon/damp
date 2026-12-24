# DemandLimits

Nests several caps on what an LQ gain's terms ask of one state: each clamps the share of its own terms, and the clamped share feeds the cap around it.

Header <damp/toolbox/bounds.hpp>, Kind design::kind::DemandLimit, Category Limits

## Description

Give the caps as `DemandLimits`, each on the same `state`, in any order:

```cpp
DemandLimits{DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26},
             DemandLimit{.state = 2, .outer = {4}, .lower = -0.14, .upper = 0.14}}
```

lets the position, the speed, and the integrator ask for a lean of at most 0.26 together, and the integrator alone at most 0.14 of it. It takes the place of the single `DemandLimit` among a design's options, which stay at most one of each kind: the caps are one limit on one state, read together.

Any two caps' `outer` lists are nested: one inside the other, or none of their terms in common. The law clamps the smallest first, and each clamped share counts in the sum of the cap around it in place of its terms. For the example, with $k_s$ the gain on the lean,

$$
z_c = \operatorname{sat}_{0.26}\!\left(\frac{-(K_p z_p + K_v z_v)}{k_s} + \operatorname{sat}_{0.14}\!\left(\frac{-K_\xi \xi}{k_s}\right)\right),
$$

Teel's nested saturations, read out of one finished gain. A cap that binds is a clamp as any other: the integrators hold against it, so the integral here stops where it would ask for more than its share. Each cap's ends are values of $x_s$, absolute about an operating point, as a single `DemandLimit`'s are, and the law holds them less the point's value.

The design refuses, with `DesignStatus::invalid_parameter`, caps on two states (a chain of cascades is a larger question), two lists that share some terms without one holding the other, and anything it refuses on a single `DemandLimit`. `StateFeedbackLimits::demand` holds the caps innermost first (by the length of their lists; the order of two of a length is the order given), and `set_limits()` replaces them whole, `l.demand = design::DemandLimits{...}` with as many caps. One cap is the `DemandLimit` itself: the same law, of the same type.

## Fields

```cpp
design::DemandLimits{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.caps` | `Cap[K]` | The caps, in the order given, each a `DemandLimit`'s state, outer list, and ends. |

## Designs

- `design::state_feedback`

## References

- "Global stabilization and restricted tracking for multiple integrators with bounded controls" (Teel, 1992), Systems & Control Letters 18(3): nested saturations
