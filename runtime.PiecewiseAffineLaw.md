# PiecewiseAffineLaw

Runs an explicit MPC: finds the region that the state and the reference are in, and applies that region's gains, u = F·θ + g.

Header <damp/controllers/explicit_mpc.hpp>, Category Model predictive control

## Description

The regions are polyhedra P·θ ≤ q, each facet a side of a hyperplane whose row is of unit length in the units of the range, and each region holds its own map. Two regions that meet share a hyperplane, each on its own side, so the table holds each hyperplane once and a region's facets as indices. `design::explicit_mpc` computes them for an MPC, whose law runs this table in place of its QP solver: `MPC law{res}` on an `ExplicitMPCResult`.

```cpp
const auto answer = table.evaluate(theta); // answer.value, answer.status
```

## Object functions

- `evaluate(theta);`: Evaluates the law at `theta`: the map of the region it lies in, or of the nearest one.

```cpp
constexpr PiecewiseAffineResult<NL, T> evaluate(const ColVec<NTH, T>& theta) const;
```

- `as<U>();`: The same law in the scalar `U`.

```cpp
template<typename U>
constexpr as_t<U> as() const;
```

- `fitted(other);`: Returns the law `other` in this one's room: its regions, their facets, and its hyperplanes, as a `constexpr` design's Law keeps them, sized on the design's own counts. One that does not fit holds no region, and evaluate refuses every θ.

```cpp
template<size_t NR2, size_t NF2, size_t NP2>
static constexpr PiecewiseAffineLaw fitted(const PiecewiseAffineLaw<NTH, NL, NR2, NF2, T, NP2>& other);
```

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `planes` | `Matrix<NP_max, NTH + 1, T>` | The regions' distinct hyperplanes [p, −q]: p·θ − q = 0 on each. |
| `maps` | `damp::array<Matrix<NL, NTH + 1, T>, NR_max>` | Each region's map [F, g]: F·θ + g. |
| `range` | `Bounds<NTH, T>` | The range of θ the regions cover. |
| `tolerance` | `T` | The facet violation still read as inside, for rounding. |
| `regions` | `size_t` | Regions used. |
| `plane_count` | `size_t` | Hyperplanes used, the first rows of planes. |
| `facets` | `damp::array<damp::array<Facet, NF_max>, NR_max>` | Each region's facets, each a side of a hyperplane. |
| `facet_count` | `damp::array<Count, NR_max>` | Each region's facets used, the first of its facets. |

## Returned types

### `PiecewiseAffineResult`

Holds what `PiecewiseAffineLaw::evaluate` returns: the law's value, the region it came from, and whether a region holds the parameter.

| Field | Type | Meaning |
| --- | --- | --- |
| `value` | `ColVec<NL, T>` | F·θ + g of the region. |
| `region` | `size_t` | The region's index. |
| `status` | `QPStatus` | Success inside a region, `OutsideRange` or `BetweenRegions` for the nearest one, `NonFinite` for a θ that is not finite. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NTH` | The parameter's entries. |
| `NL` | The map's outputs. |
| `NR_max` | The regions it has room for. |
| `NF_max` | The facets per region it has room for. |
| `T` | Scalar type. |
| `NP_max` | The hyperplanes it has room for: by default one for each facet, which every table fits. |

## Algorithm

Each hyperplane's value at θ is formed once, `plane_count` dot products of NTH + 1 terms. Then every region is checked, each of its own facets a lookup of its hyperplane's value, on its side: the largest violation of its facets is its distance outside it, and the region of the least is taken. The time is the same for every θ: the dot products, the table's facets in all, Σ `facet_count`, lookups, then one map of NL × (NTH + 1). Outside every region (past the range, or in a gap rounding leaves between two regions, wider than `tolerance`) it is the nearest region by that distance, and the status says which. The values take 2·NP_max scalars of stack, so `::Dense`, sized on its room, takes more than `Law<kRes, T>`, sized on the design's own hyperplanes.

`Law<kRes, T>` of a `constexpr` design holds its table as a constant of the type, in flash, sized on the design's own region, facet, and hyperplane counts; `::Tunable` holds that table as a member, and `::Dense` this one, with its room.

## References

- "Evaluation of piecewise affine control via binary search tree" (Tøndel, Johansen & Bemporad, 2003), Automatica 39(5): a search tree, faster inside a region and slower at worst, since a θ outside every region still takes the scan
