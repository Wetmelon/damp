# PathSpeeds

Sets the tool's speed along the path at each end of a `design::topp` move, at rest where left out.

Header <damp/trajectory/topp.hpp>, Kind design::kind::PathSpeeds, Category Trajectories

## Fields

```cpp
design::PathSpeeds{.start = …, .end = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.start` | `T` | Speed at the path's start [LU/s], ≥ 0. |
| `.end` | `T` | Speed at the path's end [LU/s], ≥ 0. |

## Designs

- `design::topp`
