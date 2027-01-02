# AllocationCost

Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes.

Header <damp/controllers/control_allocation.hpp>, Kind design::kind::AllocationCost, Category Overactuated systems

## Description

`AllocationCost{.Qy = diag(1.0, 1.0, 20.0)}` keeps the third axis before the other two: where the actuators cannot give all that is asked, its error counts 20 times as much. `.Ru` shares the work where more than one command gives the same force: an actuator with 4 times the weight takes about a quarter of what it would.

Each is a symmetric, positive definite `Matrix`, or a number for one axis or one actuator. Only the ratios within `.Qy` and within `.Ru` matter, not their sizes, and ratios up to about 100 are meant.

Left out, neither depends on the units: an axis is weighted by its reach, the largest force that all the actuators together give it, and the actuators so that two which push the same way work at the same share of their ranges.

## Fields

```cpp
design::AllocationCost{.Qy = …, .Ru = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Qy` | `TQy` | Weight on the force that is missing, NW × NW, a row per axis (default: 1 over the square of the axis's reach). |
| `.Ru` | `TRu` | Weight on the commands, NU × NU, a row per actuator (default: what the actuator adds to the axes' reach, over the square of half its range). |

## Designs

- `design::control_allocation`
