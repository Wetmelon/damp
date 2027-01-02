# Holds

Says in a controller's C++ type which optional features it has, for the rare place where you write the type out yourself.

Header <damp/holds.hpp>, Category Laws and limits

## Overview

Most code never needs this: `Law<kRes, float>` and `PIDController law{res}` get the type from the design.

In a few places C++ needs the type written out, such as the return type of a function. There the type has to say which optional features the design uses, because a feature that is left out takes no memory. A plain PI is a `PIController<float>`, and one that works about an operating point is a `PIController<float, Holds::point>`:

```cpp
// A PI tuned from a step test on an oven: it works about the power and the temperature that the test started from
PIController<float, Holds::point> oven_law(const StepLog& log);
```

Join two features with `|`: `Holds::point | Holds::handover`.

## Holds

Lists the optional features that a controller's or an estimator's type can name, each with the design option that gives it.

| Value | Meaning |
| --- | --- |
| `none` | No optional feature. |
| `point` | Works about an operating point, on absolute readings and commands (an `OperatingPoint` option, or a linearized plant). |
| `handover` | Fades back to its own command after another source drove the actuator (a Handover). |
| `recursive_arrival` | An MHE that updates the covariance of its oldest state on every tick (a `RecursiveArrival`). |
| `start_covariance` | An MHE that starts from a covariance you gave (an `InitialCovariance`). |
| `innovation_gate` | An MHE that rejects an outlier reading (an `InnovationGate`). |
