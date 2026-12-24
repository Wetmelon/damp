# Holds

Names the parts a runtime holds beyond its gains, which its design's options switch on: `PIController<float, Holds::point>`.

Header <damp/holds.hpp>, Category Laws and limits

## Overview

A runtime's type says what it holds, so an option a design leaves out costs its runtime nothing. A declaration deduces it (`PIController law{res}`, `Law<kRes, T>`), and one that cannot, such as the return type of a function that designs at start-up, names the parts with `|`:

```cpp
PIController<float, Holds::point> oven_law(const StepLog& log); // a PI about the step test's point
```

## Holds

Lists the parts a runtime holds beyond its gains, each switched on by an option of its design; combine them with `|`.

| Value | Meaning |
| --- | --- |
| `none` | The gains and the memory alone. |
| `point` | An operating point (an `OperatingPoint` option or a linearized plant): readings, references, and commands absolute, deviations inside. |
| `handover` | A Handover's fade, from the input applied after a `track()` to the law's own command. |
