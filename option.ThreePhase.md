# ThreePhase

Locks a PLL to a balanced three-phase input, given as the phases [a, b, c].

Header <damp/filters/pll.hpp>, Kind design::kind::PLLInput, Category PLLs and tones

## Description

This is the default of `design::pll`. The design deploys as `ThreePhasePLL`, the synchronous-reference-frame PLL, whose `step()` takes the three phase samples.

## Spelling

```cpp
design::ThreePhase{}
```

## Designs

- `design::pll`

The default, a balanced three-phase input.
