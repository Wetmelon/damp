# AMIGO

Tunes a robust PI (M_s ≈ 1.4) by Åström and Hägglund's `AMIGO` rule, on an `FOPDT` or on a relay test's ultimate point and static gain.

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category PID rules, gains and models

## Description

On an `Ultimate` it first recovers the `FOPDT` with that ultimate point and static gain, so it needs `.K`. It gives a PI only, so it takes no `DerivativeFilter`.

## Spelling

```cpp
design::AMIGO{}
```

## Designs

- `design::pid` its `rule` argument
