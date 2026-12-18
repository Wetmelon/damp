# Poles

Places the closed-loop poles, in place of an LQ cost or a PID tuning rule.

Header <damp/design/poles.hpp>, Kind design::kind::GainSpec, Category LQ and MPC specs

## Description

The poles are in the plant's own time domain, as `matlab::place` takes them. On a continuous plant they are in the s-plane, in rad/s, and a design at `Ts` maps them to $z = e^{s T_s}$. On a discrete plant they are in the z-plane.

Give complex poles as adjacent conjugate pairs: `Poles{damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}`. A real pole converts: `Poles{-5.0, -5.0}`. The count is deduced from the list, and the scalar type from its first entry. Spell the type out: bare braces in the spec's slot do not compile.

## Fields

```cpp
design::Poles{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.poles` | `damp::complex<T>[N]` | Target closed-loop poles (adjacent conjugate pairs): s-plane [rad/s] on sampled overloads, z-plane on discrete plants. |

## Designs

- `design::pid` its `rule` argument

- `design::state_feedback` its `spec` argument
