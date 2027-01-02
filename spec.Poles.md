# Poles

Places the closed-loop poles, in place of an LQ cost or a PID tuning rule.

Header <damp/design/poles.hpp>, Kind design::kind::GainSpec, Category State feedback

## Description

The poles are in the plant's own time domain, as `matlab::place` takes them. On a continuous plant they are in the s-plane, in rad/s, and a design at `Ts` maps them to $z = e^{s T_s}$. On a discrete plant they are in the z-plane. `design::pid` is the exception: its form without `Ts` takes s-plane poles on a discrete plant too, and maps them at the plant's period.

Give complex poles as adjacent conjugate pairs: `Poles{damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}`. A real pole converts: `Poles{-5.0, -5.0}`. The count is deduced from the list, and the scalar type from its first entry. Spell the type out: bare braces in the spec's slot do not compile.

The design places on the plant with its states and inputs rescaled by powers of two, which is exact, and returns the gain in the plant's units. So a design in float places a plant whose states or inputs differ in scale by 10⁶ or more, as one in double does.

The scales come from the plant and the poles, so the states' units do not decide whether the poles can be placed. In units that differ by powers of two the gain is the same one. In others (degrees for radians) a gain with one input is still the same to rounding, and one with several inputs, which the poles do not fix, comes out near it: the same poles, with their eigenvectors about as far apart.

## Fields

```cpp
design::Poles{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.poles` | `damp::complex<T>[N]` | Target closed-loop poles (adjacent conjugate pairs): s-plane [rad/s] on sampled overloads, z-plane on discrete plants. |

## Example call

```cpp
constexpr auto kRes = design::state_feedback(sys, kTs, design::Poles{…});
```

## Designs

- `design::pid` its `rule` argument

- `design::state_feedback` its `spec` argument
