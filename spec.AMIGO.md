# AMIGO

Tunes a robust PI (M_s ≈ 1.4) on an `FOPDT` model, or on a relay test's ultimate point and static gain, by Åström and Hägglund's rule.

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category Single-loop control

## Description

It has no number to choose: the PI that maximizes the integral gain under a robustness bound, the largest sensitivity $M_s \approx 1.4$, fitted over many plants. On an `FOPDT`,

$$
K_p = \frac{0.15}{K} + \Big(0.35 - \frac{L\tau}{(L + \tau)^2}\Big)\frac{\tau}{K L},\qquad
   T_i = 0.35 L + \frac{13 L \tau^2}{\tau^2 + 12 L\tau + 7 L^2} ,
$$

with the half period by which a command held over `Ts` lags one that is not, Ts/2, added to $L$, so a plant without a dead time has one here. On an `Ultimate` it first recovers the `FOPDT` with that ultimate point and static gain, so it needs `.K`: that dead time has the hold in it, as the relay test ran through it. It gives a PI only, so it takes no `DerivativeFilter`.

## Spelling

```cpp
design::AMIGO{}
```

## Example call

```cpp
constexpr auto kRes = design::pid(fopdt, kTs, design::AMIGO{});
```

## Designs

- `design::pid` its `rule` argument

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §7.6 (`AMIGO` PI)
