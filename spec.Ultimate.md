# Ultimate

Specifies a relay test's ultimate point, the gain `.Ku` and the period `.Tu` at which the loop oscillates, and the plant's static gain `.K`.

Header <damp/design/pid_design.hpp>, Category Single-loop control

## Description

A relay test measures it: a `RelayAutotuner`, from `design::relay_test`, gives `Ultimate{.Ku = out.Ku, .Tu = out.Tu}` once `out.status` is `RelayAutotuneStatus::Done`. The plant's response at $\omega_u = 2\pi / T_u$ is $P(j\omega_u) = -1/K_u$, and `LoopShape` fits the controller there. `AMIGO` also needs the static gain, `.K = out.Ks` from a biased relay or the gain of a step test, and refuses `.K = 0`, which means not known.

## Fields

```cpp
design::Ultimate{.Ku = …, .Tu = …, .K = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Ku` | `T` | Ultimate gain K_u, > 0. |
| `.Tu` | `T` | Ultimate period T_u [s], > 0. |
| `.K` | `T` | Static gain K, which only `AMIGO` reads, > 0 there; 0 (default) means not known. |

## Example call

```cpp
constexpr auto kRes = design::pid(design::Ultimate{.Ku = …, .Tu = …, .K = …}, kTs, rule);
```

## Designs

- `design::pid` its `ultimate` argument
