# Standard

Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d.

Header <damp/design/pid_design.hpp>, Category Single-loop control

## Description

Example: `design::pid(Standard{.Kp = 4.0, .Ti = 0.5, .Td = 0.0025}, Ts, opts...)`. `Ti = 0` means no integral. A negative `Ti` or `Td` is refused with `DesignStatus::invalid_parameter`.

Note

Compare with MATLAB®'s pidstd(Kp, Ti, Td) (`matlab::pidstd`), whose filter N is a `DerivativeFilter{.Tf = Td / N}` here.

## Fields

```cpp
design::Standard{.Kp = …, .Ti = …, .Td = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Kp` | `T` | Proportional gain Kp. |
| `.Ti` | `T` | Integral time Tᵢ [s], ≥ 0; 0 (default) is no integral. |
| `.Td` | `T` | Derivative time T_d [s], ≥ 0; 0 (default) is no derivative. |

## Example call

```cpp
constexpr auto kRes = design::pid(design::Standard{.Kp = …, .Ti = …, .Td = …}, kTs);
```

## Designs

- `design::pid` its `standard` argument

- `design::smith_predictor` its `primary` argument
