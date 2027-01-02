# DerivativeFilter

Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s).

Header <damp/design/pid_design.hpp>, Kind design::kind::DerivativeFilter, Category Single-loop control

## Description

`Tf` is the filter's time constant $T_f$, and `Tf = 0` leaves the derivative unfiltered. Choose it from the derivative time $T_d = K_d / K_p$: $T_f = T_d / N$, with N from 5 to 20. A smaller N filters more of the sensor's noise and takes more of the derivative's phase lead. `SIMC`, `LoopShape`, `Parallel`, and `Standard` take it. `AMIGO`, `PolePlacement`, and `Poles` refuse it at compile time. A value that is negative or not finite is refused with `DesignStatus::invalid_parameter`.

Note

Compare with MATLAB®'s pid(Kp, Ki, Kd, Tf), whose Tf is this T_f, and with pidstd's filter N, a `DerivativeFilter{.Tf = Td / N}` here.

## Fields

```cpp
design::DerivativeFilter{.Tf = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Tf` | `T` | Filter time constant T_f [s], ≥ 0; 0 (default) leaves the derivative unfiltered. |

## Designs

- `design::pid`

The law's filter with `SIMC`, `Parallel`, and `Standard`. `LoopShape` fits the law with the filter in it, so the delivered loop meets the crossover and the phase margin. `AMIGO` (a PI), `PolePlacement` (which places its own filter pole), and `Poles` (exact for an unfiltered derivative) refuse it at compile time.

- `design::smith_predictor`

The primary PID's, as on `design::pid` with `SIMC`, `Parallel`, or `Standard`.
