# Migrating to 0.7

This page lists the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry. From 0.5, start with [migrating_0.6.md](migrating_0.6.md).

## The modulation is in the power pack

The modulation moved from `damp/motor/` to `damp/power/` ([#468](https://github.com/Wetmelon/damp/issues/468)):

| 0.6 | 0.7 |
| --- | --- |
| `#include "damp/motor/modulation.hpp"`, `damp::motor::modulation_duty_cycles`, `PwmScheme` and the rest | `#include "damp/power/modulation.hpp"`, the same names in `damp::power` |
| `motor::current_loop_pi(L, R, ω_c, Ts, opts…)` | `design::current_loop_pi(…)`, the same arguments and result |
| `svm_duty_cycles(v, vdc)`, `SvmDuties` | `modulation_duty_cycles(v, vdc)`, `ModulationDuties` |
| `linear_modulation_voltage(vdc)`, `dpwm_zero_sequence` | `linear_voltage_limit(vdc, scheme)`, `modulation_zero_sequence` |
| `Modulator<T> mod{.scheme = s}; mod.duties(v, vdc)`, `.is_clipped` | `ThreePhaseVsi<T> vsi{.scheme = s}; vsi.modulate(v, {.v_dc = vdc})`, `.clipped` |

## The trajectory types have a namespace

The trajectory folder has a namespace of its own ([#494](https://github.com/Wetmelon/damp/pull/494)):

| 0.6 | 0.7 |
| --- | --- |
| `TrajectoryLimits<T>`, `TrajectoryBoundary<T>`, `Jet<N, T>` | `trajectory::TrajectoryLimits<T>`, `trajectory::TrajectoryBoundary<T>`, `trajectory::Jet<N, T>`, or `using namespace damp::trajectory;`. `TrajectoryState<T>` stays in `damp::` |
