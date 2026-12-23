# Migrating to 0.8

Version 0.8 is not released yet. This page gives the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry, and [design_calls.md](design_calls.md) has the options of each design. If you are upgrading from 0.6, start with [migrating_0.7.md](migrating_0.7.md).

Check these first. The unit changed with the name, so a value carried over compiles and **means another frequency**:

- `.frequency` of `design::PRSpec`, `design::PRGains`, and `design::RepetitiveSpec` is in Hz, where `.w0` was in rad/s: divide the old value by 2π;
- `set_frequency(f)` on a `PRController` and a `RepetitiveController` takes Hz under the name it had, so an old call in rad/s still compiles. Give it a PLL's `frequency()` as it is, without the 2π.

## A frequency is in Hz

A `frequency` is in Hz, always. A quantity in rad/s is a `bandwidth`, a `crossover`, or an `omega…`.

| 0.7 | 0.8 |
| --- | --- |
| **Unit:** `design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 10.0}, kTs)` | `design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, kTs)`, the frequency in Hz and the bandwidth still in rad/s |
| **Unit:** `gains().w0` on a `PRController`, `res.gains.w0` | `gains().frequency`, `res.gains.frequency`, in Hz |
| **Unit:** `pr.set_frequency(2.0f * pi * pll.frequency())` | `pr.set_frequency(pll.frequency())` |
| **Unit:** `design::repetitive({.w0 = 2.0 * pi * 50.0}, kTs)` | `design::repetitive({.frequency = 50.0}, kTs)` |
| **Unit:** `rc.set_frequency(2.0f * pi * pll.frequency())` on a `RepetitiveController` | `rc.set_frequency(pll.frequency())` |
| `gains().wc` on a `PRController`, `res.gains.wc` | `gains().bandwidth`, `res.gains.bandwidth`, in rad/s as before |

## One name has one meaning

These names changed and nothing else did: the units and the values are the same, and an old name does not compile.

| 0.7 | 0.8 |
| --- | --- |
| `.wc` of `design::LoopShape`, `LeadSpec`, `LagSpec`, and `LeadLagSpec` | `.crossover` |
| `.wc` and `.wo` of `design::ADRCGains`, also as `res.adrc_gains` | `.bandwidth` and `.observer_bandwidth` |
| `.wo` of `design::ESOGains` and `ESOResult` | `.bandwidth` |
| `.q_bandwidth` of `design::DOBSpec` | `.bandwidth` |
| `.natural_frequency` of `design::EncoderTrackerSpec` | `.bandwidth` |
| `.natural_frequency` of `design::PLLSpec` | `.omega_n` |
| `tracker.omega()` on an `EncoderTracker` | `tracker.velocity()`, in counts/s as before |
| `seek.operating_point()` on an `ExtremumSeekingController` | `seek.optimum()` |
| `design::OperatingPointLimits` | `design::OptimumLimits` |
| `limits().operating_point` on an `ExtremumSeekingController`, `ESCLimits::operating_point` | `limits().optimum` |
| `law.applied()` on an LQ law or an MPC | `law.last_command()`, the same value: the command, or after a `back_calculate` the input it reported. An `ADRC`'s `last_command()` stays the command, and its `applied()` is gone |
| `.frequency` of `analysis::DiskMarginResult` and `analysis::HinfNormResult` | `.omega` |
| `.natural_freq` of `analysis::PoleInfo` | `.omega_n` |
| `.freq_hz` of `design::Tone` and `FrfPoint` | `.frequency` |
| `.f_start_hz` and `.f_end_hz` of `design::ChirpSpec` | `.start_frequency` and `.end_frequency` |
| `.frequencies_hz` of `design::SteppedSineSpec` and `FrequencyResponseEstimatorResult` | `.frequencies` |
| `frequency_hz()` on a `SteppedSine`, `.frequency_hz` of `ResonantMode` | `frequency()`, `.frequency` |
| `.gain_crossover_hz` and `.phase_crossover_hz` of `FrfMargins` | `.gain_crossover_frequency` and `.phase_crossover_frequency`, in Hz. The `.gain_crossover` and `.phase_crossover` of `design::LoopMargins` are in rad/s |
| `EncoderGateConfig`, `ErrorStateKalmanFilterConfig` | `EncoderGateSpec`, `ErrorStateKalmanFilterSpec` |
| `UnscentedParams`, `AdmmSettings`, `kinematics::IkSettings` | `UnscentedSpec`, `AdmmSpec`, `kinematics::IkSpec` |
| `sim::EventSimConfig` | `sim::HybridSimulationOptions` |

## Identification has a folder of its own

Code that includes `damp/control.hpp` does not change, and neither does a name or a namespace. A header included by name moved:

| 0.7 | 0.8 |
| --- | --- |
| `damp/estimation/excitation.hpp`, `damp/estimation/excitation/…` | `damp/identification/excitation.hpp`, `damp/identification/excitation/…` |
| `damp/estimation/frequency_response.hpp`, `parameter_estimation.hpp`, `relay_autotune.hpp`, `rls.hpp`, `state_variable_filter.hpp`, `fopdt_fit.hpp` | The same names in `damp/identification/` |
| `damp/estimation/friction_identification.hpp` | `damp/identification/friction.hpp` |
| `damp/estimation/sqrt_covariance.hpp`, for `UpdateStatus` or `InnovationGate` | `damp/estimation/update_status.hpp`, `damp/estimation/innovation_gate.hpp`. The rest was internal, and is in `detail/` |
