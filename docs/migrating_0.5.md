# Migrating to 0.5

Some of the 0.5 API breaks. This page lists the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry; [design_calls.md](design_calls.md) has each design's options. From 0.3, start with [migrating_0.4.md](migrating_0.4.md).

## The spec names its type

A design's spec, the argument after the plant (or `pll`'s `f_nom`) and `Ts`, names its type, one of the kinds its slot takes, with no default ([#343](https://github.com/Wetmelon/damp/issues/343)). Bare braces in its place don't compile, and the message names the kinds. The spec still takes its sizes and scalar from its fields, so it names no size, and the design converts the scalar to the plant's. The costs are named for what they are. A design that takes its spec first, before `Ts` (`design::dob({.bandwidth = 50.0}, kTs)`, `adrc`, `pr` and the like), keeps its bare braces.

| 0.4 | 0.5 |
| --- | --- |
| `design::state_feedback(plant, kTs, {.Q = Q, .R = R}, opts...)` | `design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, opts...)` |
| `design::LQRWeights{.Q, .R, .N}`, `LQRWeights<NX, NU, T>` | `design::LQRCost{.Q, .R, .N}`, `LQRCost<NX, NU, T>`: the same fields, and the type `design::discretize_lqr_cost` returns |
| `design::observer(plant, kTs, {.Q = Qc, .R = R}, opts...)` | `design::observer(plant, kTs, design::KalmanNoise{.Q = Qc, .R = R}, opts...)` |
| `design::observer(plant, kTs, {p1, p2, ...}, opts...)` | `design::observer(plant, kTs, design::ObserverPoles{p1, p2, ...}, opts...)` |
| `design::kalman(plant, kTs, {.Q, .R}, opts...)`, `design::mhe<NH>(plant, kTs, {.Q, .R}, opts...)` | `design::kalman(plant, kTs, design::KalmanNoise{.Q, .R}, opts...)`, and the same for `mhe` |
| A `KalmanNoise` in another scalar than the plant's, refused | converted to the plant's, its sizes still the plant's |
| `design::mpc<NP, NC>(plant, kTs, {.Qy = 1.0, .Rdu = 0.1}, opts...)`, `{}` for the defaults | `design::mpc<NP, NC>(plant, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, opts...)`, `design::MPCCost{}` |
| `design::MPCWeights<NU, NY, T>{.Qy = {1.0}, .Rdu = {0.1}}` | `design::MPCCost{.Qy = 1.0, .Rdu = 0.1}`: no sizes, each weight a `Matrix`, a scalar for one, or left out (`Qy` and `Rdu` the identity, `Ru` zero); a weight in braces doesn't compile |
| `design::TerminalWeight{.Qy = ...}` | `design::TerminalCost{.Qy = ...}` |
| `design::classical_dob<NQ>(plant, kTs, {.q_bandwidth = w}, opts...)` | `design::classical_dob<NQ>(plant, kTs, design::ClassicalDobSpec{.q_bandwidth = w}, opts...)` |
| `design::pll(f_nom, kTs, {.bandwidth = w, .damping = z}, opts...)` | `design::pll(f_nom, kTs, design::PLLSpec{.bandwidth = w, .damping = z}, opts...)` |
| `design::kind::Weights` | `design::kind::GainSpec`, `state_feedback`'s slot; `MPCCost`, `ClassicalDobSpec` and `PLLSpec` have kinds of their own |

## A law with one input returns a number

A `StateFeedback` (LQR, LQI, LQG, LQGI, poles, a `Gain`) or an `MPC` with one input returns its command as a number, as a SISO law does ([#376](https://github.com/Wetmelon/damp/issues/376)). With more inputs nothing changes. u, u_ref and `back_calculate` took a number already, as a `ColVec<1>` does.

| 0.4 | 0.5 |
| --- | --- |
| `write_force(law.step(r, x)(0));` | `write_force(law.step(r, x));` |
| `ColVec<1, float> u = law.step(r, x);`, `auto u = …; u(0)` | `float u = law.step(r, x);`, `auto u = …;` a `float` (a `ColVec<1, float>` still takes it) |
| `law.step(r, y).as<double>()` in a simulation | `static_cast<double>(law.step(r, y))` |
| `law.applied()(0)`, an MPC's `law.input_target()(0)` | `law.applied()`, `law.input_target()` |
| `ff.control(x_ref, x_ref_next)(0)` on a `StateFeedforward` | `ff.control(x_ref, x_ref_next)` |

## An LQG or an MPC with a disturbance model

`OFLQG` and `OFMPC` are gone ([#271](https://github.com/Wetmelon/damp/issues/271)). They were aliases of `StateFeedback` and `MPC` whose only job was to refuse a design without a disturbance model. An LQG or an MPC with a disturbance model is the same runtime under its own name, and `Law<kRes, T>` still picks it.

| 0.4 | 0.5 |
| --- | --- |
| `OFLQG law{res}` | `LQG law{res}`: `LQG` takes a filter with or without a disturbance model |
| `OFLQG<NX, NU, NY, NZ, T, Est, Store, NID, NM, NDU, HO, NYP>` | `LQG<NX, NU, NY, T, Est, NZ, Store, NID, NM, NDU, HO, NYP>`: `NZ` after the filter |
| `#include "damp/controllers/oflqg.hpp"` | `#include "damp/controllers/lqg.hpp"` |
| `OFMPC law{res}` | `MPC law{res}` |
| `OFMPC<NX, NU, NY, NP, NC, T, Solver, NT_max, Est, NXC, NYC, NID, NH, NDU>` | `MPC<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, NXC, NYC, NID, NH, NDU, Est>`: `ND` the measured-disturbance inputs, the filter last |

## The steady-state target

`design::steady_state_target` is the designs' detail ([#272](https://github.com/Wetmelon/damp/issues/272)). Every law that holds r through a target has it in its design's result, and `SteadyStateTarget` runs it, with `anchor` for a filter composed by hand.

| 0.4 | 0.5 |
| --- | --- |
| `design::steady_state_target(plant, kTs, opts...)` | `res.target` of `design::state_feedback(plant, kTs, spec, opts...)` or `design::mpc<NP, NC>(plant, kTs, cost, opts...)` with the same options |
| `SteadyStateTarget target{design::steady_state_target(plant, kTs, opts...)}` | `SteadyStateTarget target{res.target}` |

## An IMU's noise density is one-sided

`gyro_density` and `accel_density` (`design::AttitudeNoise`, `design::InsNoise`) are one-sided amplitude densities in units/√Hz, the number a datasheet gives and `damp::reading_variance` takes. The intensity of the white noise is half the square, where 0.4 took the square, so the same number gives half the process noise. The bias walks are unchanged.

| 0.4 | 0.5 |
| --- | --- |
| `.gyro_density = n`, read as an angle random walk in rad/√s | `.gyro_density = n * sqrt(2)` for the same filter; from a datasheet, its rate noise density as given |
| `.accel_density = n`, read as a velocity random walk | `.accel_density = n * sqrt(2)` for the same filter; from a datasheet, its noise density as given |
