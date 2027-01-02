# Examples

The examples are the place to start with Damp. Copy a design-is-deploy demo from `control/` or `estimation/`, then change its nameplate, its plant, and its rates to your own.

The folders hold host demos and software-in-the-loop (SIL) simulations that run the firmware's own law. File basenames are unique across folders, so the tup build can put everything in `build/obj/` and `build/*.exe`. You do not need tup to use Damp: take an example folder as a reference and build it in your own tree. `make examples` is for Damp's maintainers.

## Start here

For a table of tasks and a map from MATLAB® names, see [Find a tool](../docs/find_a_tool.md). To add Damp to your build, see [Getting started](../docs/getting_started.md).

| Domain | Folder | Reference layout |
| ------ | ------ | ---------------- |
| LQI with `ActuatorLimits` | `control/` | [`control/lqi/`](control/lqi/) |
| Classical pendulum / PID / LQR | `control/` | [`control/cart_pole/`](control/cart_pole/) |
| Vehicle driven by its sticks | `motion/` | [`motion/vehicle_teleop/`](motion/vehicle_teleop/) |
| Crane that leaves its load still, open loop | `motion/` | [`motion/input_shaper/`](motion/input_shaper/) |
| The same in the wind and while it hoists, by an LQR or an MPC | `motion/` | [`motion/gantry_crane/`](motion/gantry_crane/) |
| DC-DC converter: a voltage loop over a current loop | `power/` | [`power/boost/`](power/boost/) |
| Two motors on one line, in the least time | `motion/` | [`motion/coordinated_joints/`](motion/coordinated_joints/) |
| IMU / INS / ESKF | `estimation/` | [`estimation/eskf/`](estimation/eskf/) |

Also useful: [`control/pid/`](control/pid/), [`control/signal_chain/`](control/signal_chain/) (what runs around a law: ADC counts to units with wire-break detection, a low-pass, a PI, and the valve's dead zone), [`control/proportional_valve/`](control/proportional_valve/) (a hydraulic cylinder's LQGI that asks for a flow, then the inverse of its valve's dead zone and curve, within the coil's current limit), [`control/adaptive_cart/`](control/adaptive_cart/) (a cart whose mass triples: its mass and friction estimated online, and an LQGI designed again on them), [`control/relay_autotune/`](control/relay_autotune/) (a PI from the datasheet, retuned on the unit by a relay test with the same design call, and what that costs on a Cortex-M4F), [`control/pendulum/`](control/pendulum/) (an LQR redesigned at startup), [`control/adrc/`](control/adrc/) (a SIL of ADRC against a PI-D), [`control/servo_cascade/`](control/servo_cascade/) (a current PI and a position LQGI designed on the closed current loop), [`control/scheduled_speed/`](control/scheduled_speed/) (a spindle's speed PI scheduled on the measured speed, a SIMC design at each speed of a table, as the drive weakens the field), [`control/scheduled_mpc/`](control/scheduled_mpc/) (the level of a conical tank by an MPC that switches between designs at four levels), [`control/current_loop/`](control/current_loop/) (a motor winding's current at 20 kHz by an explicit MPC: solved ahead of time, its tick a lookup in a table in flash), [`control/trajectory_feedforward/`](control/trajectory_feedforward/) (a planned move fed forward into an LQR's `x_ref` and `u_ref`), [`estimation/ins_navigator/`](estimation/ins_navigator/), [`estimation/joint_inertia/`](estimation/joint_inertia/) (an EKF that estimates a motor's inertia and load with its state), [`estimation/resonance_notch/`](estimation/resonance_notch/) (a resonance measured with a stepped sine, then a notch on it), and [`control/grid_sync/`](control/grid_sync/) (a grid-tied converter: a PLL, the currents in the grid's frame, and a PI on each axis, on an ideal bridge that makes the voltage it is asked for).

[`motion/profile_gallery/`](motion/profile_gallery/) plots the motion profiles and the cams side by side, on the host only.

[`motor/foc/`](motor/foc/) is a PMSM's current loop on `damp/motor/` (outside `control.hpp`).

Three examples run on the power pack, `damp/power_pack.hpp` (outside `control.hpp` too), each against a circuit that is simulated switch by switch:

- [`power/boost/`](power/boost/): a 24 V output from a 12 V battery, as one cascade, with its margins at every input and load. It holds its current limit through an overload and while the input drops out. The same two designs serve every DC-DC converter of the pack.
- [`power/totem_pole_pfc/`](power/totem_pole_pfc/): a 3 kW power-factor corrector from a 230 V line to a 400 V bus: a PLL on the line, a bus loop that commands a power, the crossing, the start-up into an empty or a charged bus, load steps, and a sag.
- [`power/grid_inverter/`](power/grid_inverter/): the control of `control/grid_sync/` on a real bridge, a three-level T-type on a split bus. It adds what the switches bring: the duties, the midpoint's balance, the dead time and its correction, and a current limit from the junction's temperature. Start with `grid_sync/` for the grid's frame and the PLL, and go on here for the converter.

## Design-is-deploy layout

Each example is split between the files you flash and the host-only SIL:

```text
examples/<domain>/<name>/
  <name>_<role>.hpp       # deploy header — role by type
  <name>_sketch.cpp       # copy onto target
  <name>_sil.cpp          # host plant, checks, plots
  <name>_derivation.md    # plant notes (optional)
  <name>_report.cpp       # design report of the laws deployed, checked against <name>_report.txt (optional)
```

| Role | Used for |
| ---- | -------- |
| `_controller` | LQR, PID, cascade |
| `_estimator` | ESKF, INS, pose / state estimator |
| `_filter` | LPF, biquad, sensor conditioning |

For example: [`control/cart_pole/`](control/cart_pole/) (`cart_pole_controller.hpp`). The full rules are in [AGENTS.md](../AGENTS.md). Register a new folder in `examples/Tupfile.lua`.

## Deploy-tick contract

The SIL checks the same objects that you flash:

1. **The deploy header** owns the nameplate, the model that the design reads, and the design. The model is a `constexpr` function that the design evaluates at compile time, so it costs the firmware nothing.
2. **The sketch** includes the deploy header and deploys the design as `static constinit Law<kRes, float>`. A family with no `Law` (an ESKF, the INS) deploys as its runtime, built from the result with its sizes deduced: `static constinit ESKFOrientationFilter filt{kDesign.as<float>()}`.
   - The sketch calls the law's own tick (`law.step(…)`) in a thin `setup`/`loop` with mock I/O.
   - Do not write a wrapper that only forwards to the tick. A function belongs in the header only at a boundary (units, a reference offset).
   - On the host, `arduino_host.hpp` stands in for `<Arduino.h>` and runs `setup` and `loop`. The sketch builds unchanged in the Arduino IDE.
3. **The SIL** includes the same deploy header and runs the same `Law<kRes, float>` (or runtime) at its period (`sim::simulate_sampled`, `sim::simulate_discrete`, and `sim::simulate_pwm_period` for a converter's switches). It never runs a second law, a `double` copy, or a cascade derived again for the simulation. It checks what it prints: when a result leaves its band, it prints `FAIL:` with the claim and exits nonzero.
4. **The simulated plant** may differ from the design model. When it does, document both in `*_derivation.md`.
5. **The boundary** is the sensor and actuator cast between the `double` plant and the `float` law. The simulation makes it: a tick takes the reading as a `ColVec<NY, float>` and returns the law's command as it is.
6. **What a board adds** goes in the simulation's arguments: `design::InputDelay{θ}` between a reading and its command, `design::TickJitter`, and `sim::noisy` and `sim::quantize` on the readings.
7. **The measures** come from `analysis::step_info`, `response_info`, `error_info`, and `command_info` on the run, not from a loop over its trace. `command_info` is the one that shows a command that chatters.

Anti-pattern: a `*_sil.cpp` that derives `Kp`/`Ki` again and never calls the header's tick.

Reference layout: `control/cart_pole/`.

## Layout

| Folder | Contents |
| ------ | -------- |
| `control/` | Classic control examples (`cart_pole/`, `pid/`, `relay_autotune/`, …) and a grid-tied converter (`grid_sync/`) |
| `estimation/` | `eskf/`, `ins_navigator/`, `encoder_velocity/`, `fo_plant_inertia/`, `joint_inertia/`, `resonance_notch/` |
| `motion/` | `coordinated_joints/`, `gantry_crane/`, `input_shaper/`, `profile_gallery/`, `vehicle_teleop/` |
| `motor/` | `foc/` |
| `power/` | `boost/`, `grid_inverter/`, `totem_pole_pfc/`, and `fundamental.hpp`, which measures a current's distortion |
| *(root)* | Shared helpers (`animate_3d.hpp`, `arduino_host.hpp`, `damp_profile.hpp`) and small utilities |

## Plots

Generated HTML plots live under `plots/<domain>/` (relative to `examples/`):

```text
plots/
  js/            # shared plotly.min.js
  control/
  estimation/
  motion/
  motor/
  power/
```

Tup reads the plot paths from `plot_outputs` in `Tupfile.lua`. Update that map when you add or rename a default plot.

```bash
make examples          # build and run stale examples
make examples-force    # wipe stamps and plot trees, then re-run everything
```
