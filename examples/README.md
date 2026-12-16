# Examples

Examples are the main entry point for this public tree: fork a design-is-deploy
demo under `control/` or `estimation/` and adjust nameplate / plant / rates.

Host demos and hybrid SILs. Basenames are unique across folders so the tup
build drops everything in `build/obj/` and `build/*.exe`. Consumers do not need
tup — open an example folder as a reference and build with your own tree;
`make examples` is for Damp maintainers.

## Start here

Task table and MATLAB® / firmware name map: [docs/guide.md](../docs/guide.md).

| Domain | Folder | Reference layout |
| ------ | ------ | ---------------- |
| LQI with `ActuatorLimits` | `control/` | [`control/lqi/`](control/lqi/) |
| Classical pendulum / PID / LQR | `control/` | [`control/cart_pole/`](control/cart_pole/) |
| Vehicle driven by its sticks | `motion/` | [`motion/vehicle_teleop/`](motion/vehicle_teleop/) |
| IMU / INS / ESKF | `estimation/` | [`estimation/eskf/`](estimation/eskf/) |

Also useful: [`control/pid/`](control/pid/), [`control/pendulum/`](control/pendulum/) (an LQR redesigned at start-up),
[`control/adrc/`](control/adrc/) (ADRC vs PI-D SIL),
[`estimation/ins_navigator/`](estimation/ins_navigator/).

[`motor/foc/`](motor/foc/) is a PMSM's current loop on `damp/motor/` (outside `control.hpp`); power
demos are not in this public tree.

## Design-is-deploy layout

Fence = file split between flashable deploy and host-only SIL:

```text
examples/<domain>/<name>/
  <name>_<role>.hpp       # deploy header — role by type
  <name>_sketch.cpp       # copy onto target
  <name>_sil.cpp          # host plant, checks, plots
  <name>_derivation.md    # plant notes (optional)
```

| Role | When |
| ---- | ---- |
| `_controller` | LQR, PID, cascade |
| `_estimator` | ESKF, INS, pose / state estimator |
| `_filter` | LPF, biquad, sense conditioning |

Example: [`control/cart_pole/`](control/cart_pole/) (`cart_pole_controller.hpp`).
Full rules: [AGENTS.md](../AGENTS.md). Register new folders in `examples/Tupfile.lua`.

## Deploy-tick contract

SIL validates the same objects that flash:

1. Deploy header owns the nameplate, the model the design reads (a `constexpr` function the
   design evaluates at compile time, which costs the firmware nothing), and the design.
2. Sketch includes the deploy header, deploys the design as `static constinit Law<kRes, float>`
   (a family with no `Law`, an ESKF or INS, as its runtime from the result,
   `static constinit EncoderTracker tracker{kTracker.as<float>()}`, its sizes deduced),
   and calls the law's own tick (`law.step(…)`) in a thin `setup`/`loop` with mock I/O. No
   wrapper that only forwards to the tick; a header function earns its place at a boundary
   (units, a reference offset). On the host, `arduino_host.hpp` stands in for `<Arduino.h>`
   and runs `setup` and `loop`; the sketch builds unchanged in the Arduino IDE.
3. SIL includes the same deploy header and runs the same `Law<kRes, float>` (or runtime) at its
   period (`sim::simulate_sampled`, `sim::simulate_discrete`) — never a second law, a double
   copy or a re-derived cascade for the sim. It checks what it prints: nonzero exit with
   `FAIL:` and the claim when a result leaves its band.
4. Plant may differ from the design model; document both in `*_derivation.md` when they do.
5. Boundary is the sensor/actuator cast (double plant ↔ float law). The simulation makes it: a tick
   takes the reading as a `ColVec<NY, float>` and returns the law's command as it is.
6. What a board adds goes in the simulation's arguments: `design::InputDelay{θ}` between a reading and
   its command, `design::TickJitter`, and `sim::noisy` and `sim::quantize` on the readings.
7. Measures come from `analysis::step_info`, `response_info`, `error_info` and `command_info` on the run,
   not from a loop over its trace. `command_info` is what shows a command that chatters.

Anti-pattern: `*_sil.cpp` re-derives `Kp`/`Ki` without calling the header tick.
Reference layout: `control/cart_pole/`.

## Layout

| Folder | Content |
| ------ | ------- |
| `control/` | Classic control example folders (`cart_pole/`, `pid/`, …) |
| `estimation/` | `eskf/`, `ins_navigator/`, `encoder_velocity/`, `fo_plant_inertia/` |
| `motion/` | `vehicle_teleop/` |
| `motor/` | `foc/` |
| *(root)* | Shared helpers (`animate_3d.hpp`, `arduino_host.hpp`, `damp_profile.hpp`) + small utilities |

## Plots

HTML lives under `plots/<domain>/` (relative to `examples/` CWD):

```text
plots/
  js/            # shared plotly.min.js
  control/
  estimation/
```

Tup declares plot paths in `Tupfile.lua` `plot_outputs` — update that map when
you add or rename a default plot.

```bash
make examples          # build + run stale examples
make examples-force    # wipe stamps + plot trees, full re-run
```
