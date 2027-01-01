# Hosted SIL plot gallery

Interactive Plotly HTML written by example SILs (maintainer runs: `make examples`).
Paths are relative to `examples/` CWD. Gitignored — regenerate locally; this
index lists the default plot names so you can jump from plot → example folder.

```bash
make examples          # build + run stale examples (writes plots/)
make examples-force    # wipe stamps + re-run
```

Open a file in a browser after generation. Shared Plotly JS: `js/plotly.min.js`.

## control/

| Plot | Example folder |
| ---- | -------------- |
| `cart_pole_lqg.html` | [`../control/cart_pole/`](../control/cart_pole/) |
| `adrc_vs_pid.html` | [`../control/adrc/`](../control/adrc/) |
| `heater_lqg.html`, `heater_lqg.csv` | [`../control/heater_lqg/`](../control/heater_lqg/) (the power and the disturbance estimate under the fan; the noisy run's trace) |
| `heater_mpc.html` | [`../control/heater_mpc/`](../control/heater_mpc/) |
| `heater_mpc_preview.html` | [`../control/heater_mpc/`](../control/heater_mpc/) (setpoint known ahead vs held) |
| `pendulum_upright.html`, `pendulum_held.html` | [`../control/pendulum/`](../control/pendulum/) (upright, and held at 0.5 rad by a start-up redesign) |
| `workflow_end_to_end_step.html`, `workflow_end_to_end_loop.html` | [`../control/workflow_end_to_end/`](../control/workflow_end_to_end/) (the step, and the loop's Bode) |


## estimation/

| Plot | Example folder |
| ---- | -------------- |
| `eskf_3d.html` | [`../estimation/eskf/`](../estimation/eskf/) |
| `ins_navigator_3d.html` | [`../estimation/ins_navigator/`](../estimation/ins_navigator/) |
| `encoder_velocity_*.html` | [`../estimation/encoder_velocity/`](../estimation/encoder_velocity/) |

## motion/

| Plot | Example folder |
| ---- | -------------- |
| `coordinated_joints.html` | [`../motion/coordinated_joints/`](../motion/coordinated_joints/) |
| `gantry_crane.html`, `gantry_crane_3d.html` | [`../motion/gantry_crane/`](../motion/gantry_crane/) |
| `input_shaper.html` | [`../motion/input_shaper/`](../motion/input_shaper/) |
| `profile_gallery.html` | [`../motion/profile_gallery/`](../motion/profile_gallery/) |
