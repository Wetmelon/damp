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
| `heater_ofmpc.html` | [`../control/heater_ofmpc/`](../control/heater_ofmpc/) |
| `heater_ofmpc_preview.html` | [`../control/heater_ofmpc/`](../control/heater_ofmpc/) (setpoint known ahead vs held) |
| `pendulum_upright.html`, `pendulum_held.html` | [`../control/pendulum/`](../control/pendulum/) (upright, and held at 0.5 rad by a start-up redesign) |
| `workflow_end_to_end_step.html`, `workflow_end_to_end_loop.html` | [`../control/workflow_end_to_end/`](../control/workflow_end_to_end/) (the step, and the loop's Bode) |


## estimation/

| Plot | Example folder |
| ---- | -------------- |
| `imu_pose_3d.html` | [`../estimation/imu_pose/`](../estimation/imu_pose/) |
| `ins_eskf_3d.html` | [`../estimation/ins_eskf/`](../estimation/ins_eskf/) |
| `ins_mechanization_3d.html` | [`../estimation/ins_mechanization/`](../estimation/ins_mechanization/) |
| `encoder_velocity_*.html` | [`../estimation/encoder_velocity/`](../estimation/encoder_velocity/) |

ESKF finite-tick smoke has no HTML plot; see [`../estimation/eskf/`](../estimation/eskf/).

