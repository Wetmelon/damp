These laws work where a linear model is poor or missing: sliding mode holds a loop against an unknown but bounded disturbance, extremum seeking finds the best input of a map you can only measure, and a safety filter keeps any law's command inside its constraints.

Sliding mode ([`design::smc`](design.smc.html) → `SMCController`) is for a plant of relative degree two, `ÿ = f + b₀·u`, where `f` lumps the dynamics you do not model and the load. It drives the error onto the surface `s = λ·e + ė` and holds it there: `λ` sets how fast the error decays on it, `k` has to exceed the bound on `|f|`, and a boundary layer `φ` trades the relay's chattering for a small steady error.

Super-twisting ([`design::stsmc`](design.stsmc.html) → `STSMCController`) is a sliding mode with a continuous command, for a sliding variable of relative degree one, `ṡ = b₀·u + d`. Its gains come from the bound `L` on `|ḋ|`, and it takes the plant's `b₀` as sliding mode does.

Extremum seeking ([`design::esc`](design.esc.html) → `ExtremumSeekingController`) moves an input toward the maximum or the minimum of a measured objective `J(u)`, with no model: it adds a small sine to the input, reads the gradient from the ripple in `J`, and integrates it. The plant settles faster than the dither's period, and the search is slower still. [`esc_mppt`](design.esc_mppt.html) sets it up to track a maximum power point.

A safety filter goes between any law (a PID, an LQR, an MPC, a sliding mode) and the actuator. [`ActionGovernor`](runtime.ActionGovernor.html) projects the command onto linear limits `A·u ≤ b`, those that couple several inputs, and holds the last safe command when no command meets them.

The [safety filters](block.safety-filters.html) form the row of a control barrier function on each tick, which keeps the state in a safe set: `cbf_relative_degree_1` where the command moves the barrier's rate, as on a speed limit, and `cbf_relative_degree_2` where it moves its acceleration, as on a position limit under a force. `project_affine` is the same projection as one call. Report the command sent to the law with `back_calculate`, so that its memory follows it.
