# Nonlinear control

Sliding mode for a plant you model poorly, extremum seeking to find the best operating point, and safety filters that keep a command inside its constraints.

## Overview

These laws work where a linear model is poor or missing: sliding mode holds a loop against an unknown but bounded disturbance, extremum seeking finds the best input of a map you can only measure, and a safety filter keeps any law's command inside its constraints.

Sliding mode (`design::smc` → `SMCController`) is for a plant of relative degree two, `ÿ = f + b₀·u`, where `f` lumps the dynamics you do not model and the load. It drives the error onto the surface `s = λ·e + ė` and holds it there: `λ` sets how fast the error decays on it, `k` has to exceed the bound on `|f|`, and a boundary layer `φ` trades the relay's chattering for a small steady error.

Super-twisting (`design::stsmc` → `STSMCController`) is a sliding mode with a continuous command, for a sliding variable of relative degree one, `ṡ = b₀·u + d`. Its gains come from the bound `L` on `|ḋ|`, and it takes the plant's `b₀` as sliding mode does.

Extremum seeking (`design::esc` → `ExtremumSeekingController`) moves an input toward the maximum or the minimum of a measured objective `J(u)`, with no model: it adds a small sine to the input, reads the gradient from the ripple in `J`, and integrates it. The plant settles faster than the dither's period, and the search is slower still. `esc_mppt` sets it up to track a maximum power point.

A safety filter goes between any law (a PID, an LQR, an MPC, a sliding mode) and the actuator. `ActionGovernor` projects the command onto linear limits `A·u ≤ b`, those that couple several inputs, and holds the last safe command when no command meets them.

The safety filters form the row of a control barrier function on each tick, which keeps the state in a safe set: `cbf_relative_degree_1` where the command moves the barrier's rate, as on a speed limit, and `cbf_relative_degree_2` where it moves its acceleration, as on a position limit under a force. `project_affine` is the same projection as one call. Report the command sent to the law with `back_calculate`, so that its memory follows it.

## Example

```cpp
// A cart on a rail: ÿ = −c·v + b₀·u + d, y the position [m], v = ẏ, u the motor's command, d a load
constexpr double kTs = 1e-3; // [s]
constexpr float  kB0 = 2.0f; // input gain b₀ [m/s² per unit of u]
constexpr float  kC = 0.5f;  // viscous friction c [1/s]

// Sliding mode on the position: the error decays at λ = 10 /s once on its surface, and k = 8 m/s²
// is above any |−c·v + d| the cart meets. The boundary layer φ keeps the command continuous.
constexpr design::ActuatorLimits kLimits{.lower = {-5.0}, .upper = {5.0}};

constexpr auto   kSmc = design::smc({.lambda = 10.0, .k = 8.0, .b0 = 2.0, .phi = 0.05}, kTs, kLimits);
Law<kSmc, float> smc;

// A safety filter after it keeps the speed under v_max, by the control barrier function
// h = v_max − v ≥ 0. On the model ḣ = c·v − b₀·u, so L_f h = c·v and L_g h = −b₀, and each tick's
// row is b₀·u ≤ c·v + α·h: far below v_max the command passes, near it the row cuts it.
constexpr float      kVmax = 0.5f;   // [m/s]
constexpr float      kAlpha = 50.0f; // how fast h may fall toward 0 [1/s]
ActionGovernor<1, 1> governor;       // one input, one row: the barrier's, formed each tick

float tick(float r, float y, float v) {
    const float u_des = smc.step(r, y);
    const auto  row = cbf_relative_degree_1(ColVec{-kB0}, kC * v, kVmax - v, kAlpha);
    const float u = governor.filter(ColVec{u_des}, row.A, row.b).u(0); // the last safe one if it fails

// The law's next move starts from the command sent
    smc.back_calculate(u);
    return u;
}
```

## Designs

| Design | What it does |
| --- | --- |
| `smc` | Designs a first-order sliding-mode controller for a SISO plant of relative degree two. |
| `stsmc` | Designs a super-twisting controller, a sliding mode with a continuous command. |
| `esc` | Designs an extremum-seeking controller, which drives an input û toward the extremum of an unknown input-to-objective map $J(u)$. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `SMCController` | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there. |
| `STSMCController` | Runs a super-twisting controller, a sliding mode with a continuous command. |
| `ExtremumSeekingController` | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model. |
| `ActionGovernor` | Projects a controller's command onto linear limits, a safety filter before the actuator, and holds the last safe command when the projection fails. |

## Blocks

| Block | What it does |
| --- | --- |
| Safety filters | Projects a controller's command onto its limits, before the actuator. |

## More functions

| Function | What it does |
| --- | --- |
| `esc_mppt` | Designs a maximum-power-point tracker (MPPT): `design::esc` with two defaults of its own. |

## Options

| Option | What it does |
| --- | --- |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. |
| `OptimumLimits` | Bounds an extremum-seeking controller's estimate û of the optimum. |

## Specs

| Spec | What it does |
| --- | --- |
| `SMCGains` | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ. |
| `STSMCSpec` | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L. |
| `STSMCGains` | Specifies a super-twisting controller's gains k₁ and k₂, plant input gain b₀, surface slope λ, linear gain `k_lin`, and smoothed-sign half-width φ. |
| `ESCSpec` | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies. |

Its designs take others too, which several topics share: they are under options and specs.
