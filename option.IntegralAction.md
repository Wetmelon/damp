# IntegralAction

Adds an integrator on each tracked output's error, with its own cost.

Header <damp/controllers/state_feedback_types.hpp>, Kind design::kind::IntegralAction, Category Reference and handover

## Description

Makes the law an LQI, or an LQGI with a filter. An integrator on each tracked output takes out a constant load or model error, which a `TrackedOutputs` alone leaves as an offset (Guide: LQR with TrackedOutputs, or LQI). The option carries the cost on its integrators, so the design's `LQRCost` is the same with or without it.

```cpp
// A mass on a spring: x = [position, speed], u = force [N], y = position [m]
constexpr double kTs = 0.01; // [s]
constexpr StateSpace plant{
    .A = Matrix{{0.0, 1.0}, {-1.0, -0.5}},
    .B = Matrix{{0.0}, {1.0}},
    .C = Matrix{{1.0, 0.0}},
};
// An integrator on the position, at most 0.6 N of the command its own, with back-calculation over 50 ms
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1},
    design::IntegralAction{.Q = 80.0},
    design::IntegralLimits{.lower = -0.6, .upper = 0.6},
    design::AntiWindup{.tracking_time = 0.05},
    design::ActuatorLimits{.lower = -1.2, .upper = 1.2}
);
static constinit Law<kRes, float> law; // each tick: u = law.step(y_ref, x);
```

#### Cost

`.Q` weights the Euler-integrated error $\xi \approx \int e\,dt$, and means the same on a continuous plant and on a discrete one. It is a floating-point scalar for one integrator, or an `NI × NI` `Matrix` for `NI` of them. It is not a block of a generic augmented `Q`: `LQRCost`'s `Q`, `R`, and `N` stay the plant's cost, and there is no cross term between `x` and `ξ`. The closed loop still couples the two, so raising `.Q` speeds up the integral action and also moves the regulator's poles. A `.Q` that is not positive definite is refused with `DesignStatus::bad_weights`.

`.integral_max` gives the same weight by Bryson's rule, as `BrysonWeights` does for the plant: the largest acceptable $\xi$ of each integrator, in the error's units times seconds, and $Q = \mathrm{diag}(1/\xi_{max}^2)$. It is a floating-point scalar for one integrator, or a `ColVec` for several: `IntegralAction{.integral_max = 0.004}`. The design is the one of that `.Q`, bit for bit. Give `.Q` or `.integral_max`: both does not compile. A tolerance that is not finite and positive, +∞ included, leaves its integrator unweighted, refused with `DesignStatus::bad_weights`.

#### Outputs

`.outputs` lists the integrated outputs by zero-based index, one integrator each: `IntegralAction{.Q = 80.0, .outputs = {1}}` integrates output 1. Left out, every tracked output is integrated, in order: those of a `TrackedOutputs` beside it, else every output of the plant. A `.Q` whose size is not the number of integrated outputs does not compile, and an output out of range or listed twice is refused with `DesignStatus::bad_index_lists`. The fields it sizes take braces.

Beside a `TrackedOutputs`, the integrators are on every tracked output, in the order of `y_ref`, or on the ones `.outputs` lists. `TrackedOutputs{{0, 1}}, IntegralAction{.Q = 5.0, .outputs = {0}}` integrates output 0 and tracks output 1 in feedforward alone, where a load leaves an offset. With no `TrackedOutputs` and no disturbance model, `.outputs` is itself the list of tracked outputs.

A disturbance model can take the offset off the other tracked outputs. It then lists its own outputs, none of them listed here. An output listed here that is not tracked, or that the model lists too, is refused with `DesignStatus::bad_index_lists`. So is a list of every tracked output in another order than that of `y_ref`, since integrator `i` then reads `y_ref(i)`.

#### Limits and anti-windup

The integrators hold against the `ActuatorLimits` and the `ActuatorRateLimits` with no call to `back_calculate()` (Guide: Limits and anti-windup). Beside this option, `IntegralLimits` bounds the integrators' share of the command, $-K_\xi\,\xi$ per input, and `AntiWindup` picks back-calculation in place of the conditional integration that is the default. A gain whose $(\partial u / \partial \xi)^{+}$ cannot be formed (its SVD does not converge) is refused with `DesignStatus::not_converged`, whichever anti-windup it has.

#### Pairing inputs

`.paired_inputs` pairs each integrator with one input, by zero-based index, each input at most once: `IntegralAction{.Q = Qi, .paired_inputs = {0, 1}}` pairs integrator 0 with input 0 and integrator 1 with input 1. A clamp on an input then holds its own integrator alone, as on a PID. An integrator whose input is free takes its whole step, so a free channel settles with no error while another input stays on its limit with its reference out of reach. The pairing is the usual loop pairing of decentralized control: pair each integrator with the input that moves its output most (the relative gain array, or the plant's own channels). Left out, the clamps go to every integrator through the pseudo-inverse (see Algorithm). An input out of range or listed twice, or one its integrator does not move, is refused with `DesignStatus::bad_index_lists`.

#### Reference

The law also tracks `y_ref` in feedforward, so the integrators carry the loads and what the model misses, not the reference. A `SetpointWeights{.b}` beside this option sets how much of that feedforward the command has. At `b = 0` the law is MATLAB®'s `lqi`.

#### Inside a template, with Clang

Inside a template, Clang (18 to 23 at least) deduces nothing from a `.Q` set to a literal or a constant (llvm/llvm-project#114870). `IntegralAction{.Q = 80.0}` is then an `IntegralAction<>`, and the design does not compile. Declare the option outside the template and pass it in, which works with every field, `.outputs` and `.paired_inputs` included: `constexpr design::IntegralAction kIntegral{.Q = 80.0, .paired_inputs = {1}};`. A `.Q` that depends on the template's arguments deduces where it is. Without a list, naming the type of `.Q` works too: `IntegralAction<double>{.Q = 80.0}`, and with `.integral_max` in its place, `IntegralAction<Unset, 0, double>{.integral_max = 0.004}`: `.Q` left out, no list of outputs, and the type of `.integral_max`. Other options deduced from their fields have the same limitation (Known limitations).

#### Algorithm

Conditional integration decides per input. The step of the integrators pushes the inputs by $(\partial u / \partial \xi)\, T_s e$. Where that push drives an input further past its clamp, it is cut by the amount the command was already past it, down to nothing. A push away from the clamp, or on an input that no clamp cut, is kept whole, so a limit on one input does not hold a channel whose input is free. What the inputs keep goes back to the integrators through $(\partial u / \partial \xi)^{+}$, and a direction of `ξ` that no input sees keeps its whole step.

A command that the error holds on its limit then rests there, and what the integrators already hold is never given up. With every push cut to nothing, `ξ` does not move. With one integrator and one input, the integrator never moves against its error. With several, one may, to keep the push on the free inputs whole. An input held on its limit for good leaves an error on a free channel, the gain's own coupling of the held channel's error: with two channels, $e_1 = -(J_{10}/J_{11})\, e_0$ for $J = \partial u / \partial \xi$. Back-calculation leaves the same error.

Back-calculation moves the integrators by

$$
\xi \leftarrow \xi + T_s\, e + \min\!\left(\tfrac{T_s}{T_t}, 1\right)
   \left(\tfrac{\partial u}{\partial \xi}\right)^{+} \left(u_{\text{applied}} - u_{\text{asked}}\right),
$$

where $T_t$ is the tracking time. The pseudo-inverse spreads the excess over the integrators by least squares, which for one integrator is the PID's back-calculation. A tracking time up to $T_s$ takes back the whole excess each tick, so the integrators track the clamp. A longer one takes back a share of it. The share is capped at 1: a larger one would overshoot the command the actuator can reach, and above 2 it would diverge.

With `.paired_inputs`, conditional integration clips integrator `i`'s step $T_s e_i$ by its input's excess over $J_{ji}$, between 0 and the step, and back-calculation takes that share back from it alone. As on a PID, an integrator never moves against its error, so the other integrators' steps can leave a held input's command past its limit, by their share of it, which it has to come back through when the clamp lets go. A weak pairing, a small $J_{ji}$, still holds its integrator whenever its input is cut, and leaves more of the command to the others. An input paired with no integrator holds none. A move limit's cut is an excess like the actuator's, taken off the same integrator. A handover (`track()`) still preloads the integrators through $(\partial u / \partial \xi)^{+}$, which meets the command it takes over. A pairing whose $J_{ji}$ is at rounding of its row's largest entry is refused.

## Fields

```cpp
design::IntegralAction{.Q = …, .integral_max = …, .outputs = {…}, .paired_inputs = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Q` | `TQ` | Cost weight on the integral state ξ ≈ ∫(`y_ref` − y) dt, positive definite: a scalar for one integrator, a square Matrix for more. |
| `.integral_max` | `TE` | Largest acceptable ξ of each integrator [units of y·s], weighted Q = diag(1/integral_max²): a scalar for one, a `ColVec` for more. |
| `.outputs` | `size_t[NL]` | Zero-based indices of the integrated outputs of y = C·x + D·u, one per integrator (left out: every tracked output, in order). |
| `.paired_inputs` | `size_t[NP]` | Zero-based index of the input paired with each integrator, each input at most once (left out: no pairing). |

## Designs

- `design::state_feedback`

Adds an integrator on each output it lists, `ξ += Ts·(y_ref − Ci·y)` with `y = C·x + D·u`. The law is then an LQI, or an LQGI with a filter. Its list is some of the tracked outputs, or every one when left out. Without a `TrackedOutputs` or a disturbance model, its list is itself the tracked outputs, with `y_ref` in that order (every output when left out). A tracked output that it leaves out gets no integrator, and settles at `y_ref` at any weight of `SetpointWeights` when there is no load. It carries the integrators' cost `.Q` (a matrix with a row and a column per integrator, or a scalar for one), so the `LQRCost` is the same with or without it. With `Poles` or a `Gain`, `.Q` is not read: it only sizes the integrators. The guide says when to use it in place of a `TrackedOutputs` alone (Guide: LQR with TrackedOutputs, or LQI).

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional integration
