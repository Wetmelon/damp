# `DemandLimit`: a cascade limit inside one gain

A state-feedback gain acts on every state at once. A cascade of loops has a point between them, the setpoint the outer loop hands the inner one, where a limit goes: the lean a balancing robot's position loop may ask for, the speed a position loop may ask of a drive. One LQ gain has no such point. A `DemandLimit` reads one inside it and clamps it. This note derives the construction, what it does to the loop, what it costs, and what it does not guarantee.

## The cascade inside a gain

An LQ law is

```math
u = u^* - K z, \qquad z = \begin{bmatrix} x - x^* \\ \xi \end{bmatrix},
```

the deviation of the state from the reference point, then the integrators. Pick one plant state s, and split the other terms into two sets: the outer terms O, which are to ask for s, and the rest R. Row i of the law is

```math
u_i = -K_{is}\, z_s \;-\; \sum_{j \in O} K_{ij}\, z_j \;-\; \sum_{j \in R} K_{ij}\, z_j .
```

Where $`K_{is} \neq 0`$, take $`K_{is}`$ out of the first two sums:

```math
u_i = -K_{is}\,\bigl(z_s - z_{c,i}\bigr) \;-\; \sum_{j \in R} K_{ij}\, z_j,
\qquad z_{c,i} = -\frac{\sum_{j \in O} K_{ij}\, z_j}{K_{is}} .
```

This is an identity, not an approximation: the same law, written as an inner loop on s with gain $`K_{is}`$ tracking the setpoint $`z_{c,i}`$ that the outer terms produce. The terms in R act inside the inner loop (a rate term is its damping). Each input has its own row and so its own setpoint; an input with no gain on s has none.

## The clamp

A `DemandLimit` clamps that setpoint into an interval $`[\ell_-, \ell_+]`$ of $`z_s`$, the deviation of s from its reference:

```math
u_i' = -K_{is}\,\bigl(z_s - \operatorname{sat}(z_{c,i})\bigr) \;-\; \sum_{j \in R} K_{ij}\, z_j
     \;=\; u_i + K_{is}\,\bigl(\operatorname{sat}(z_{c,i}) - z_{c,i}\bigr).
```

Inside the interval $`u' = u`$: the law is the LQ law, exactly. Outside it, only the outer terms' share of the command is bounded, at $`K_{is}\,\ell_\pm`$. The gain on s and the terms in R keep their full stiffness, so the inner loop is as strong as ever while its setpoint is held.

With K split by columns into $`K_{\text{out}}`$ (the columns in O) and $`K_{\text{in}} = K - K_{\text{out}}`$, and $`k_s`$ the column on s, the law is piecewise linear:

```math
u = u^* - K_{\text{in}}\, z + k_s \circ \operatorname{sat}\!\left(\frac{-K_{\text{out}}\, z}{k_s}\right),
```

entry by entry over the inputs.

## The ends are values of the state

The clamp acts on $`z_{c,i}`$, a deviation. The `DemandLimit` a user writes is in the units of the state itself: `.lower` and `.upper` are values of $`x_s`$.

- Without an operating point the model's own origin is the reference of a regulator, so the two are the same number: a lean of ±0.26 rad about upright.
- About an operating point the ends are absolute, as the law's other limits are. On a drive whose point has a speed of 0.3, `.lower = 0.1, .upper = 0.5` lets the position ask for a speed from 0.1 to 0.5.
- The law holds the interval less the point, $`[\ell_- - x_{op,s},\ \ell_+ - x_{op,s}]`$, here ±0.2. It forms it where the limit or the point is set: the design, `set_limits`, `set_operating_point`, and `set_gains(res)`. The tick subtracts nothing.
- `demand_limit()` reports the ends as they were given, and `set_limits` takes them the same way.
- A `constexpr` design's `Law<kRes, T>` holds the shifted interval as a constant of the type.
- The interval is about the reference that holds $`x_s`$ at the point's value. A reference that moves the target of $`x_s`$ itself, a `TrackedOutputs` target or an `x_ref` on s, moves the interval by as much.

## Example: a balancing robot

The state is $`x = [p,\ \dot p,\ \theta,\ \dot\theta]`$, with an integrator ξ on the position error, and the gain one row $`K = [k_p,\ k_v,\ k_\theta,\ k_\omega,\ k_\xi]`$. Take the lean θ as s, and position, speed, and ξ as the outer terms, listed by index (the plant states 0 to 3, then the integrator, 4), a `DemandLimit` among the design's options:

```cpp
design::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}
```

```mermaid
flowchart LR
    O["p, ṗ, ξ: the outer terms"] -->|"θc = −(k_p·p + k_v·ṗ + k_ξ·ξ) / k_θ"| C["clamp θc into ±0.26 rad"]
    C --> I["−k_θ·(θ − θc) − k_ω·θ̇"]
    I --> U["u"]
```

A position error that asks for a lean of 0.5 rad gets 0.26. The robot drives back at the lean it can hold; the lean loop, $`k_\theta`$ and $`k_\omega`$, stays as stiff as the design made it.

## Nested caps on one state

Some laws need a second cap on the same state from part of the outer terms, most often the integrator's share alone. A balancing robot lets position, speed, and the integral ask for a lean of 15° together, and the integral alone 8° of it, so that the integral cannot hold the whole lean against a wall. `DemandLimits` takes the caps in place of the single `DemandLimit`, each on the same state:

```cpp
design::DemandLimits{design::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26},
                     design::DemandLimit{.state = 2, .outer = {4}, .lower = -0.14, .upper = 0.14}}
```

Any two lists are nested, one inside the other, or share no term. The smallest is clamped first, and each clamped share counts in the sum of the cap around it in place of its terms:

```math
\theta_c = \operatorname{sat}_{0.26}\!\left(\frac{-(k_p p + k_v \dot p)}{k_\theta}
+ \operatorname{sat}_{0.14}\!\left(\frac{-k_\xi \xi}{k_\theta}\right)\right).
```

These are Teel's nested saturations (Teel, 1992), read out of the one finished gain. Per input, each cap's own terms (its list less those of the caps inside it) make its share of the demand, and the command moves by $`K_{is}`$ times what the outermost clamps took off, an exact 0 where none binds. On a `constexpr` design's `Law` each cap's own columns are a masked product, and a target folded into the gain on y_ref is split per cap the same way.

An inner cap that binds is a clamp like any other: the law records the command before it, and the integrators hold while integrating would push further into it. Against the alternative, a box on ξ in its own units, $`|\xi| \le |k_\theta| \cdot 0.14 / |k_\xi|`$, which reads the gain and has to be designed twice, the cap states the intent and moves with the weights. The two are not the same tick for tick: the box clamps ξ itself, where the cap clamps ξ's share and holds ξ, which can pass the box's value by a step before it holds.

The design refuses, with `invalid_parameter`, lists that overlap in part, and caps on two states: p asking for v while v asks for θ is a chain of cascades, a larger question. `demand_limit()` returns the caps innermost first, and `set_limits` replaces them whole. A single cap is the `DemandLimit` itself, the same law of the same type, and a design with none pays nothing.

## On the tick

The runtime splits each row of K at the outer terms ([`command`](../inc/damp/controllers/detail/state_feedback_core.hpp)): per input i, $`u_i = u^*_i - (K_{\text{in}} z)_i - o_i`$, with $`o_i = \sum_{j \in O} K_{ij} z_j`$ the outer terms' share, each term of the row once. They ask $`z_{c,i} = -o_i / K_{is}`$ of s, and the command moves by $`K_{is}\,(\operatorname{sat}(z_{c,i}) - z_{c,i})`$, which is 0 where the clamp leaves the setpoint as it is. K itself never changes. An input whose gain on s is rounding, $`|K_{is}| \le 4\varepsilon`$ times its row's largest gain on the limit's terms, is left as it is. Then the command is clamped into its actuator limits.

On a `constexpr` design's `Law<kRes, T>` the split is structure: the outer terms' columns of K and the others are two masked products, $`K_{is}`$ and $`1/K_{is}`$ are constants of the type, and an input that does not act on s has no code for the limit at all. Without a limit there is none. Its `Law<kRes, T>::Tunable` holds the limit as a member that `set_limits` moves, and $`K_{is}`$ and $`1/K_{is}`$ per input, formed where the gain or the limit is set: on a tick the outer terms it picks at run time cost $`N_U (N_X + N_I)`$ more multiply-adds, and no division. `Law<kRes, T>::Dense` holds them the same way, two values per input.

## The integrators

While the clamp holds the setpoint, the outer terms' share of the command no longer grows with them. An integrator among the outer terms would keep integrating a contribution that is thrown away, and unwind it later, with the overshoot of any windup. The law records the command before the clamp; at the next predict, the integrators take the part of their step $`T_s e`$ that each input's excess $`\varepsilon = u^{\text{applied}} - u^{\text{asked}}`$ leaves of its push $`p = (\partial u/\partial\xi)\,T_s e`$: input $`j`$ keeps $`p_j + \varepsilon_j`$ clamped between 0 and $`p_j`$, $`p_j + c_j`$ with the cut $`c_j`$, and what the inputs keep goes back through $`(\partial u/\partial\xi)^{+}`$, $`\Delta\xi = (\partial u/\partial\xi)^{+}(p + c) + N\,T_s e`$, where $`N = I - (\partial u/\partial\xi)^{+}\,\partial u/\partial\xi`$ gives a direction of $`\xi`$ no input sees its whole step (0 when $`\partial u/\partial\xi`$ has full column rank), so with every input held $`\xi`$ does not move. None of an input's push when its command was past its clamp by more than that push, all of it when nothing clamped it or the push pulls the command off the clamp (conditional integration, the default); with one input and one integrator this is, to rounding, $`T_s e + (\partial u/\partial\xi)^{+}\varepsilon`$ clamped between 0 and $`T_s e`$. With a `tracking_time` $`T_t`$ in the `IntegralAction` they integrate as ever and move by $`\min(T_s/T_t, 1)\,(\partial u/\partial\xi)^{+}(u^{\text{applied}} - u^{\text{asked}})`$ instead (back-calculation). The same rule covers the actuator limits and a clamp reported with `back_calculate`.

## Steady state

At the reference, $`z = 0`$, the setpoint asked of s is 0, inside any interval that contains 0: the reference is still an equilibrium. Under a constant disturbance the integrators settle at the value that cancels it, and through the outer columns that value can ask for a lean. A robot holding position on a slope needs one. If the lean it needs is outside the interval, the clamped loop cannot reach the equilibrium: it holds the plant short of its reference. The interval has to contain what the outer terms must carry at a steady state.

## What the clamp does to the loop

Write the saturation as the identity less a dead zone, $`\operatorname{sat}(v) = v - \operatorname{dz}(v)`$, with $`v = -K_{\text{out}} z / k_s`$ entry by entry. The clamped law is the linear one less a dead-zone term:

```math
u = u^* - K z - k_s \circ \operatorname{dz}(v).
```

The closed loop is the LQ closed loop $`A_{\text{cl}} = A - BK`$ with the dead zone fed back through $`-B\operatorname{diag}(k_s)`$:

```math
z_{k+1} = A_{\text{cl}}\, z_k - B \operatorname{diag}(k_s)\, \operatorname{dz}(C_v z_k),
\qquad C_v = -\operatorname{diag}(k_s)^{-1} K_{\text{out}} .
```

That is a Lur'e system: a linear loop with a static nonlinearity in feedback. The dead zone's slope $`\operatorname{dz}(v)/v`$ lies in $`[0, 1)`$. At slope 0 the loop is the LQ design, stable with the margins the design gives it. As the slope goes to 1 (a setpoint far past the limit), $`\operatorname{dz}(v) \to v - \ell_\pm`$ and the outer terms' feedback is replaced by the constant $`K_{is}\,\ell_\pm`$: the plant runs under the inner terms alone, pushed by a bounded force toward the reference.

## Stability

While the clamp does not bind, the loop is the LQ loop, and the design's guarantees hold. While it binds, the gain was never designed for it: the Riccati equation saw no saturation. Nothing in the design certifies the clamped loop, and two things are known.

A global certificate of the usual kind cannot exist for the cases a `DemandLimit` is for. The circle criterion over the sector $`[0, 1]`$, or any quadratic Lyapunov function certified against it, proves the loop stable for every slope in that sector, the slope-1 loop with the outer feedback removed among them. On a balancing robot that loop has no feedback on position: the position mode is an integrator, marginally stable, and the certificate fails. It fails because the test asks for too much, not necessarily because the robot diverges: with the lean bounded but kept, the outer terms still push it back. Whether they always bring it back is not settled by a sector test.

A regional certificate can exist. Where $`|v_i| \le \bar v`$, the dead zone's slope is at most $`\sigma = 1 - \ell / \bar v`$, with $`\ell = \min(-\ell_-, \ell_+)`$, so inside that region the loop never loses more than the fraction σ of its outer feedback. The generalized sector condition then gives a level set of a quadratic Lyapunov function inside which every trajectory converges. With the design's own Riccati solution S as that function, for one input acting on s, the S-procedure multiplier can be eliminated in closed form. With $`M = S - A_{\text{cl}}^{\mathsf T} S A_{\text{cl}}`$ (the LQ stage cost on the closed loop, $`M \succ 0`$ when it is positive definite), $`b = -A_{\text{cl}}^{\mathsf T} S B k_s`$, $`c = C_v^{\mathsf T}`$, and

```math
c_0 = k_s^2\, B^{\mathsf T} S B + b^{\mathsf T} M^{-1} b,
\qquad \beta = c^{\mathsf T} M^{-1} b, \qquad c_2 = c^{\mathsf T} M^{-1} c,
```

the Lyapunov difference of $`V = z^{\mathsf T} S z`$ is negative for every dead-zone slope up to

```math
\sigma_{\max} = \frac{1}{\beta + \sqrt{c_0\, c_2}} .
```

Then $`\bar v = \ell / (1 - \sigma_{\max})`$, and the largest level set inside $`|C_v z| \le \bar v`$,

```math
\mathcal{E} = \{\, z : z^{\mathsf T} S z \le c^\star \,\},
\qquad c^\star = \frac{\bar v^{\,2}}{C_v S^{-1} C_v^{\mathsf T}},
```

is invariant, and every trajectory that starts in it converges to the reference. A $`\sigma_{\max} \ge 1`$ would certify the clamp globally. Damp does not compute this yet. Its limits: S is not chosen for the clamped loop, so the true region of attraction is larger than $`\mathcal{E}`$; with several inputs acting on s the closed form needs one multiplier shared between them, more conservative still, and an LMI otherwise; and the integrators' hold or back-calculation and the actuator limits are other nonlinearities, outside the model as written.

## The actuator limit is a different clamp

A `DemandLimit` bounds a setpoint; the `ActuatorLimits` bound the command. On a plant with a mode that is unstable on its own, a command on its limit is the worse failure: the inner terms, the only feedback that stabilizes that mode, are cut along with the rest, and the mode can run away. A `DemandLimit` makes that rarer, because the outer terms ask for less, but it does not keep the command inside its actuator limits: the inner terms alone can still exceed it.

Glattfelder & Schaufelberger (2005) meet the same failure on an inverted pendulum driven by an electro-hydraulic actuator, and trace it to the inclination references the speed loop asks for. They keep the command off the actuator's limits by override control. The command is made a second controlled variable, to be held inside a band a margin short of the actuator's limits. A second controller regulates it at the band's edge, and min/max selectors pass whichever command is the more restrictive. Each path closes its own inclination loop, so a stabilizing loop is always closed, and with the margin the actuator never reaches its stops. They show that this widens the region the loop recovers from, where anti-windup alone cannot.

## Related work

Each part of the construction is published; the combination, one finished optimal gain read as a cascade and clamped per input with the integrators held against it, was not found in the work below.

| Work | What it does | How it differs |
| --- | --- | --- |
| Glattfelder & Schaufelberger, [*Antiwindup and override control for exponentially unstable systems with actuator constraints*](https://skoge.folk.ntnu.no/prost/proceedings/ifac2005/Fullpapers/02398.pdf), 16th IFAC World Congress, 2005 | Reads a pole-placed state feedback with integral action on an inverted pendulum as the equivalent cascade, speed → inclination → actuator (§4), and traces the loss of stability to excessive inclination references from the speed controller (§5.1). Certified with the circle and Popov tests | Bounds the actuator signal with override selectors; does not clamp the inclination reference |
| Ghignoni, Invernizzi & Lovera, [*Fixed-dynamics antiwindup design: application to pitch-limited position control of multirotor UAVs*](https://re.public.polimi.it/handle/11311/1156321), IEEE Trans. Control Systems Technology, 2021 | Saturates the pitch setpoint a multirotor's outer position loop asks for, with an anti-windup compensator synthesized on generalized sector conditions, for open-loop unstable plants | An explicit cascade of separate loops, and a synthesized compensator in place of conditional integration |
| Teel, *Global stabilization and restricted tracking for multiple integrators with bounded controls*, Systems & Control Letters 18(3), 1992 | Nested saturations: clamps the intermediate control of a chain of integrators, with gains chosen so the saturated loop is globally stable | The saturations are part of the design, and the law is not an optimal gain |
| Tarbouriech, Prieur & Gomes da Silva, *Stability analysis and stabilization of systems presenting nested saturations*, IEEE TAC 51(8), 2006 | Treats saturations inside a feedback as dead zones, with a generalized sector condition and LMIs for a region of attraction | The analysis a certificate of a `DemandLimit` would use; no cascade reading of a gain |
| Farrell, Polycarpou, Sharma & Dong, *Command filtered backstepping*, IEEE TAC 54(6), 2009 | Limits the magnitude of virtual controls (commanded intermediate states) in backstepping, with compensated tracking errors | Nonlinear backstepping, designed with the limits |
| Garone, Di Cairano & Kolmanovsky, *Reference and command governors for systems with constraints*, Automatica 75, 2017 | Shapes the external reference of a stabilized loop so state constraints hold, with a guarantee | Acts on the reference outside the law, not on a setpoint inside the gain |

A bound on the state itself, with a guarantee, is a `StateLimits` on `design::mpc` or an `ActionGovernor` around the law. A `DemandLimit` bounds what the outer terms ask, which no law without a prediction can turn into a bound on the state.
