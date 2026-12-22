State feedback is where to go when one PID per loop is not enough: a plant with several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum or a balancer. One call designs the law, `design::state_feedback(plant, kTs, spec, options...)`, from a continuous `StateSpace` and a sample time. It deploys as `static constinit Law<kRes, float> law;` and ticks with `law.step(y_ref, m)` each period.

The spec sets the gain:

| What you have | Spec |
| --- | --- |
| Weights on the states and the inputs | `LQRCost{.Q, .R}` |
| The largest acceptable value of each state and input, in their units | `BrysonWeights{.x_max, .u_max}` |
| Closed-loop poles to place | `Poles` or `JordanPoles` |
| A gain you already have | `Gain{.K}` |

The options pick the kind of law:

| What you measure and want | Options | Law |
| --- | --- | --- |
| Every state, regulated to 0 | None | LQR |
| Every state, and outputs held at `y_ref` where the model is exact | `TrackedOutputs` | LQR |
| Every state, and outputs held at `y_ref` under a constant load or model error | `IntegralAction` | LQI |
| Some outputs only | A `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`: a filter estimates the state | LQG |
| Some outputs only, held at `y_ref` under a constant load | A filter, with an `IntegralAction` | LQGI |
| The same, without integrators | A filter, with a disturbance model such as `InputDisturbance`: the law cancels the load it estimates | LQG with a disturbance model |

`StateFeedback` is the one runtime of every kind, and `LQR`, `LQI`, `LQG`, and `LQGI` are its names for each. The [Guide](guide.html#lqr-with-trackedoutputs-or-lqi) compares the three ways to hold `y_ref`, and its [table of state-space laws](guide.html#state-space-laws) lists what each kind reads and limits. The filter's noise and poles are those of [Kalman filters and observers](topic.kalman-filters-and-observers.html).

Every kind takes the same limits and delays as options: `ActuatorLimits`, `ActuatorRateLimits`, and a `DemandLimit` on what the outer terms ask of one state, and `InputDelay` or `OutputDelay` for a plant whose command or reading arrives late. The law clamps into its limits and its integrators hold against the clamp ([Limits and anti-windup](guide.html#limits-and-anti-windup)).

The rest of the topic feeds a law and builds on it:

| What you want | What to use |
| --- | --- |
| The input that moves the model along a state trajectory, for a law's `x_ref` and `u_ref` | [`design::state_feedforward`](design.state_feedforward.html), in the [trajectory feedforward example](https://github.com/Wetmelon/damp/tree/main/examples/control/trajectory_feedforward) |
| The state and the input that make the outputs follow a previewed reference | [`design::output_inverse`](design.output_inverse.html), in the same example |
| An outer law designed on a closed inner loop, as in a cascade | [`design::close_loop`](design.close_loop.html), in the [servo cascade example](https://github.com/Wetmelon/damp/tree/main/examples/control/servo_cascade): a position LQGI on a motor's closed current loop |
| Two SISO laws run as a cascade, at one period or with the inner one several times per outer tick | [`Cascade`](runtime.Cascade.html), with `InnerTicks` |
| The weights per step of a continuous cost, the ones a design at `Ts` uses | [`design::discretize_lqr_cost`](design.discretize_lqr_cost.html) |
