# InputDelay

Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts).

Header <damp/systems/discretization.hpp>, Kind design::kind::InputDelay, Category Delays

## Description

The delay states hold the inputs already sent, `v(k−1) ... v(k−N)`. `discretize(sys, Ts, design::InputDelay<N>{θ})` returns the model with them, and you design on it like any other. `InputDelay{θ}` is `N = 1`.

`seconds` is one delay for every input, or a `ColVec<NU>` with one per input. For example, `InputDelay<3, ColVec<2>>{{0.012, 0.025}}` holds a 12 ms and a 25 ms actuator in three delay states. A `ColVec` of another size does not compile. A delay that is negative, not finite, or longer than `N * Ts` is refused with `DesignStatus::invalid_parameter`, by `discretize` and by every design that takes it. `N` sizes the model and the delays are values, so the model's type is the same for any delay up to `N * Ts`, including one measured at start-up.

Every input gets `N` delay states, enough for the longest delay. A shorter one leaves its last delay states unread. Each delay state is a state of every matrix the law runs on. The `Law` of a `constexpr` design holds those matrices as constants, so a delay state costs only its nonzero terms. A runtime that holds its matrices pays for every state: `(NX + N * NU)²` per tick for a filter's products, and more for a recursive `KalmanFilter`. For many samples of dead time, sample slower or, for a single loop, use a `SmithPredictor`.

A design takes this as a trailing option in its form with `Ts`, because the delay is sampled with the plant. With a discrete plant it does not compile: design on the model that `discretize` returns. The cost and the noise stay the plant's, as without the delay. An `InputDisturbance` adds to `u`, so it reaches the plant through the delay states. For a load on the plant itself, which acts at once, use `CustomDisturbance{.Bd = sys.B, .Cd = sys.D}` or a `PlantDisturbance`.

## Fields

```cpp
design::InputDelay{.seconds = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.seconds` | `S` | Delay θ between a command and the plant receiving it [s], 0 ≤ θ ≤ N·Ts, for every input or per input (default 0). |

## Designs

- `design::close_loop`

The delay of the plant's input. It can be the one the inner law was designed with or a different one.

- `design::kalman`

The filter is on the model `discretize(sys, Ts, delay)`: the plant, then the delay states v(k−1) … v(k−N) of the inputs still on their way. The process noise acts on the plant and not through the delay, so Q_d is the plant's over the period, the delay states take none, and G is [I; 0]. The filter carries the delay states exactly: predict shifts the applied input in, their covariance is zero, and no reading moves them. An `InputDisturbance` is the exception: d adds to u on its way through them, so the readings correct them.

- `design::mhe`

The delay states v(k−1) … v(k−N) are the inputs applied over the last N periods, known exactly. The runtime holds them and shifts in the input of each predict. The window reads them as inputs and does not estimate them, so the QP has the size and the conditioning of the plant's without the delay, and deploys in float as that one does.

- `design::mpc`

The output cost is integrated exactly over each period, with the plant holding the older command until each input's switch. An MPC on the measured state takes the plant's state, `update(x)`, and holds the delay states itself, from the input `back_calculate()` recorded or else its own command. A filter carries them, as `design::kalman` with the same delay does. No decision can change the first outputs of the horizon, so a longer delay needs a longer `NP`.

- `design::observer`

The filter is on `discretize(plant, Ts, design::InputDelay<N>{θ})`: the plant, then the delay states v(k−1) … v(k−N) of the inputs still on their way. A Kalman or placed M is zero on their rows, as predict shifts the applied input in and the readings do not correct it, and their error poles are at 0. With an `InputDisturbance` those rows carry the correction of d. A given M has a row for each delay state, used as given.

- `design::output_inverse`

The model's state becomes `[x; v(k−1); …; v(k−N)]`, and `x*` includes the inputs still on their way. Each relative degree grows by the whole samples of the delay, `⌊θ / Ts⌋`, and `NP` must cover them. A fraction of a sample splits each input over two periods, which moves the zeros and can put one outside the unit circle: `1 / ((s + 1)(s + 2))` delayed half a sample at `Ts = 0.125` has one. The preview solves it as any other.

- `design::smith_predictor` its `delay` argument

- `design::state_feedback`

The cost is discretized exactly on the delayed model. A law on the measured state holds the commands still on their way. A filter carries them in its model.

- `design::state_feedforward`

The model's state becomes `[x; v(k−1); …; v(k−N)]`, the plant's state and then the inputs already sent. The reference `x*` therefore includes the inputs still on their way, and the feedforward moves that whole state along it. The `B` of this model has full column rank whatever the plant's `B` is, because each input loads its own delay state. About an operating point, the reference for each delay state at rest is `u_op`.
