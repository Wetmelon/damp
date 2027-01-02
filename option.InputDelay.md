# InputDelay

Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

Header <damp/systems/discretization.hpp>, Kind design::kind::InputDelay, Category Delays and filters in the loop

## Description

The delay states hold the inputs already sent, `v(k−1) ... v(k−N)`. `discretize(sys, Ts, design::InputDelay<N>{θ})` returns the model with them, and you design on it like any other. `InputDelay{θ}` is `N = 1`. A loop ticked in a PWM interrupt, whose command takes effect at the next period, waits one `Ts` for its computation: `InputDelay{kTs}`. The hold adds half a period more, 1.5 `Ts` in all, and every design counts the hold itself, from the `Ts` it is given: leave it out of θ.

```cpp
// A DC motor: x = [angle, speed], u = voltage, y = angle
constexpr double kTs = 0.001; // [s]
constexpr StateSpace motor{
    .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
    .B = Matrix{{0.0}, {200.0}},
    .C = Matrix{{1.0, 0.0}},
};
// An LQI ticked in the PWM's interrupt: its voltage takes effect at the next period
constexpr auto kLqi = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
                                              design::IntegralAction{.Q = 1000.0}, design::InputDelay{kTs});

static constinit Law<kLqi, float> law;
float motor_tick(float angle_ref, const ColVec<2, float>& x) {
    return law.step(angle_ref, x); // the plant's state alone: the law holds the commands on their way
}
```

`seconds` is one delay for every input, or a `ColVec<NU>` with one per input. For example, `InputDelay<3, ColVec<2>>{{0.012, 0.025}}` holds a 12 ms and a 25 ms actuator in three delay states. A `ColVec` of another size does not compile. A delay that is negative, not finite, or longer than `N * Ts` is refused with `DesignStatus::invalid_parameter`, by `discretize` and by every design that takes it. `N` sizes the model and the delays are values, so the model's type is the same for any delay up to `N * Ts`, including one measured at start-up.

Every input gets `N` delay states, enough for the longest delay. A shorter one leaves its last delay states unread. Each delay state is a state of every matrix the law runs on. The `Law` of a `constexpr` design holds those matrices as constants, so a delay state costs only its nonzero terms. A runtime that holds its matrices pays for every state: `(NX + N * NU)²` per tick for a filter's products, and more for a recursive `KalmanFilter`. For many samples of dead time, sample slower or, for a single loop, use a `SmithPredictor`. The guide lists every design that takes it (Guide: Delays).

A design takes this as a trailing option in its form with `Ts`, because the delay is sampled with the plant. With a discrete plant it does not compile: design on the model that `discretize` returns. The cost and the noise stay the plant's, as without the delay. An `InputDisturbance` adds to `u`, so it reaches the plant through the delay states. For a load on the plant itself, which acts at once, use `CustomDisturbance{.Bd = sys.B, .Cd = sys.D}` or a `PlantDisturbance`.

`design::pid` takes it as the loop's delay, and its law holds no delay states: the delay is in the design's fit and its certificate only. `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`. A sampled simulation (`sim::simulate_sampled` and its siblings) takes it as the time from a tick's reading to its command reaching the plant.

Note

Compare with MATLAB®'s `InputDelay` and `ioDelay` properties of a model, which `absorbDelay` turns into delay states as `discretize` does here.

## Fields

```cpp
design::InputDelay{.seconds = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.seconds` | `S` | Delay θ between a command and the plant receiving it [s], 0 ≤ θ ≤ N·Ts, for every input or per input (default 0). |

## Example call

```cpp
constexpr auto kRes = design::smith_predictor(model, kTs, design::InputDelay{.seconds = …}, primary);
```

## Designs

- `design::adrc`

`adrc<NX>(spec, Ts, opts...)`: Designs the law on the chain whose input arrives θ late. The observer carries the commands still on their way, its poles on them at 0.

`adrc(plant, Ts, spec, opts...)`: Designs the law on the chain whose input arrives θ late, and certifies it on the plant behind the same delay.

- `design::close_loop`

The delay of the plant's input. It can be the one the inner law was designed with or a different one.

- `design::kalman`

The filter is on the model `discretize(sys, Ts, delay)`: the plant, then the delay states v(k−1) … v(k−N) of the inputs still on their way. The process noise acts on the plant and not through the delay, so Q_d is the plant's over the period, the delay states take none, and G is [I; 0]. The filter carries the delay states exactly: predict shifts the applied input in, their covariance is zero, and no reading moves them. An `InputDisturbance` is the exception: d adds to u on its way through them, so the readings correct them.

- `design::lag`

On a continuous plant alone, the loop's delay θ in seconds, the design's alone: the law holds no delay states. The gain is fitted and the loop certified on the plant sampled with the delay. A design without a plant, or on a discrete one, refuses it at compile time.

- `design::lead`

On a continuous plant alone, the loop's delay θ in seconds, the design's alone: the law holds no delay states. The gain is fitted and the loop certified on the plant sampled with the delay. A design without a plant, or on a discrete one, refuses it at compile time.

- `design::lead_lag`

On a continuous plant alone, the loop's delay θ in seconds, the design's alone: the law holds no delay states. The gain is fitted and the loop certified on the plant sampled with the delay. Give what comes on top of the hold, which the design counts itself: `InputDelay{kTs}` for a loop ticked in a PWM interrupt. A design without a plant, or on a discrete one, refuses it at compile time.

- `design::loop_margins`

- `design::mhe`

The delay states v(k−1) … v(k−N) are the inputs applied over the last N periods, known exactly. The runtime holds them and shifts in the input of each predict. The window reads them as inputs and does not estimate them, so the QP has the size and the conditioning of the plant's without the delay, and deploys in float as that one does.

- `design::mpc`

The output cost is integrated exactly over each period, with the plant holding the older command until each input's switch. An MPC on the measured state takes the plant's state, `update(x)`, and holds the delay states itself, from the input `back_calculate()` recorded or else its own command. A filter carries them, as `design::kalman` with the same delay does. No decision can change the first outputs of the horizon, so a longer delay needs a longer `NP`.

- `design::observer`

The filter is on `discretize(plant, Ts, design::InputDelay<N>{θ})`: the plant, then the delay states v(k−1) … v(k−N) of the inputs still on their way. A Kalman or placed M is zero on their rows, as predict shifts the applied input in and the readings do not correct it, and their error poles are at 0. With an `InputDisturbance` those rows carry the correction of d. A given M has a row for each delay state, used as given.

- `design::output_inverse`

The model's state becomes `[x; v(k−1); …; v(k−N)]`, and `x*` includes the inputs still on their way. Each relative degree grows by the whole samples of the delay, `⌊θ / Ts⌋`, and `NP` must cover them. A fraction of a sample splits each input over two periods, which moves the zeros and can put one outside the unit circle: `1 / ((s + 1)(s + 2))` delayed half a sample at `Ts = 0.125` has one. The preview solves it as any other.

- `design::pid`

The loop's delay θ in seconds, the design's alone: the law holds no delay states and costs nothing more. `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`. `LoopShape` fits and certifies the loop on the plant sampled with the delay. Give what comes on top of the hold, which the design counts itself: `InputDelay{kTs}` for a loop ticked in a PWM interrupt, whose command takes effect at the next period. A relay test's `Ultimate`, which was measured through the delay, `PolePlacement`, and `Poles` refuse it at compile time, and so does an `OutputDelay`, with a message that names `InputDelay`.

- `design::smith_predictor` its `delay` argument

- `design::state_feedback`

The cost is discretized exactly on the delayed model. A law on the measured state holds the commands still on their way. A filter carries them in its model (Guide: Delays).

- `design::state_feedforward`

The model's state becomes `[x; v(k−1); …; v(k−N)]`, the plant's state and then the inputs already sent. The reference `x*` therefore includes the inputs still on their way, and the feedforward moves that whole state along it. The `B` of this model has full column rank whatever the plant's `B` is, because each input loads its own delay state. About an operating point, the reference for each delay state at rest is `u_op`.

## Simulations

`sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti`.
