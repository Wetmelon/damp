# OutputDelay

Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

Header <damp/systems/discretization.hpp>, Kind design::kind::OutputDelay, Category Delays and filters in the loop

## Description

The reading that arrives at sample k is y(t_k − θ), with 0 ≤ θ ≤ N·Ts. A sensor that reports late (a camera pipeline, a GPS fix, a reading over a bus, a sensor's own filter) is a plant whose output is delayed. Each delay state holds a reading already taken, and the model's `y` is the one that arrives now. A filter designed on that model estimates the current state from the late readings. `discretize(sys, Ts, design::OutputDelay<N>{θ})` returns the model, and you design on it like any other. `OutputDelay{θ}` is `N = 1`.

`seconds` is one delay for every output, or a `ColVec<NY>` with one per output. For example, `OutputDelay<2, ColVec<2>>{{0.0, 0.015}}` reads an encoder at once and a camera 15 ms late. Every output gets `N` delay states, enough for the longest delay. As with `InputDelay`, `N` sizes the model and the delays are values. A `ColVec` of another size does not compile, and a delay that is negative, not finite, or longer than `N * Ts` is refused with `DesignStatus::invalid_parameter`.

A design takes this as a trailing option in its form with `Ts`, as in `design::kalman(plant, Ts, noise, design::OutputDelay<2>{0.015})`, which designs the filter on this model with its noise exact. The filter carries the readings already taken in its delay states. `update(y)` takes each reading as it arrives, and the estimate is the current state. `design::state_feedback` and `design::mpc` take it beside a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`). Without one it does not compile. The guide lists every design that takes it (Guide: Delays).

```cpp
// A DC motor: x = [angle, speed], u = voltage, y = angle, read by a camera 1.5 ms late
constexpr double kTs = 0.001; // [s]
constexpr StateSpace motor{
    .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
    .B = Matrix{{0.0}, {200.0}},
    .C = Matrix{{1.0, 0.0}},
};
static constexpr auto kKf = design::kalman(motor, kTs, design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-6},
                                        design::OutputDelay<2>{1.5 * kTs});
static constinit Law<kKf, float> kf;
ColVec<2, float> motor_tick(float volts, float angle) {
    kf.predict(ColVec{volts});
    kf.update(ColVec{angle}); // the reading taken 1.5 ms ago
    const auto x = kf.state(); // [angle, speed] now, then the readings on their way
    return ColVec{x[0], x[1]};
}
```

Note

Compare with MATLAB®'s `OutputDelay` property of a model.

## Fields

```cpp
design::OutputDelay{.seconds = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.seconds` | `S` | Age θ of the reading that arrives at a sample [s], 0 ≤ θ ≤ N·Ts, for every output or per output (default 0). |

## Designs

- `design::adrc`

`adrc<NX>(spec, Ts, opts...)`: Designs the observer on readings that arrive θ late.

`adrc(plant, Ts, spec, opts...)`: Designs the observer on readings that arrive θ late, and certifies the law on the plant whose readings do.

- `design::close_loop`

The delay of the plant's readings, including those the outer law reads.

- `design::kalman`

The filter is on the model `discretize(sys, Ts, OutputDelay)`, or `discretize(sys, Ts, InputDelay, OutputDelay)` with both: the plant, the input's delay states, then M delay states per output, which hold the readings already taken. The noise is exact on that model (Van Loan), with G = I. A reading taken s seconds into the period holds the process noise up to then, $C Q(s) C^\top$, and its covariance with the state at the period's end is $e^{A (T_s - s)} Q(s) C^\top$. A reading taken at a sample holds none. The measurement noise is on the reading as it arrives. An `InputDisturbance` adds to u, which the model carries into the late readings. The d of another disturbance model is a state of the plant held over the period, so each reading holds d as it was when the reading was taken: what the plant moved under it until then, C_d·d, and in the noise its walk up to then. The model, d last, is the delayed discretization of `[A, B_d; 0, 0]`, read through `[C, C_d]`.

- `design::loop_margins`

- `design::mhe`

The window reads each late reading at the window state it was taken at. A delay of any length therefore deploys in float, and one longer than a sample adds nothing more to the QP. The window must hold the delay, NH ≥ N, else it does not compile. Readings with correlated noise that are taken at different samples and arrive together are weighted as independent. After a restart the readings taken before the first sample are not used, so the estimate differs from that of a Kalman filter started at the same state. That transient decays with the filter's poles.

- `design::mpc`

The filter and the target are those of `design::observer` (`design::kalman` for a noise) on the same delays. The late readings' delay states are in the filter alone, and the QP's model and weights are the same as without the delay.

- `design::observer`

For placed poles, the error poles of its delay states are at 0 too, as Jordan chains where there are more of them than readings.

- `design::state_feedback`

The filter is that of `design::observer(plant, Ts, spec, …, design::OutputDelay<M>{θ})`. The gain is the plant's (the input-delayed plant's with an `InputDelay` too) and reads none of the late readings' delay states. The target holds those states at the steady output. The integrators of an LQGI integrate the late reading, so they agree with the gain's model at a steady state and not in a transient.
