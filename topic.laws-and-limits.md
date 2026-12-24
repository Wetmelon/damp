# Laws and limits

How every design deploys, as a Law whose gains and limits are constants of its type, members you retune, or the runtime of a design made at start-up, the Bounds every limit is, and the shapes every law and estimator follows.

Every design returns a result, and every result deploys as a `Law`. `Law<kRes, T>` of a `constexpr` design holds the gains and the limits as constants of its type: they go in flash, the law's RAM is its memory alone (an integral, the last command, an estimate), and each matrix product skips the gain's zeros. A design that failed does not compile where its law is declared. `Law<kRes, T>::Tunable` is the same law with the gains and the limits as members, which `set_gains` and `set_limits` retune on the design's structure, for a tuning menu. A design made at start-up, from a value read at boot, deploys as `Law<kRes, T>::Dense`, the family's runtime on dense members (a `PIDController`, a `StateFeedback`, a `KalmanFilter`), as does a member that a redesign assigns. A declaration deduces the runtime's type; one that cannot, such as the return type of a function that designs at start-up, names what the runtime holds beyond its gains with `Holds`: `PIController<float, Holds::point>` for a PI about an operating point.

A limit is a `Bounds`, a closed interval per channel, `.lower` and `.upper`. The limits come from the design's options (`ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`), `limits()` reads them on every law, as a struct of `Bounds` (a PID's `PIDLimits` are on its command, the command's rate, and its integral), and `set_limits(lim)` sets them on a law that holds them as members, refusing a limit that is not a box (false, nothing changed). The tick returns a command inside the limits, and the law's memory holds against the clamp, so the integral does not wind up. A clamp the law cannot see, such as a driver's current limit, goes back to it with `back_calculate(u_sat)`.

The concepts name the shapes the runtimes follow, for code written once for any law: `SisoController` is `step(r, y)`, `SisoLaw` the whole contract of a single-loop law (limits, `track`, `last_command`, and `valid`), and `HoldsLimits` a law whose limits are set at run time. The Guide covers who owns a law, bumpless handover, and the order of a tick.

## Example

```cpp
// A motor's speed loop at 1 kHz: the current command u [A] in, the speed y [rad/s] out. The PI's gains come
// from a bench test, and the current is clamped to ±10 A, an option of the design. Designed constexpr, the
// law is checked where it is declared: a design that fails does not compile.
constexpr float kTs = 1e-3f; // [s]
constexpr auto  kSpeed = design::pid(design::Parallel{.Kp = 0.05f, .Ki = 2.0f}, kTs, design::ActuatorLimits{.lower = {-10.0f}, .upper = {10.0f}});

// The gains and the limits are constants of the type, in flash: the law's RAM is its integral and its last
// command.
constinit Law<kSpeed, float> speed;

// The same law with the gains and the limits as members, for a tuning menu: set_gains takes a redesign of
// the same structure, and set_limits a box.
constinit Law<kSpeed, float>::Tunable tuned;

// A design made at start-up, from a gain read at boot, runs on the family's runtime on dense members.
Law<kSpeed, float>::Dense from_boot(float kp) {
    return design::pid(design::Parallel{.Kp = kp, .Ki = 40.0f * kp}, kTs, design::ActuatorLimits{.lower = {-10.0f}, .upper = {10.0f}});
}

// Each tick returns a command inside the limits, and the integral holds against the clamp.
float tick(float speed_ref, float speed_meas) { return speed.step(speed_ref, speed_meas); }

// A limit is a Bounds, one interval per channel. limits() reads a law's limits on every law (a PID's are on its
// command, the command's rate, and its integral), and set_limits sets them on a law that holds them as
// members. A box whose ends cross or are not finite is refused: false, and nothing changed.
bool derate(float i_max) {
    auto lim = tuned.limits();
    lim.actuator = {.lower = -i_max, .upper = i_max};
    return tuned.set_limits(lim);
}

// Every single-loop law meets one contract, which code written once for any law can ask for.
static_assert(SisoLaw<Law<kSpeed, float>, float> && HoldsLimits<Law<kSpeed, float>::Tunable>);
```

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Law` | Names the runtime a design deploys as: `Law<kRes, float> law;`. |

## Blocks

| Block | What it does |
| --- | --- |
| Bounds | Holds the closed-interval limits of a state, output, or input vector, one interval per channel. |
| Holds | Names the parts a runtime holds beyond its gains, which its design's options switch on: `PIController<float, Holds::point>`. |
| Concepts: laws and estimators | Names the shapes Damp's runtimes follow: the tick every controller, estimator, and signal source has. |
