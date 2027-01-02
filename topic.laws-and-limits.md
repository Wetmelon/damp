# Laws and limits

How a design becomes the object your firmware ticks, with its gains fixed in flash, tuned in RAM, or designed on the target, and how its limits work.

## Overview

Every design function returns a result: the gains, the limits, and whether the design worked. `Law` turns that result into the object your firmware ticks. There are three kinds, and they differ in where the gains are:

| What you want | What to write | Where the gains are |
| --- | --- | --- |
| Gains that are fixed when you compile | `Law<kRes, float>` | In flash. A design that failed does not compile |
| Gains and limits to tune while it runs | `Law<kRes, float>::Tunable` | In RAM, changed with `set_gains` and `set_limits` |
| A design made on the target, such as from a value read at boot | `Law<kRes, float>::Dense` | In RAM, assigned from the design's result |

With fixed gains, the only RAM is the law's own memory, such as an integral, the last command, or an estimate, and a zero in a gain matrix costs nothing.

A limit is an option of the design, such as `ActuatorLimits{.lower = -10.0, .upper = 10.0}`. The command never leaves it, and the integral does not wind up against it. If something after the law cuts the command further, such as a driver's current limit, tell the law what the plant got with `back_calculate(u_sat)`.

To change a limit while the law runs, give a `::Tunable` or a `::Dense` law the same option: `law.set_limits(design::ActuatorLimits{.lower = -5.0f, .upper = 5.0f})`. Its other limits stay as they are. A limit that makes no sense, such as a lower end above the upper one, returns false and changes nothing. `actuator_limits()` reads the limit in force. It is a `Bounds`: a lower and an upper end for each channel.

Cascade control covers what goes around a law and runs with it as one `Law`, Adaptive control the laws whose gains move while they run, and Stability margins how far a loop is from its limit.

Two pages are for writing C++ types yourself, which most programs never do. `Holds` is for a function that returns a controller, and the concepts are for code of yours that takes any controller: `SISOController` has `step(r, y)`, `SISOLaw` adds the limits, `track`, `last_command`, and `valid`, and `HoldsLimits` is a law whose limits change while it runs. The Guide covers who owns a law, bumpless handover, and the order of a tick.

## Example

```cpp
// A motor's speed loop at 1 kHz: the current command u [A] in, the speed y [rad/s] out. The PI's gains come
// from a bench test, and the current is clamped to ±10 A, an option of the design. Designed constexpr, the
// law is checked where it is declared: a design that fails does not compile.
constexpr float kTs = 1e-3f; // [s]
constexpr auto  kSpeed = design::pid(
    design::Parallel{.Kp = 0.05f, .Ki = 2.0f}, kTs, design::ActuatorLimits{.lower = {-10.0f}, .upper = {10.0f}}
);

// The gains and the limits are constants of the type, in flash: the law's RAM is its integral and its last
// command.
constinit Law<kSpeed, float> speed;

// The same law with the gains and the limits as members, for a tuning menu: set_gains takes a redesign of
// the same structure, and set_limits a box.
constinit Law<kSpeed, float>::Tunable tuned;

// A design made at start-up, from a gain read at boot, runs on the family's runtime on dense members.
Law<kSpeed, float>::Dense from_boot(float kp) {
    return design::pid(
        design::Parallel{.Kp = kp, .Ki = 40.0f * kp}, kTs, design::ActuatorLimits{.lower = {-10.0f}, .upper = {10.0f}}
    );
}

// The bench's step test fits the speed's response to a step of current: 20 rad/s per A, a time constant of
// 50 ms, and 1.5 ms of dead time. The loop's margins on it are checked where the law is built, the dead time
// exact: a retune that erodes them fails the build.
constexpr auto kMotor = design::FOPDT{.K = 20.0f, .L = 1.5e-3f, .tau = 0.05f};
constexpr auto kMargins = design::loop_margins(kMotor, kSpeed);
static_assert(kMargins.phase_margin > 45.0f && kMargins.gain_margin_db > 6.0f);

// Each tick returns a command inside the limits, and the integral holds against the clamp.
float tick(float speed_ref, float speed_meas) { return speed.step(speed_ref, speed_meas); }

// A limit is set at run time as the option that the design took, on a law that holds its limits as members, and the
// other limits stay. A box whose ends cross or are not finite is refused: false, and nothing changed.
// tuned.actuator_limits() reads it back.
bool derate(float i_max) { return tuned.set_limits(design::ActuatorLimits{.lower = -i_max, .upper = i_max}); }

// Every single-loop law meets one contract, which code written once for any law can ask for.
static_assert(SISOLaw<Law<kSpeed, float>, float> && HoldsLimits<Law<kSpeed, float>::Tunable>);
```

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Law` | Turns a design into the object that your firmware ticks: `Law<kRes, float> law;`. |

## Blocks

| Block | What it does |
| --- | --- |
| Bounds | Gives a lower and an upper limit for each entry of a vector. |

## C++ types

| Page | What it does |
| --- | --- |
| Holds | Says in a controller's C++ type which optional features it has, for the rare place where you write the type out yourself. |
| Concepts: laws and estimators | Lists the functions that every controller, estimator, and signal source has, as C++ concepts, for code of yours that takes any of them. |
