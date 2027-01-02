# API at a glance

Every design function, the options they share, and the calls you make while the controller runs, on one page.

## The shape

A controller, an estimator, or a filter takes three steps: design it, deploy it, and call it every sample.

```cpp
constexpr double     kTs = 0.01; // [s]
constexpr StateSpace plant{.A = {{0.0, 1.0}, {-1.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};

// 1. Design it, in the compiler
static constexpr auto kLqi = design::state_feedback(plant, kTs, // the plant and the sample time
    design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1},            // the spec
    design::IntegralAction{.Q = 80.0},                          // the options
    design::ActuatorLimits{.lower = -1.2, .upper = 1.2});

// 2. Deploy it: in float, with its gains in flash
static constinit Law<kLqi, float> lqi;

// 3. Call it every kTs, from a timer interrupt: u = lqi.step(y_ref, x);
```

- **The plant** comes first: a `StateSpace`, or your own equations through `design::linearize`. A PID also takes a `TransferFunction` or a step test's `FOPDT`, and some designs take no plant.
- **`Ts`** is the sample time in seconds. Give it with a continuous plant, and the design samples the plant, the cost, and the noise itself. A call with `[Ts,]` in brackets also takes a plant you have sampled, without it.
- **The spec** says what you want: a cost, poles, a tuning rule, a noise, or gains you already have.
- **The options**, `opts...`, are everything else, such as limits, integral action, and delays. Give them in any order, one of each kind at most. One that the design doesn't take is a compile error that names the designs that do.

## Design functions

These are in `damp::design`, and the runtimes, the objects you call every sample, are in `damp`. They come with `damp/control.hpp`, all but the trajectories and the robot kinematics: those come with `damp/motion_pack.hpp`, and their runtimes are in `damp::trajectory` and `damp::kinematics`. The power pack, `damp/power_pack.hpp`, has the models and the duty maps of DC-DC converters, the modulation of two-level and three-level inverters, and their thermal models, and the motor pack, `damp/motor/`, has models of motors, an observer of the angle without a sensor, the currents for a torque, and field-oriented control, each header included by name.

- `state_feedback` designs every LQ controller. On its own it is an LQR, with an `IntegralAction` an LQI, with a filter (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`) an LQG, and with both an LQGI.
- The extended and the unscented Kalman filters have no design function. Build one from its model: `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, opts...};`.

{designs}

## Main options

These are the limits, and every option that designs of several topics take. Each has one name and one meaning on all of them. An option that only one topic's designs take, such as an `IntegralAction`, is on that topic's page, and [Options](https://wetmelon.github.io/damp/options.html) has them all.

{options}

## Deploying a design

| Type | Gains and limits | For |
| --- | --- | --- |
| `Law<kRes, float>` | Constants, in flash | A `constexpr` design that stays as it is |
| `Law<kRes, float>::Tunable` | In RAM | Gains and limits that you change while it runs |
| `Law<kRes, float>::Dense` | In RAM, with room for any design of the same size | A design made at startup, or made again while it runs |

- A `constexpr` design that fails does not compile as a `Law`.
- For a design made at startup, check `res.success` before the first tick. `res.status` says what went wrong.
- Nothing throws or stops the program. A controller built from a failed design sends 0, and an MPC holds its input.

## Calls on each sample

| What runs | Call |
| --- | --- |
| A single-loop controller | `u = law.step(r, y)` |
| State feedback or MPC that regulates to 0 | `u = law.step(m)`, where `m` is the measured state, or the readings where the design has a filter |
| State feedback or MPC with a reference | `u = law.step(y_ref, m)` |
| The same, with a disturbance you measure | `u = law.step(y_ref, d, m)` |
| A cascade | `u = law.step(r, m_outer, m_inner)`, at the inner loop's rate |
| A Kalman filter or an observer | `kf.update(y)`, then `kf.state()`, then `kf.predict(u)` with the input you applied |
| A filter | `y = filter.step(x)` |
| A test signal | `u = signal.step()`, until `signal.done()` |

## Calls now and then

| Call | What it does |
| --- | --- |
| `law.set_limits(opts...)` | Changes the limits you give, as the options that the design took |
| `law.set_gains(res)` | Installs another design, and keeps the limits and the state |
| `law.set_operating_point(op)` | Moves the point that the plant was linearized about |
| `law.back_calculate(u_sat)` | Tells the controller the command that reached the plant, where something after it clamped the command |
| `law.track(u, …)` | Takes the place of `step` while something else drives the plant, such as an operator, so that the controller takes over without a bump |
| `law.reset()` | Returns to the start |
| `law.valid()` | Says whether it has a design to run |

The `set_…` calls are on a `::Tunable` and a `::Dense`, and an MPC has its `set_limits` on a plain `Law` too. One that is refused returns `false` and changes nothing. The [Guide](../guide.md#limits-and-anti-windup) has the limits that each controller takes, and what it does when one is active.

## Units

| Quantity | Unit | Fields |
| --- | --- | --- |
| A frequency | Hz | `frequency`, `cutoff`, `center` |
| A loop's or an observer's speed | rad/s | `bandwidth`, `crossover`, `omega_n` |
| A phase | degrees | `phase_margin`, `phase_boost` |
| An angle | radians | A joint's, an orientation's |
| A time | seconds | `Ts`, `tau`, a delay |
| A rate limit | units of `u` per second | `ActuatorRateLimits` |
