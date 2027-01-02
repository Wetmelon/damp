# SwitchedController

Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump.

Header <damp/controllers/composition.hpp>, Category Single-loop control

## Description

One of the three is active and drives the plant. It is itself a SISO controller, so it nests in another switch.

```cpp
constexpr double kTs = 0.01;
constexpr design::ActuatorLimits kHeater{.lower = 0.0, .upper = 100.0};
static constexpr auto kNormal = design::pid(design::Parallel{.Kp = 2.0, .Ki = 0.5}, kTs, kHeater);
static constexpr auto kTest = design::pid(design::Parallel{.Kp = 1.0}, kTs, kHeater);           // a P law for a test
static constexpr auto kBackup = design::pid(design::Parallel{.Kp = 0.5, .Ki = 0.05}, kTs, kHeater); // slow and safe
static constinit SwitchedController<Law<kNormal, float>, Law<kTest, float>, Law<kBackup, float>> ctrl;
// each tick:
float u = ctrl.step(r, y);
// on a fault:
ctrl.set_mode(SwitchMode::Backup);
```

#### Switching

`set_mode(m)` resets the law it switches to, so no old state drives the plant. At the next tick, a law with `track(u, r, y)` first tracks the input the plant last received, and then runs. Its first command is that input where the law can preload it: a PID's integral, a super-twisting law's v. A law without `track` starts from its reset state.

#### An experiment from outside

The experiment is a controller too: wrap a relay or a frequency-response driver in a small adapter with `step(r, y)`. Where its command comes from elsewhere, switch to `SwitchMode::Experiment` and record each command with `inject(u)`.

#### Limits

The three laws drive one actuator. `actuator_limits()` and `actuator_rate_limits()` read the active law's limits on the command and on its rate, and `set_limits()` sets them on every law that holds them. A law's other limits, such as a PID's on its integral, are its own: set them with `normal().set_limits(…)`.

## Construction

- `SwitchedController();`: Constructs a switch of three default-constructed laws, the normal one active.

```cpp
constexpr SwitchedController();
```

- `SwitchedController(n, e, b);`: Switches between the laws `n`, `e`, and `b`, with the normal one active.

```cpp
constexpr SwitchedController(const Normal& n, const Experiment& e, const Backup& b);
```

## Object functions

| Member | What it is |
| --- | --- |
| `set_mode(m)``mode()` | Switches to another law; the active one. |
| `step(r, y)` | One tick of the active law. |
| `track(u, r, y)` | In place of `step` while another source drives the plant: the active law tracks u. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the switch clamped the command. |
| `actuator_limits()``actuator_rate_limits()` | The active law's limits on the command and on its rate. |
| `set_limits(opts...)` | Changes the limits given on every law, and keeps the others. |
| `inject(u)` | Records a command from outside, in experiment mode. |
| `normal()` | The normal controller, to retune it or to read its state. |
| `experiment()` | The experiment's controller, to set it up or to read its result. |
| `backup()` | The backup controller, to retune it or to read its state. |
| `last_command()``valid()``reset()` | The last command; whether all three laws run; resets all three. |
| `saturated()` | Whether the last command is at a limit of the active law's. |

- `mode();`: Returns which law is active.

```cpp
constexpr SwitchMode mode() const;
```

- `set_mode(m);`: Switches to the law of mode `m`, which starts from the input the plant last received.

```cpp
constexpr void set_mode(SwitchMode m);
```

It resets that law. The preload comes with the next tick, which has the reference and the measurement. The mode already active changes nothing.

| Argument | Meaning |
| --- | --- |
| `m` | The mode to switch to. |

- `step(r, y);`: Runs one tick of the active law and returns its command.

```cpp
constexpr T step(T r, T y);
```

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |

Returns: The active law's command.

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, so that the next command starts from `u`.

```cpp
constexpr void track(T u, T r, T y);
```

The active law tracks `u` at (`r`, `y`), and one without `track` keeps its state. `u` is recorded as the command applied, and a law switched in next starts from it.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference. |
| `y` | Measurement. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, where a stage after the switch clamped the command.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The active law takes it, and a law switched in next starts from `u_sat − u_ff`.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the command before the clamp. |

- `actuator_limits();`: Returns the active law's limits on the command, unbounded for a law without them.

```cpp
constexpr design::ActuatorLimits<1, T> actuator_limits() const;
```

- `actuator_rate_limits();`: Returns the active law's limits on the command's rate, unbounded for a law without them.

```cpp
constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, on every law that has them, and keeps the others.

```cpp
template<typename... Opts>
    requires(sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes `ActuatorLimits` and `ActuatorRateLimits`: one or both, in any order. An end left out is unbounded. Refused (false, nothing changed on any law) for an end that is NaN or ±Inf, a lower end above its upper one, or limits that one of the laws refuses. A limit that the design of one of the laws, a `::Tunable`, left out does not compile. A `Law<kRes, T>`, whose limits are constants of the type, has none to set: it keeps them, and the call still returns true.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to change. |

- `inject(u);`: Records the command of an experiment that runs outside the switch.

```cpp
constexpr void inject(T u);
```

It applies in `SwitchMode::Experiment` alone, and does nothing in another mode. A law switched in next starts from `u`.

| Argument | Meaning |
| --- | --- |
| `u` | The command the experiment applied. |

- `last_command();`: Returns the command of the last `step()`, the one the last `inject()` set, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `valid();`: Returns whether all three laws run: each one's `valid()`, with a law that has none counted as running.

```cpp
constexpr bool valid() const;
```

- `reset();`: Resets all three laws and the last command, and keeps the mode.

```cpp
constexpr void reset();
```

- `saturated();`: Returns whether the last command is at a limit of the active law's: at an end of its limits on the command, or that law's own command and `saturated()`, as one its limits on the rate cut.

```cpp
constexpr bool saturated() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Normal` | The normal controller. |
| `Experiment` | The controller that runs the experiment. |
| `Backup` | The controller to fall back on. |
| `T` | Scalar type (default: the laws', which have to run in one). |

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: bumpless transfer by tracking
