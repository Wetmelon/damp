# InputShaper

Shapes a command stream so that a flexible mode is left at rest.

Header <damp/trajectory/input_shaper.hpp>, Category Trajectories

## Description

`step(command)` returns the shaped command each tick. The Law of a `constexpr` design sizes its delay line from the design's longest delay:

```cpp
static constexpr auto kShaper = design::input_shaper({.omega_n = 12.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
static constinit Law<kShaper, float> shaper;
```

A design made at start-up, or a mode that moves, names the longest delay it may have: `InputShaper<800, float> shaper{res.as<float>()};`. A design past that is refused, and the shaper then passes the command through.

## Designs

| Design | What it does |
| --- | --- |
| `input_shaper` | Designs an input shaper, a feedforward filter on a command that leaves a lightly damped mode, such as a swinging payload or a flexible gantry, at rest at the end of a move. |

## Construction

- `InputShaper();`: Constructs a shaper with no design, which passes the command through.

```cpp
constexpr InputShaper();
```

- `InputShaper(result);`: Constructs a shaper from its design, its delay line at 0 (see `reset()`).

```cpp
constexpr InputShaper(const design::InputShaperResult<T>& result);
```

Under constant evaluation a failed design, or one whose longest delay exceeds MaxDelay, does not compile; at run time either leaves the shaper a pass-through.

## Object functions

- `step(command);`: Shapes one sample of the command.

```cpp
constexpr T step(T command);
```

- `set_gains(result);`: Replaces the design, for a mode that moved (a payload picked up), and keeps the delay line.

```cpp
constexpr bool set_gains(const design::InputShaperResult<T>& result);
```

Refused (false, nothing changed) for a failed design or one whose longest delay exceeds MaxDelay.

- `valid();`: Returns true when a design is installed: a shaper without one passes the command through.

```cpp
constexpr bool valid() const;
```

- `reset();`: Clears the delay line to 0, which suits an incremental stream (a velocity, a delta).

```cpp
constexpr void reset();
```

- `reset(command);`: Fills the delay line with a command, so that it passes unchanged from the next sample.

```cpp
constexpr bool reset(T command);
```

Seed an absolute position stream with the current position.

Returns: True when it restarted. False, with nothing changed, for a command that is not finite.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxDelay` | Maximum impulse delay in samples the buffer can hold. |
| `T` | Scalar type (float or double). |
| `Gains` | Where the impulses live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T> (`detail::ConstantGainSet`). |
