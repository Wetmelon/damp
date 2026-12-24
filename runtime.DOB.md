# DOB

Runs a disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command.

Header <damp/estimation/dob.hpp>, Category Kalman filters and observers

## Description

Put it between an existing controller and the plant. Each tick, `step` takes the reading and the controller's command, and returns the command to apply:

```cpp
constexpr double     kTs = 1e-3;
constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}}; // 10/(s + 10)
constexpr auto kDob = design::dob<2>(kPlant, kTs, design::DOBSpec{.q_bandwidth = 200.0});
static constinit DOB dob{kDob.as<float>()}; // a failed design does not compile

// Each tick, with the reading y and your controller's command
float tick(float y, float u_command) {
    return dob.step(y, u_command); // u_command − d̂
}
```

The observer takes the command it returned as the plant's input on the next tick. If a later stage clamps that command, report the input applied with `back_calculate(u_sat)`, so that the estimate does not absorb what the clamp cut off. The estimate, `disturbance_estimate()`, is clamped into the design's `DisturbanceLimits`, which `set_limits` changes.

A reading that is not finite is refused: the filters and the estimate stay as they were, the step returns the command less that estimate, and `last_status()` says so. A command that is not finite is returned as it is, and is not kept for the next tick.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and `step` returns the command as it is.

## Designs

| Design | What it does |
| --- | --- |
| `dob` | Designs a disturbance observer (DOB, Ohnishi's Pₙ⁻¹·Q), which adds to an existing controller an estimate of the disturbance at the plant's input. |

## Construction

- `DOB();`: Constructs an observer with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr DOB();
```

- `DOB(DOBResult<NBn, NAn, NQn, NQd, U> design);`: Constructs the observer from a design in another scalar.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr DOB(const design::DOBResult<NBn, NAn, NQn, NQd, U>& design);
```

- `DOB(result_type design);`: Constructs the observer from its design, at an estimate of 0.

```cpp
constexpr DOB(const result_type& design);
```

A failed design, or one whose plant inverse cannot be held in this scalar (a leading coefficient that underflows, or a coefficient that overflows), does not compile when constant-evaluated. At run time `valid()` is false.

## Object functions

- `step(y, u_command);`: Runs one tick: estimates the disturbance from the reading, and returns the command to apply.

```cpp
constexpr T step(T y, T u_command);
```

Apply the value it returns, as the next tick takes it for the plant's input. If a later stage changes it, call `back_calculate`.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |
| `u_command` | Your controller's command. |

Returns: The command less the estimate of the disturbance, or the command as it is when the design failed.

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, when a stage after the observer clamped the command.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The next tick takes it for the plant's input, so the estimate does not absorb what the clamp cut off.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input applied, with any feedforward added before the clamp in it. |
| `u_ff` | Not used: it is here so that the signature is that of the laws. |

- `limits();`: Returns the box that the estimate is clamped into.

```cpp
constexpr design::DOBLimits<T> limits() const;
```

- `set_limits(lim);`: Changes the box that the estimate is clamped into, and clamps the estimate into it at once.

```cpp
constexpr bool set_limits(const design::DOBLimits<T>& lim);
```

The filters' states are not clamped: the box bounds the compensation, not what the filters have seen.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `lim` | The new box, a `DOBLimits`. |

Returns: True when it is in force. False, with nothing changed, for an end that is NaN or ±Inf or a lower end above its upper one, and, on a `constexpr` design's `::Tunable`, for a limit that its design left out.

- `disturbance_estimate();`: Returns the estimate of the disturbance, clamped into its box.

```cpp
constexpr T disturbance_estimate() const;
```

- `valid();`: Returns true when the observer was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last step took its reading (`ok`) or refused it (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
```

- `reset();`: Clears the filters, the estimate, the last input, and the last status.

```cpp
constexpr void reset();
```

- `gains();`: Returns the corner of the Q filter in force.

```cpp
constexpr design::DOBSpec<T> gains() const;
```

- `sample_time();`: Returns the period the design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(spec);`: Changes the corner of the Q filter, with the nominal plant, the filters' states, and the box on the estimate kept.

```cpp
constexpr bool set_gains(const design::DOBSpec<T>& spec);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `spec` | The new corner, a `DOBSpec`. |

Returns: True when it is in force. False, with nothing changed, on an observer that is not `valid()` or for a corner that `design::dob` would refuse.

- `set_gains(result);`: Installs another design of the same sizes, in any scalar: another Q filter or nominal plant.

```cpp
template<typename U>
constexpr bool set_gains(const design::DOBResult<NBn, NAn, NQn, NQd, U>& result);
```

The box on the estimate and the filters' states stay, so a large change of the plant moves the estimate for as long as Q takes to settle. On an observer that is not `valid()` it starts the observer, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, at the same Ts. |

Returns: True when it is in force. False, with nothing changed, for a failed design, one for another `sample_time()`, or one whose plant inverse cannot be held in this scalar.

## Returned types

### `DOBLimits`

Runtime limits of a disturbance observer: the box it clamps d̂ into.

To move it, read the limits, change them and set them: `auto l = dob.limits(); l.disturbance.upper(0) = …; dob.set_limits(l);`. The box the runtime starts with is in the same struct of the design's result (`InnovationDOBResult::limits`, `DOBResult::limits`).

| Field | Type | Meaning |
| --- | --- | --- |
| `disturbance` | `Bounds<1, T>` | Clamp box applied to d̂ after each update (from `DisturbanceLimits`; unbounded by default). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NBn` | Coefficients of the nominal plant's numerator. |
| `NAn` | Coefficients of the nominal plant's denominator. |
| `NQn` | Coefficients of Q's numerator, 1. |
| `NQd` | Coefficients of Q's denominator: one more than its sections. |
| `T` | Scalar type (default: float). |
| `Gains` | Where the filters and the limits are stored: `void` (the default) for members that `set_gains` and `set_limits` change. `Law<kRes, T>` names the type that holds them as constants. |

## Algorithm

Each step computes

$$
\hat d = Q\,\bigl(P_n^{-1} y - u_{k-1}\bigr), \qquad u = u_{\text{command}} - \hat d ,
$$

with $P_n$ the sampled nominal plant without its one-sample delay, which the previous input $u_{k-1}$ supplies. $P_n^{-1}$ runs in direct form II on the plant's polynomials. Q runs as its first-order sections, each $s \leftarrow s + (1 - p)(x - s)$, which keeps its accuracy in float for a slow Q of two or more sections.
