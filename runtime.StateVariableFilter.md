# StateVariableFilter

Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives.

Header <damp/identification/state_variable_filter.hpp>, Category System identification

## Description

Call `step` once per sample with every signal of the regression. Index the filter to read one: `f[0].x` is the first signal filtered, `f[0].dx` and `f[0].ddx` its derivatives.

```cpp
// F = k·δ + c·δ̇: filter δ and F, then fit the filtered force on [δ, δ̇]
constexpr double kTs = 1e-3;
constexpr auto kSvf = design::state_variable_filter({.cutoff = 20.0}, kTs);
static constinit StateVariableFilter<2, float> f{kSvf};
// each tick:
f.step({delta_um, force}); // δ in µm, see Scaling
rls.update(ColVec{f[0].x, f[0].dx}, f[1].x);
```

Say which signals are held commands by where you pass them, the measured signals first and the commands after, as `FirstOrderPlantEstimator::update(y, u)` has it. The signals are numbered in that order:

```cpp
// ẏ = −a·y + b·u: a plant's output, and the command the loop sends it
f.step({y}, {u});                                      // u: the command sent this tick, held until the next
rls.update(ColVec{-f[0].x, f[1].x}, f[0].dx);          // θ = [a, b]
```

A command passed among the measured signals leads them by half a period, and the parameters come out low. With no command in the regression, as in the belt's, every signal is a measured one.

A sample with a signal that is not finite is refused whole, and `last_status()` says so. Every channel then holds where it was, so the signals of a regression stay in step and no NaN enters the state.

A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and every step is refused.

#### Scaling

Recursive least squares starts from a prior with covariance p₀·I, so scale the regression and choose p₀ for it. With p₀ too small the data never outweigh the prior: they need Σφ² well above 1/p₀, and a belt stretch of 10⁻⁵ m, given in metres, is pulled to a quarter of its true stiffness at p₀ = 10⁶. With p₀ too large, φᵀPφ is far above the forgetting factor, and the covariance update cancels in float: an acceleration of 10⁵ µm/s² with p₀ = 10⁶ loses the damping term. Pick units that put the regressors between about 1 and 10⁵, and p₀ a few orders of magnitude above the expected θ².

## Designs

| Design | What it does |
| --- | --- |
| `state_variable_filter` | Designs a state-variable filter, which gives a signal's filtered value and its first and second derivatives without differentiating it. |

## Construction

- `StateVariableFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one.

```cpp
constexpr StateVariableFilter();
```

- `StateVariableFilter(result);`: Constructs the filter from its design, in any scalar, with every signal at rest at 0.

```cpp
template<typename U>
constexpr StateVariableFilter(const design::StateVariableFilterResult<U>& result);
```

## Object functions

- `step(u);`: Advances every signal's filter by one sample, each a measured signal.

```cpp
constexpr const damp::array<FilteredSignal<T>, NS>& step(const ColVec<NS, T>& u);
```

Between two samples a measured signal is taken to move in a line. A sample with an entry that is not finite, or any sample on a filter that is not `valid()`, is refused: every signal holds where it was.

| Argument | Meaning |
| --- | --- |
| `u` | The raw signals, one entry each. |

Returns: Every signal after the filter at this sample's instant, as `signals()` gives them.

- `step(ColVec<NS - NH, T> measured, ColVec<NH, T> held);`: Advances every signal's filter by one sample, the last ones commands that are held over the period.

```cpp
template<size_t NH>
    requires(NH > 0 && NH < NS)
constexpr const damp::array<FilteredSignal<T>, NS>& step(
    const ColVec<NS - NH, T>& measured,
    const ColVec<NH, T>& held);
```

Call it as `f.step({y}, {u})`: `f[0]` is then y and `f[1]` is u. A sample with an entry that is not finite is refused whole, as `step(u)` refuses it.

| Argument | Meaning |
| --- | --- |
| `measured` | The measured signals, one entry each. |
| `held` | The commands sent this tick, each in effect from now until the next tick. |

Returns: Every signal after the filter at this sample's instant, the measured ones first.

- `step(ColVec<NS - NH, T> measured, T[NH] held);`: Advances every signal's filter by one sample, the held commands given in braces: `f.step({y}, {u})`.

```cpp
template<size_t NH>
    requires(NH > 0 && NH < NS)
constexpr const damp::array<FilteredSignal<T>, NS>& step(
    const ColVec<NS - NH, T>& measured,
    const T (&held)[NH]);
```

- `gains();`: Returns the design in force, which is a failed one on a filter that is not `valid()`.

```cpp
constexpr design::StateVariableFilterResult<T> gains() const;
```

- `sample_time();`: Returns the period the design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(result);`: Installs another design, in any scalar, with every signal's state kept.

```cpp
template<typename U>
constexpr bool set_gains(const design::StateVariableFilterResult<U>& result);
```

On a filter that is not `valid()` it starts the filter, as the constructor does. It also takes a design for another Ts.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design. |

Returns: True when it is in force. False, with nothing changed, for a failed design, a coefficient that is not finite, or a Ts that is not finite and positive.

- `operator[](i);`: Returns signal `i` after the filter. The index is not checked.

```cpp
constexpr const FilteredSignal<T>& operator[](size_t i) const;
```

- `signals();`: Returns every signal after the filter, as `step` does.

```cpp
constexpr const damp::array<FilteredSignal<T>, NS>& signals() const;
```

- `valid();`: Returns true when the filter was built from a successful design.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns whether the last step took its sample (`ok`) or refused it (`refused`).

```cpp
constexpr UpdateStatus last_status() const;
```

- `reset();`: Restarts every signal at rest at 0, and forgets the last status.

```cpp
constexpr void reset();
```

- `reset(u0);`: Restarts every signal at rest at `u0`, with its derivatives 0, and forgets the last status.

```cpp
constexpr bool reset(const ColVec<NS, T>& u0);
```

Pass the first sample, to avoid a start-up transient in the regression.

| Argument | Meaning |
| --- | --- |
| `u0` | The signals' values, the measured ones first (0 by default). |

Returns: True when the filter restarted. False, with nothing changed, for an entry that is not finite.

## Returned types

### `FilteredSignal`

Holds one signal after a state-variable filter: its filtered value and first two derivatives.

| Field | Type | Meaning |
| --- | --- | --- |
| `x` | `T` | Filtered signal. |
| `dx` | `T` | First derivative of the filtered signal [units/s]. |
| `ddx` | `T` | Second derivative of the filtered signal [units/s²]. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NS` | Number of signals: every signal of the regression, on both sides. |
| `T` | Scalar type (default: float). |

## References

- "System Identification: Theory for the User" (Ljung, 1999), §11.2 (recursive least squares)
