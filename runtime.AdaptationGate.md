# AdaptationGate

Decides whether a new set of parameter estimates is safe to apply, from its confidence and its change.

Header <damp/estimation/parameter_estimation.hpp>, Category Identification

## Description

Put it between an estimator and what uses the estimates, such as a controller's gains. `evaluate()` allows a set when the estimator is valid, its confidence is at least `min_confidence`, and no parameter has moved by more than its `max_step` since the last set allowed. A set that is allowed becomes the one the next is compared with. The first has nothing to be compared with, so only its confidence is checked. A set with an entry that is not finite is never allowed, nor is any set when its confidence or a threshold of the gate is not finite.

```cpp
AdaptationGate<2, float> gate{0.8f, ColVec{0.5f, 0.1f}}; // confidence ≥ 0.8; steps of at most 0.5 in K and 0.1 s in τ
// when an estimate is to be used:
const auto d = gate.evaluate(estimator.valid(), estimator.confidence(), estimator.parameters());
if (d.allow_update) { } // apply gate.accepted_parameters()
```

It has no design. One without arguments allows every set of a valid estimator, which is continuous adaptation.

## Construction

- `AdaptationGate();`: A gate with no confidence floor and no bound on the steps.

```cpp
constexpr AdaptationGate();
```

- `AdaptationGate(min_confidence, max_step);`: From the least confidence and the largest step of each parameter.

```cpp
constexpr AdaptationGate(T min_confidence, const ColVec<NPARAM, T>& max_step);
```

| Argument | Meaning |
| --- | --- |
| `min_confidence` | Least confidence a set needs, on the estimator's scale; 0 asks for none. |
| `max_step` | Largest change of each parameter from the last set allowed, in its units, finite; `numeric_limits` max for no bound. |

## Object functions

- `evaluate(estimator_valid, confidence, proposed);`: Decides on one set of parameters, and keeps it for the next comparison when it allows it.

```cpp
constexpr Decision evaluate(bool estimator_valid, T confidence, const ColVec<NPARAM, T>& proposed);
```

| Argument | Meaning |
| --- | --- |
| `estimator_valid` | Whether the estimator vouches for the set, such as its `valid()`. |
| `confidence` | The estimator's confidence in it. |
| `proposed` | The set. |

Returns: The decision: `allow_update` is true to apply the set

- `accepted_parameters();`: The last set the gate allowed; zeros before the first.

```cpp
constexpr const ColVec<NPARAM, T>& accepted_parameters() const;
```

- `has_accepted();`: True once the gate has allowed a set.

```cpp
constexpr bool has_accepted() const;
```

- `reset();`: Forgets the last set allowed: the next one is checked for its confidence alone.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NPARAM` | Number of parameters. |
| `T` | Scalar type (float for embedded deployment). |
