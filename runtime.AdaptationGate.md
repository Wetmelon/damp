# AdaptationGate

Decides whether a new set of parameter estimates goes to what uses it, from its confidence, its change, and whether it has settled.

Header <damp/identification/parameter_estimation.hpp>, Category Adaptive control

## Description

Put it between an estimator and what uses the estimates, such as a `design::adaptive` law's `set_plant`. Call `evaluate()` once a period, and apply the set where it allows it. The set allowed is then the one in force, which the next one is compared with. It allows a set when the estimator is valid and every rule given holds:

| Rule | Setting | What it asks | Left out |
| --- | --- | --- | --- |
| confident | `.min_confidence` | the confidence is at least this, on the estimator's scale | 0, any |
| possible | `.max_step` | no parameter is further than this from the set in force, in its units | no bound |
| settled | `.settled_count` | every parameter has stayed within `.settled_share` of itself for so many evaluations in a row, this one included | 0, at once |
|  | `.settled_share` | the share that it stays within | 0.05 |
| worthwhile | `.worthwhile_share` | at least one parameter is more than this share off the set in force | 0, the same set too |
|  | `.size` | the least size of each parameter that a share is of, in its units | 0 |

A share is of the larger of the parameter's own magnitude and its `.size`. Give a `.size` to a parameter that may come near 0, such as a friction, as any noise is a large share of almost nothing. A `.size` larger than the parameter also says that it matters little: a friction of 5 N·s/m with a size of 40 N·s/m has settled once it stays within 2 N·s/m, and is worth a new design once it is 4 N·s/m off. A time is a count of periods: 0.2 s at 500 Hz is 100.

Ask for a settled set where a parameter moves by a lot at once: on the way to its new value the confidence is often high already, and each value between is wrong. Ask for a worthwhile one where applying a set costs a design.

```cpp
// The mass and the friction of a cart of 2 kg, at 500 Hz: settled for 0.2 s, and 10 % off the ones in force
constexpr ColVec             kNominal{2.0, 5.0};
constexpr AdaptationGateSpec kWhen{.max_step = {8.0, 40.0}, .size = {2.0, 40.0}, .min_confidence = 0.4, .settled_count = 100, .worthwhile_share = 0.1};
static constinit AdaptationGate<2, float> gate{kWhen, kNominal}; // the law starts on the nominal set
// each period:
if (gate.evaluate(fit.valid(), fit.confidence(), fit.parameters()).allow_update) {
    if (!law.set_plant(gate.accepted_parameters())) { } // refused: the last design runs on
}
```

`evaluate()` returns a `Decision`: `.allow_update`, true to apply the set, and the `.confidence` it was based on.

Give the set that the law starts on as the second argument. Without it the first set has nothing to be compared with, so it needs no more than its confidence and to have settled. A set allowed counts as the one in force also where the law then refuses it, so that one near it is not tried again each period.

A set with an entry that is not finite, one that the estimator does not vouch for, or one with a confidence that is not finite is not allowed, and the count starts again after it. One whose confidence is too low counts on. A setting that is not finite or is negative, or a set to start on that is not finite, allows no set.

It has no design. One without settings, `AdaptationGate<2, float>{}`, allows every set of a valid estimator, which is continuous adaptation.

## Construction

- `AdaptationGate();`: Constructs a gate with every rule off.

```cpp
constexpr AdaptationGate();
```

- `AdaptationGate(spec);`: Constructs a gate from its settings, with no set in force: the first one is compared with none.

```cpp
constexpr AdaptationGate(const AdaptationGateSpec<NP, T>& spec);
```

- `AdaptationGate(spec, in_force);`: Constructs a gate from its settings and the set in force at the start, such as the nominal one that the law is designed on.

```cpp
constexpr AdaptationGate(const AdaptationGateSpec<NP, T>& spec, const ColVec<NP, T>& in_force);
```

- `AdaptationGate(spec, in_force...);`: Constructs a gate from settings in another scalar, and the set in force at the start where there is one, converted with `.as<T>()`.

```cpp
template<typename U, typename... V>
    requires(sizeof...(V) <= 1 && !(damp::is_same_v<U, T> && (damp::is_same_v<V, T> && ...)))
constexpr AdaptationGate(const AdaptationGateSpec<NP, U>& spec, const ColVec<NP, V>&... in_force);
```

## Object functions

- `evaluate(estimator_valid, confidence, proposed);`: Decides on one set of parameters, and keeps it as the one in force when it allows it. Call it once a period.

```cpp
constexpr Decision evaluate(bool estimator_valid, T confidence, const ColVec<NP, T>& proposed);
```

| Argument | Meaning |
| --- | --- |
| `estimator_valid` | Whether the estimator vouches for the set, such as its `valid()`. |
| `confidence` | The estimator's confidence in it. |
| `proposed` | The set. |

Returns: The decision: `allow_update` is true to apply the set.

- `accepted_parameters();`: Returns the set in force: the last one that the gate allowed, or the one it was given to start from; zeros without either.

```cpp
constexpr const ColVec<NP, T>& accepted_parameters() const;
```

- `has_accepted();`: Returns true when a set is in force: one was allowed, or given to start from.

```cpp
constexpr bool has_accepted() const;
```

- `reset();`: Forgets the set in force, also one that the gate was given, and how long the estimate has settled.

```cpp
constexpr void reset();
```

- `reset(in_force);`: Restarts with a set in force, such as the one that the law was just designed on by other means.

```cpp
constexpr bool reset(const ColVec<NP, T>& in_force);
```

Returns: True when it restarted. False, with nothing changed, for an entry that is not finite.

## Returned types

### `Decision`

Holds the outcome of one `evaluate()`.

| Field | Type | Meaning |
| --- | --- | --- |
| `confidence` | `T` | The confidence the decision was based on. |
| `allow_update` | `bool` | true: apply the proposed parameters. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NP` | Number of parameters. |
| `T` | Scalar type (float for embedded deployment). |
