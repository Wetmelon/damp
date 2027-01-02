# SteppedSine

Generates a stepped sine, which runs a sine at one frequency after another from a table.

Header <damp/identification/excitation/stepped_sine.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the sine's value, and 0 once the last frequency is over. `frequency_index()` and `frequency()` say which frequency the next sample has. A `FrequencyResponseEstimator` designed from the same spec and `Ts` moves through the same table in step with it, when it is given each sample.

## Designs

| Design | What it does |
| --- | --- |
| `stepped_sine` | Designs a stepped sine, which runs a sine at one frequency after another from a table. |

## Construction

- `SteppedSine();`: Constructs a generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr SteppedSine();
```

- `SteppedSine(SteppedSineResult<NFreq, U> result);`: Constructs the generator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr SteppedSine(const design::SteppedSineResult<NFreq, U>& result);
```

- `SteppedSine(SteppedSineResult<NFreq, T> result);`: Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr SteppedSine(const design::SteppedSineResult<NFreq, T>& result);
```

## Object functions

- `step();`: Returns the sine's value at the active frequency and advances by Ts, to the next frequency after its last sample; returns 0 once `done()`.

```cpp
constexpr T step();
```

- `done();`: Returns true once the last frequency has run its periods, and for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts from the first frequency.

```cpp
constexpr void reset();
```

- `frequency_index();`: Returns the active frequency's index in the table; the last one's once `done()`.

```cpp
constexpr size_t frequency_index() const;
```

- `frequency();`: Returns the active frequency [Hz]; 0 once `done()` and for a failed design.

```cpp
constexpr T frequency() const;
```

- `amplitude();`: Returns the sine's amplitude [units of u], the same at every frequency.

```cpp
constexpr T amplitude() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NFreq` | Number of frequencies. |
| `T` | Scalar type (float for embedded deployment). |
