# SteppedSine

Generates a stepped sine, which runs a sine at one frequency after another from a table.

Header <damp/estimation/excitation/stepped_sine.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns the sine's value, and 0 once the last frequency is over. `frequency_index()` and `frequency_hz()` say which frequency the next sample has, to pair the generator with the bins of a `FrequencyResponseEstimator`.

```cpp
constexpr double kTs = 1e-3;
constexpr design::SteppedSineConfig<3> kTable{.frequencies_hz = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 30};
constexpr auto kSine = design::stepped_sine(kTable, kTs);
static constinit SteppedSine excitation{kSine.as<float>()}; // SteppedSine<3, float>
// each tick, until excitation.done(): u = excitation.step();
```

## Designs

| Design | What it does |
| --- | --- |
| `stepped_sine` | Designs a stepped sine, which runs a sine at one frequency after another from a table. |

## Construction

- `SteppedSine();`: A generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr SteppedSine();
```

- `SteppedSine(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr SteppedSine(const design::SteppedSineResult<NFreq, U>& result);
```

- `SteppedSine(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr SteppedSine(const design::SteppedSineResult<NFreq, T>& design);
```

## Object functions

- `step();`: Returns the sine's value at the active frequency and advances by Ts, to the next frequency after the last cycle; returns 0 once `done()`.

```cpp
constexpr T step();
```

- `done();`: True once the last frequency has run its cycles, and for a failed design.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts from the first frequency.

```cpp
constexpr void reset();
```

- `frequency_index();`: The active frequency's index in the table; the last one's once `done()`.

```cpp
constexpr size_t frequency_index() const;
```

- `frequency_hz();`: The active frequency [Hz]; 0 once `done()` and for a failed design.

```cpp
constexpr T frequency_hz() const;
```

- `amplitude();`: The sine's amplitude [units of u], the same at every frequency.

```cpp
constexpr T amplitude() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NFreq` | Number of frequencies. |
| `T` | Scalar type (float for embedded deployment). |
