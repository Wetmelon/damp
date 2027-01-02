# FrequencyResponseEstimator

Measures a plant's frequency response at a table of frequencies, from its input and output samples.

Header <damp/identification/frequency_response.hpp>, Category System identification

## Description

Call `push(u, y)` once per tick with the input applied and the output measured. `table()` then holds one `FRFPoint` per frequency: `.frequency`, `.magnitude` (|G|, in units of y per unit of u), `.phase`, `.coherence` (γ², near 1 where the output follows the input), and `.valid`. Pass it to `design::pid` for a PID tuned at a crossover, to `design::extract_modes` for the resonances, or to `design::margins_from_frf` for the margins of an open loop.

- From a stepped sine's spec, the estimator measures one point after another, in step with the `SteppedSine` designed from the same spec and `Ts`: `push()` returns true as each point is measured, and `done()` once the last one is.

- From a multi-sine's spec, it measures every point at once, over each period of the signal: `push()` returns true as each block replaces the table.

```cpp
constexpr double kTs = 1e-3;
constexpr design::SteppedSineSpec kTable{
    .frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 10, .blocks = 2};

static constinit SteppedSine excitation{design::stepped_sine(kTable, kTs).as<float>()};
// FrequencyResponseEstimator<3, float>
static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTable, kTs).as<float>()};
// each tick, until frf.done(): u = u_op + excitation.step(); apply u, read y; (void)frf.push(u, y);
```

The excitation goes on top of the command that holds the plant at its operating point, `u = u_op + excitation.step()`; the estimator takes each block's mean out of u and y, so the offset drops out. To measure a running loop's open loop L = C·P, add the excitation `d` at the plant's input, after the controller, and push the plant's input and the controller's output negated: `u = u_c + d; frf.push(u, -u_c);`, since `u_c = −C·P·u` at the excited frequencies. The table is then L, for `design::margins_from_frf`.

A sample that is not finite spoils the point it falls in, whose `valid` is then false. `reset()` measures the table again from its first point. `examples/estimation/resonance_notch/` measures an axis this way and notches out its resonance.

## Designs

| Design | What it does |
| --- | --- |
| `frequency_response_estimator` | Designs a frequency-response estimator, which measures a plant's response G(j2πf) at a table of frequencies from its input and output samples, with the coherence of each point. |

## Construction

- `FrequencyResponseEstimator();`: Constructs an estimator with no design to run: `push()` returns false and `done()` is true until it is assigned one.

```cpp
constexpr FrequencyResponseEstimator();
```

- `FrequencyResponseEstimator(FrequencyResponseEstimatorResult<NFreq, U> result);`: Constructs the estimator from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr FrequencyResponseEstimator(const design::FrequencyResponseEstimatorResult<NFreq, U>& result);
```

- `FrequencyResponseEstimator(FrequencyResponseEstimatorResult<NFreq, T> result);`: Constructs the estimator from its design: a failed one does not compile when constant-evaluated, and at run time `push()` returns false and `done()` is true.

```cpp
constexpr FrequencyResponseEstimator(const design::FrequencyResponseEstimatorResult<NFreq, T>& result);
```

## Object functions

- `push(u, y);`: Adds one sample pair, and returns true when it completes a point, or a block of a bank.

```cpp
constexpr bool push(T u, T y);
```

Check each point's `valid` then: a sample that was not finite spoils the point it falls in.

| Argument | Meaning |
| --- | --- |
| `u` | Plant input of this sample. |
| `y` | Plant output of this sample. |

- `done();`: Returns true once every point is measured: the last one of a stepped sine's table, or the first block of a bank; true for a failed design.

```cpp
constexpr bool done() const;
```

- `frequency_index();`: Returns the index in the table of the point being measured; NFreq once `done()` for a stepped sine's table, 0 for a bank.

```cpp
constexpr size_t frequency_index() const;
```

- `table();`: Returns the table of measured points, one per frequency; check each one's `valid`.

```cpp
constexpr const damp::array<FRFPoint<T>, NFreq>& table() const;
```

- `point(i);`: Returns the point `i` of the table, i below `size()`.

```cpp
constexpr const FRFPoint<T>& point(size_t i) const;
```

- `valid_count();`: Returns the number of points measured so far.

```cpp
constexpr size_t valid_count() const;
```

- `sample_time();`: Returns the sample period of `push()` [s]; 0 for an estimator with no design.

```cpp
constexpr T sample_time() const;
```

- `reset();`: Clears the table and starts the measurement again from its first point.

```cpp
constexpr void reset();
```

- `size();`: Returns the number of points in the table, NFreq.

```cpp
static constexpr size_t size();
```

## Returned types

### `FRFPoint`

Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence.

| Field | Type | Meaning |
| --- | --- | --- |
| `frequency` | `T` | Frequency [Hz]. |
| `magnitude` | `T` | \|G(jω)\| [units of y per unit of u]. |
| `phase` | `T` | arg(G) [deg], from −180 to 180. |
| `coherence` | `T` | Coherence γ², from 0 to 1; 0 is also a point measured over one block, which shows none. |
| `valid` | `bool` | True once the point is measured: false until then, when the input had no power at f, and when a sample was not finite. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NFreq` | Number of points in the table (≥ 1). |
| `T` | Scalar type (float for embedded deployment). |
