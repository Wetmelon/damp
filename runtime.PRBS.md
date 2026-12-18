# PRBS

Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern.

Header <damp/estimation/excitation/prbs.hpp>, Category Test signals

## Description

Call `step()` once per tick: it returns `+amplitude` or `-amplitude` for one whole period of the sequence, then 0. `step(t)` evaluates the sequence at a time you give and does not move the internal state. It repeats the sequence past one period, and it runs the shift register from the seed on each call, up to 65534 steps at order 16, so use `step()` on a target.

```cpp
constexpr double kTs = 1e-2;
constexpr auto kPrbs = design::prbs({.amplitude = 0.5, .lfsr_order = 7, .clock_period_s = 0.1}, kTs); // 127 chips, 12.7 s
static constinit PRBS excitation{kPrbs.as<float>()}; // PRBS<float>
// each tick, until excitation.done(): u = excitation.step();
```

## Designs

| Design | What it does |
| --- | --- |
| `prbs` | Designs a pseudo-random binary sequence (PRBS), which switches a command between two opposite levels in a fixed, repeatable pattern. |

## Construction

- `PRBS();`: A generator with no design to run: `step()` returns 0 and `done()` is true until it is assigned one.

```cpp
constexpr PRBS();
```

- `PRBS(result);`: From a design result in another scalar: converts it with .as<T>() and builds from that.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr PRBS(const design::PRBSResult<U>& result);
```

- `PRBS(design);`: From its design. A failed one does not compile when constant-evaluated; at run time `step()` returns 0 and `done()` is true.

```cpp
constexpr PRBS(const design::PRBSResult<T>& design);
```

## Object functions

- `step(t);`: Returns the sequence's level at the time `t`, and does not move the internal state.

```cpp
constexpr T step(T t) const;
```

| Argument | Meaning |
| --- | --- |
| `t` | Time [s]; a negative one reads as 0. |

Returns: `+amplitude` or `-amplitude` for the chip ⌊t / clock_period_s⌋, the sequence repeated past one period

- `step();`: Returns the sequence's level at the internal time, and advances that time by Ts; returns 0 once `done()`.

```cpp
constexpr T step();
```

- `done(t);`: True when one period of the sequence is over at the time `t` [s], t ≥ `period_bits()`·clock_period_s.

```cpp
constexpr bool done(T t) const;
```

- `done();`: True once `step()` has returned one whole period of the sequence.

```cpp
constexpr bool done() const;
```

- `reset();`: Restarts the sequence from its seed.

```cpp
constexpr void reset();
```

- `period_bits();`: The length of the sequence in chips, 2ⁿ − 1 at order n; 0 for a configuration out of its range.

```cpp
constexpr size_t period_bits() const;
```

- `state();`: The shift register's state, whose lowest bit selects the next level.

```cpp
constexpr uint32_t state() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
