# Angles in turns

Keeps an angle in turns as an integer, so that it does not lose resolution as it grows: `TurnPhase` within one turn, and `MultiTurn` across many. Keeps a number that grows without bound, such as a distance, as an integer and a fraction, so that it does not lose resolution.

Header <damp/math/turns.hpp>, Header <damp/math/split_real.hpp>, Category Scalar math and rotations

## Overview

An angle integrated from a speed should not be a float. Each addition to one rounds, and at 10 kHz the roundings of a float phase add up to about 4e-7 turn per revolution, 0.4 turn after 10⁶ revolutions, in turns and radians alike; -ffast-math deletes the compensation that would recover them. Here the angle is an integer count of 2⁻³² turn. Adding a step is an integer addition: it wraps by overflow, it is exact, and no floating-point flag changes it. What is left is the rounding of the step itself, at most 2⁻³³ turn per tick, plus the error of the speed it is formed from.

#### Example

```cpp
constexpr double   kTs = 1e-4;                                   // 10 kHz
constexpr TurnStep kStep{50.0 * kTs};                            // 50 turns/s, converted once
TurnPhase<float>   theta{};                                      // an oscillator's or a rotor's angle
theta += kStep;                                                  // each tick: one integer addition
const auto [s, c] = sincos_turns(theta.electrical(7));           // the electrical angle of 7 pole pairs
const float rad = theta.to_radians();                               // in radians, for a call that takes them
```

A speed measured each tick converts each tick, `theta += TurnStep{w * Ts}` with the speed `w` [turns/s] and `Ts` in `float`, or `TurnStep::from_radians(w * Ts)` with `w` in rad/s, which costs no library call on a single-precision FPU.

A PLL's `phase()` and its `step()` give a `TurnPhase`. Most of the rest of Damp takes an angle in radians: `damp::sin` and `damp::sincos`, `wrap_pi`, and the rotations `DCM`, `Euler`, and `Quaternion`. Read a `TurnPhase` in radians with `theta.to_radians()`, and make one from radians with `TurnPhase<float>::from_radians(rad)`. Each conversion rounds once, so keep the angle in turns where it is integrated, convert it where it is read, and take its sine and cosine with `sincos_turns`, which reduces it exactly. The Park transforms take a `TurnPhase` as it is, and reduce it that way.

`encoder/` counts in a `SplitReal`, in turns or any other unit. A `MultiTurn` converts to one and back, `shaft.split()` and `MultiTurn{position}`; an `AxisPosition`'s `periods()` is such a position, and a `PhaseUnwrapper` takes a `TurnPhase`. An angle is in [−½, ½) turn on both sides.

`SplitReal` is `MultiTurn`'s idea in any unit: an exact count of whole units and a fraction of one. An encoder counts in it, periods of a scale or turns of a shaft (`AxisPosition`, `PhaseUnwrapper`), and so can odometry in metres or energy in joules, where a `float` total would stop taking small steps.

#### Example

```cpp
SplitReal<float>       odometer{};             // metres travelled
odometer += 1e-4f;                             // each tick: 0.1 mm, at the same resolution at any distance
const SplitReal<float> start = odometer;
odometer += 2.5f;
const float            leg = odometer - start; // 2.5 m, a plain float
```

## TurnStep

Holds an angle increment as an integer count of 2⁻³² turn, the step `TurnPhase` and `MultiTurn` take.

Formed from turns, a speed in turns/s times the sample time, rounded once to the nearest count. A constant speed converts once, in double at compile time; a measured one each tick, which costs no library call on a single-precision FPU.

| Field | Type | Meaning |
| --- | --- | --- |
| `count` | `int64_t` | [2⁻³² turn] The increment, which wraps modulo 2⁶⁴ counts as steps add. |

- `TurnStep(turns);`: Makes a step of `turns`, any number of them, rounded to the nearest 2⁻³² turn.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr TurnStep(T turns);
```

A step that is not finite, or of 2³⁰ turns or more, is no increment: the count is 0.

- `operator-();`: Reverses a step.

```cpp
constexpr TurnStep operator-() const;
```

- `from_count(count_in);`: Makes a step of a count of 2⁻³² turn, as it is.

```cpp
static constexpr TurnStep from_count(int64_t count_in);
```

- `from_radians(rad);`: Makes a step of `rad` radians, a speed in rad/s times the sample time: `TurnStep::from_radians(w * Ts)`.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
static constexpr TurnStep from_radians(T rad);
```

## TurnPhase

Holds an angle on one turn as a uint32 count of 2⁻³² turn, which wraps by overflow.

The phase of an oscillator, a rotor, or a PLL. Adding a `TurnStep` is one integer addition, exact for any number of ticks. As `SplitReal`, it is an affine type: the difference of two phases is a plain `T` in turns, and a phase plus a step is a phase.

| Field | Type | Meaning |
| --- | --- | --- |
| `count` | `uint32_t` | [2⁻³² turn] The angle in [−½, ½) turn as a two's complement int32. |

- `TurnPhase(turns);`: Makes the phase of `turns`, any finite angle, its whole turns dropped (0 for ±Inf or NaN).

```cpp
constexpr TurnPhase(T turns);
```

- `turns();`: Returns the angle in turns, in [−½, ½]: a count within `T`'s resolution of ½ reads as ½.

```cpp
constexpr T turns() const;
```

- `to_radians();`: Returns the angle in radians, in [−π, π], for a call that takes radians: one rounding of the count.

```cpp
constexpr T to_radians() const;
```

- `as<U>();`: Returns the same angle, read out in `U`: `theta.as<double>()` for a double sine, or a difference from a double phase.

```cpp
template<typename U>
constexpr TurnPhase<U> as() const;
```

- `electrical(pole_pairs);`: Returns the electrical angle of a machine with `pole_pairs`: the phase times the pole pairs, exact, wrapped to one turn.

```cpp
constexpr TurnPhase electrical(uint32_t pole_pairs) const;
```

- `operator+=(step);`: Advances the phase by a step in place, wrapping at one turn.

```cpp
constexpr TurnPhase& operator+=(TurnStep step);
```

- `operator-=(step);`: Moves the phase back by a step in place, wrapping at one turn.

```cpp
constexpr TurnPhase& operator-=(TurnStep step);
```

- `from_count(count_in);`: Makes a phase of a count of 2⁻³² turn: an n-bit absolute encoder's reading is `count << (32 - n)`.

```cpp
static constexpr TurnPhase from_count(uint32_t count_in);
```

- `from_radians(rad);`: Makes the phase of `rad` radians, any finite angle, its whole turns dropped (0 for ±Inf or NaN).

```cpp
static constexpr TurnPhase from_radians(T rad);
```

## MultiTurn

Holds an angle over many turns as an int64 count of 2⁻³² turn, exact over ±2³¹ turns.

A shaft's or a joint's angle from home. The whole turns and the `TurnPhase` of the last one are the count's two halves, so `phase()` costs nothing and the resolution is the same at any number of turns. Past ±2³¹ turns the count wraps, as a hardware counter does, and differences stay right across the wrap. As `SplitReal`, an affine type: the difference of two angles is a plain `T` in turns, and an angle plus a step is an angle.

A plain number converts below 2³⁰ turns: `MultiTurn(T)` gives 0 at 2³⁰ turns or more, as `TurnStep` does. A `SplitReal` converts at any size, its whole turns modulo 2³², and steps carry the angle on to ±2³¹ turns.

| Field | Type | Meaning |
| --- | --- | --- |
| `count` | `int64_t` | [2⁻³² turn] The angle, its whole turns in the upper 32 bits. |

- `MultiTurn(T turns);`: Makes the angle of `turns`, rounded to 2⁻³² turn (0 for an angle that is not finite, or of 2³⁰ turns or more).

```cpp
constexpr MultiTurn(T turns);
```

- `MultiTurn(SplitReal<T> turns);`: Makes the angle of a position in turns, an `AxisPosition`'s `periods()` or a `PhaseUnwrapper`'s: rounded to 2⁻³² turn, its whole turns modulo 2³².

```cpp
constexpr MultiTurn(const SplitReal<T>& turns);
```

- `phase();`: Returns the angle on its last turn, exact.

```cpp
constexpr TurnPhase<T> phase() const;
```

- `split();`: Returns the angle in turns as whole turns and a remainder, the whole turns exact at any angle.

```cpp
constexpr SplitReal<T> split() const;
```

`AxisPosition<float>{.counts = shaft.split()}` is an axis whose count is a turn.

- `as<U>();`: Returns the same angle, read out in `U`.

```cpp
template<typename U>
constexpr MultiTurn<U> as() const;
```

- `turns();`: Returns the angle in turns as one number: lossy for large angles, so prefer differences.

```cpp
constexpr T turns() const;
```

- `to_radians();`: Returns the angle in radians as one number, `turns()` times 2π: lossy for large angles, so prefer differences.

```cpp
constexpr T to_radians() const;
```

- `operator+=(step);`: Advances the angle by a step in place, carrying whole turns.

```cpp
constexpr MultiTurn& operator+=(TurnStep step);
```

- `operator-=(step);`: Moves the angle back by a step in place, carrying whole turns.

```cpp
constexpr MultiTurn& operator-=(TurnStep step);
```

- `from_count(count_in);`: Makes an angle of a count of 2⁻³² turn.

```cpp
static constexpr MultiTurn from_count(int64_t count_in);
```

- `from_radians(rad);`: Makes the angle of `rad` radians, rounded to 2⁻³² turn (0 for an angle that is not finite, or of 2³⁰ turns or more).

```cpp
static constexpr MultiTurn from_radians(T rad);
```

## SplitReal

Holds a real number as an exact integer part and a floating-point remainder.

For quantities that accumulate small steps over a large range: a multi-turn shaft angle (turns), a multi-period encoder or linear-scale position (periods), odometry (metres), metered energy (joules over decades). A plain float keeps relative precision, so it loses absolute resolution every time the value doubles — and once the total dwarfs the step, adding the step changes nothing. Here the integer part is exact and the remainder stays in [−0.5, 0.5), so the resolution is the remainder's (≈6·10⁻⁸ units for float) whatever the magnitude, up to ±2⁶³ units (the integer part wraps modulo 2⁶⁴ past that, like a hardware counter).

It is an affine type, like a time point: the difference of two values is a plain `T`, and a value plus a `T` is a value. Keep differences, not values, in vectors and filter states — estimators hold their state relative to an anchor and controllers work on errors — so the type never needs to be a matrix element. A difference is exact while the two values are within 2²⁴ units (float) of each other.

The remainder's range matches a wrapped angle in turns: for a rotary axis counted in turns, `frac` is the single-turn angle.

A plain `T` converts implicitly (no information is lost, as float → double), so a reference or setpoint near zero can be written as a number. It is deliberately not an aggregate: brace elision would otherwise let `{0, v, t}` fill `whole` and `frac` of a `SplitReal` member from a struct's later fields.

| Field | Type | Meaning |
| --- | --- | --- |
| `whole` | `int64_t` | Exact integer part. |
| `frac` | `T` | Remainder, in [−0.5, 0.5). |

- `SplitReal(value);`: Splits a plain value into its integer part and remainder; implicit, since nothing is lost.

```cpp
constexpr SplitReal(T value);
```

- `SplitReal(whole_in, frac_in);`: Makes a value of an integer part and a remainder of any size, normalized.

```cpp
constexpr SplitReal(int64_t whole_in, T frac_in);
```

- `value();`: Returns the value as one number: lossy for large magnitudes, so prefer differences.

```cpp
constexpr T value() const;
```

- `operator+=(step);`: Adds a step in place, carrying whole units into the integer part.

```cpp
constexpr SplitReal& operator+=(T step);
```

- `operator-=(step);`: Subtracts a step in place, borrowing whole units from the integer part.

```cpp
constexpr SplitReal& operator-=(T step);
```

- `as<U>();`: Returns the same value with its remainder in `U`.

```cpp
template<typename U>
constexpr SplitReal<U> as() const;
```

## Functions

- `operator+(a, b);`: Adds two steps, wrapping as the count does.

```cpp
constexpr TurnStep operator+(TurnStep a, TurnStep b);
```

- `operator-(TurnStep a, TurnStep b);`: Subtracts a step, wrapping as the count does.

```cpp
constexpr TurnStep operator-(TurnStep a, TurnStep b);
```

- `operator*(step, n);`: Multiplies a step by a whole number `n`, exactly: a ratio that is not whole scales the turns the step is formed from.

```cpp
template<typename I>
    requires damp::is_integral_v<I>
constexpr TurnStep operator*(TurnStep step, I n);
```

- `operator*(n, step);`: Multiplies a step by a whole number of ticks.

```cpp
template<typename I>
    requires damp::is_integral_v<I>
constexpr TurnStep operator*(I n, TurnStep step);
```

- `operator==(const TurnStep&, const TurnStep&);`: Compares two steps exactly, count for count.

```cpp
constexpr bool operator==(const TurnStep&, const TurnStep&);
```

- `operator+(phase, step);`: Advances a phase by a step, wrapping at one turn.

```cpp
constexpr TurnPhase operator+(TurnPhase phase, TurnStep step);
```

- `operator-(phase, step);`: Moves a phase back by a step, wrapping at one turn.

```cpp
constexpr TurnPhase operator-(TurnPhase phase, TurnStep step);
```

- `operator-(TurnPhase a, TurnPhase b);`: Returns the signed difference `a` − `b` the short way round, in turns, in [−½, ½] as `turns()` reads it.

```cpp
constexpr T operator-(TurnPhase a, TurnPhase b);
```

- `operator==(const TurnPhase&, const TurnPhase&);`: Compares two phases exactly, count for count.

```cpp
constexpr bool operator==(const TurnPhase&, const TurnPhase&);
```

- `sincos_turns(phase);`: Returns the sine and cosine of a `TurnPhase`, sin(2πθ) and cos(2πθ), `.sin` and `.cos`.

```cpp
template<typename T>
constexpr SinCos<T> sincos_turns(TurnPhase<T> phase);
```

The quadrant is the count's top bits and the remainder an integer, so the reduction is exact and needs no floating-point rounding step. The remainder's rounding to `T` adds to the error of `sincos_turns` on a `T`: 8.8e-8 in float, against its 7.2e-8. Exactly 0 and ±1 at each quarter turn. A platform with trig hardware overrides `MathBackend<T>::sincos_phase`.

- `operator+(angle, step);`: Advances an angle by a step, carrying whole turns.

```cpp
constexpr MultiTurn operator+(MultiTurn angle, TurnStep step);
```

- `operator-(angle, step);`: Moves an angle back by a step, carrying whole turns.

```cpp
constexpr MultiTurn operator-(MultiTurn angle, TurnStep step);
```

- `operator-(MultiTurn a, MultiTurn b);`: Returns the difference `a` − `b` in turns: exact before the one rounding to `T`.

```cpp
constexpr T operator-(MultiTurn a, MultiTurn b);
```

- `operator==(const MultiTurn&, const MultiTurn&);`: Compares two angles exactly, turns and count.

```cpp
constexpr bool operator==(const MultiTurn&, const MultiTurn&);
```

- `operator+(r, step);`: Adds a step, carrying whole units into the integer part.

```cpp
constexpr SplitReal operator+(SplitReal r, T step);
```

- `operator-(r, step);`: Subtracts a step, borrowing whole units from the integer part.

```cpp
constexpr SplitReal operator-(SplitReal r, T step);
```

- `operator-(SplitReal a, SplitReal b);`: Returns the difference `a` − `b` as a plain number.

```cpp
constexpr T operator-(const SplitReal& a, const SplitReal& b);
```

- `operator==(const SplitReal&, const SplitReal&);`: Compares two values exactly, part for part.

```cpp
constexpr bool operator==(const SplitReal&, const SplitReal&);
```

## See also

- `SplitReal` for an exact count with a floating-point remainder in any other unit
