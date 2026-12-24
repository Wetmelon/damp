# TransferFunction

Holds a SISO transfer function, num(s)/den(s) or num(z)/den(z), as its two polynomials.

Header <damp/systems/transfer_function.hpp>, Category LTI models

## Description

Coefficients are highest power first, as in MATLAB®'s tf: `den[0]` multiplies the highest power, and the last entry is the constant term. The same holds for the numerator, so `TransferFunction{.num = {1.0, 2.0}, .den = {1.0, 3.0, 2.0}}` is (s + 2)/(s² + 3s + 2). The braces give the sizes and the scalar.

There is no sample time: a design that takes a `TransferFunction` reads it as continuous, and takes the sample time beside it.

```cpp
constexpr double           kTs = 0.01;                                     // [s]
constexpr TransferFunction plant{.num = {1.0}, .den = {1.0, 3.0, 2.0}};    // 1/((s + 1)(s + 2))
constexpr auto             res = design::pid(plant, kTs, design::PolePlacement{.omega = 4.0, .zeta = 0.8, .omega_i = 2.0});
```

## Object functions

- `as<U>();`: Converts the coefficients to the scalar U.

```cpp
template<typename U>
constexpr TransferFunction<Nnum, Nden, U> as() const;
```

- `to_state_space();`: Realizes the transfer function as a `StateSpace` in controllable companion form.

```cpp
constexpr damp::optional<StateSpace<Nden - 1, 1, 1, T>> to_state_space() const;
```

Realizes $G = \mathrm{num}/\mathrm{den}$ as a SISO `StateSpace` with `Nden − 1` states. The transfer function must be proper (`Nnum ≤ Nden`, checked at compile time), with a leading denominator coefficient that is not 0. A biproper one sets $D = \mathrm{num}[0]/\mathrm{den}[0] $.

Only an exactly zero leading coefficient is refused: polynomial coefficients scale as powers of the frequency unit, so no threshold on their size holds in every unit.

Returns: A continuous realization (Ts = 0), or an empty optional where den[0] = 0 (a padded or improper array).

Note

Compare with MATLAB®'s tf2ss, or ss(tf(...)), in companion form.

#### See also

- `to_observable_canonical_form`, the dual realization.

- `to_controllable_canonical_form();`: Realizes the transfer function in controllable canonical form, as `to_state_space()` does.

```cpp
constexpr damp::optional<StateSpace<Nden - 1, 1, 1, T>> to_controllable_canonical_form() const;
```

The controllable companion form by its canonical name.

- `to_observable_canonical_form();`: Realizes the transfer function as a `StateSpace` in observable companion form.

```cpp
constexpr damp::optional<StateSpace<Nden - 1, 1, 1, T>> to_observable_canonical_form() const;
```

The dual of `to_state_space()`, $A_o = A_c^\top,\; B_o = C_c^\top,\; C_o = B_c^\top$, $D$ unchanged, so the denominator coefficients sit in the last column of A and the numerator coefficients in B. Same transfer function and poles; (A, C) is observable by construction, which suits an observer or Kalman design the way the controllable form suits state feedback.

Returns: A continuous realization (Ts = 0), or an empty optional where `to_state_space()` gives one.

Note

Compare with MATLAB®'s canon(sys, 'companion') on the transposed system.

#### References

- "Linear System Theory and Design" (Chen, 1999), §7.2

## Related functions

The functions of its header are on Conversions and connections.

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `num` | `damp::array<T, Nnum>` | Numerator coefficients, highest power of s (or z) first. |
| `den` | `damp::array<T, Nden>` | Denominator coefficients, highest power of s (or z) first. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Nnum` | Number of numerator coefficients. |
| `Nden` | Number of denominator coefficients. |
| `T` | Scalar type (default double). |
