# Biquad

Runs a second-order IIR section, such as a notch or a band-pass.

Header <damp/filters/biquad.hpp>, Category Biquads and cascades

## Description

Call `step(x)` once per sample period. Any design that returns a `BiquadResult` runs on it: a notch, a band-pass, an all-pass, a second-order low-pass or high-pass, a peaking section, a shelf, or a second-order model converted with `design::to_coeffs`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTs);

static constinit Law<kNotch, float> notch; // the coefficients are constants of the type
float clean = notch.step(sample);          // once per sample, on each reading

// A notch that follows a resonance: f_resonance [Hz] as an estimate of it moves
static constinit Biquad<float> tracking{kNotch}; // the coefficients are members, which set_gains changes
if (!tracking.set_gains(design::notch({.center = f_resonance, .Q = 5.0f}, static_cast<float>(kTs)))) {
    // refused, a center at or past Nyquist: the notch stays where it was
}

// Taps of your own, [b, a] = butter(2, 0.1) in MATLAB® or SciPy, with a[0] = 1: the sums are left out
static constinit Biquad<float> mine{
    {.b0 = 0.0200834f, .b1 = 0.0401667f, .b2 = 0.0200834f, .a1 = -1.5610181f, .a2 = 0.6413515f, .Ts = 1e-3f}};
```

A design fills the sums at z = 1 and 1 − a2 of its `BiquadResult`, and the section runs on them: it keeps its gain at DC and its poles in float, designed in float or in double, down to about fc·Ts = 5e-5, where a second-order design in float is refused. Taps of your own, such as those of MATLAB® or SciPy, run as they are: leave the three sums out, as the last lines of the example do.

`set_gains` and the constructor from another `Biquad` need the coefficients as members: the runtime itself or `Law<kRes, T>::Tunable`. `Law<kRes, T>` holds them as constants of its type and has neither.

The delay line starts at 0, as if the input had been 0 before the first sample. A design that failed does not compile where the filter is constant-evaluated, as above. At run time, and without a design, the filter outputs 0 and `valid()` is false.

Note

The tick does not test its input. A sample that is not finite stays in the delay line, and in every output, until `reset()`. Check the readings before the filter, with `damp::isfinite`.

## Designs

| Design | What it does |
| --- | --- |
| `allpass` | Designs a second-order all-pass, which shifts the phase around one frequency and leaves the gain at 1. |
| `bandpass` | Designs a second-order band-pass, which passes a band around one frequency and rejects DC and high frequencies. |
| `highpass_2nd` | Designs a second-order high-pass with a quality factor you set, which removes the DC part and the slow drift of a signal. |
| `highshelf` | Designs a high shelf, which boosts or cuts every frequency above a corner. |
| `lowpass_2nd` | Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per decade above its cutoff. |
| `lowshelf` | Designs a low shelf, which boosts or cuts every frequency below a corner. |
| `notch` | Designs a notch, which removes a narrow band around one frequency. |
| `peaking` | Designs a peaking section, which boosts or cuts a band around one frequency. |
| `to_coeffs` | Converts a first-order or second-order model to the coefficients of the section that runs it. |

## Construction

- `Biquad();`: Constructs a filter with no design: it outputs 0 and is not `valid()` until `set_gains` installs one.

```cpp
constexpr Biquad();
```

- `Biquad(BiquadResult<T> result);`: Constructs the filter from its design.

```cpp
constexpr Biquad(const design::BiquadResult<T>& result);
```

A design that `set_gains` would refuse does not compile when constant-evaluated. At run time the filter outputs 0 and is not `valid()`.

- `Biquad(BiquadResult<U> result);`: Constructs the filter from a design in another scalar: its sums at z = 1 are formed in that scalar and rounded once.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr Biquad(const design::BiquadResult<U>& result);
```

- `Biquad(o);`: Constructs the filter from one in another scalar, its coefficients and its delay line converted.

```cpp
template<typename U, typename G>
constexpr Biquad(const Biquad<U, G>& o);
```

From a `Law<kRes, T>`, which keeps no last output step, the first `set_gains` after it retunes from a delay line whose last step is 0: its output departs by about the change in 1 − a2 times that step, once.

## Object functions

- `step(x);`: Filters one sample and returns the output.

```cpp
constexpr T step(T x);
```

- `reset();`: Clears the delay line and keeps the coefficients.

```cpp
constexpr void reset();
```

- `reset(x);`: Starts the filter at rest on a constant input `x`: a step(x) gives `x` times the gain at DC, with no transient.

```cpp
constexpr bool reset(T x);
```

Use it to start a sensor's filter on its first reading. A filter with a pole at z = 1 has no such rest, and starts from an output of 0.

Returns: True when it restarted. False, with nothing changed, for a value that is not finite.

- `last_output();`: Returns the last output, y[n−1] of the delay line.

```cpp
constexpr T last_output() const;
```

- `valid();`: Returns true when the filter runs a design, false when default-constructed or built from a design it refused.

```cpp
constexpr bool valid() const;
```

- `gains();`: Returns the coefficients in force and their sample time, as `set_gains` takes them.

```cpp
constexpr design::BiquadResult<T> gains() const;
```

b1 and a1 are formed from the sums at z = 1 the filter holds, each within an ulp of the one installed. Its `success` is false while the filter is not `valid()`.

- `sample_time();`: Returns the sample time its design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `set_gains(result);`: Installs the coefficients of another design, in any scalar, and keeps the delay line.

```cpp
template<typename U>
constexpr bool set_gains(const design::BiquadResult<U>& result);
```

Use it for a notch that follows a resonance.

| Argument | Meaning |
| --- | --- |
| `result` | The design to install. |

Returns: True when it is installed. False, with nothing changed, for a failed design, one whose poles this scalar loses, a coefficient that is not finite, or a Ts that is not finite and positive.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Gains` | Where the coefficients live. Leave it out for members. `Law<kRes, T>` sets it to the constants of its design. |

## Algorithm

The section is the direct form written around z = 1, on the last input and output and their increments, with the numerator and the denominator at z = 1, $\beta = b_0 + b_1 + b_2$ and $\kappa = 1 + a_1 + a_2$, in place of b1 and a1:

$$
d[n] = \beta\,x[n-1] + b_0\,\Delta x[n] - b_2\,\Delta x[n-1] + a_2\,\Delta y[n-1] - \kappa\,y[n-1] + e[n-1],
   \qquad y[n] = y[n-1] + d[n],
$$

with $\Delta x[n] = x[n] - x[n-1]$, $\Delta y[n] = y[n] - y[n-1]$, and e (below) 0 in exact arithmetic. Substituting d gives Direct Form I term for term, $y[n] = b_0\,x[n] + b_1\,x[n-1] + b_2\,x[n-2] - a_1\,y[n-1] - a_2\,y[n-2]$, so the transfer function and the delay line, which `set_gains` keeps, are those of a Direct Form I section; only the rounding differs. β and κ are the design's own, `BiquadResult`'s `b_dc` and `a_dc`, formed without the taps' rounding and rounded to T once, so a design in float or in double run in float keeps its gain at DC.

What it guards against. Far below the sample rate the poles sit next to z = 1: at fc = fs/10⁴, κ is 4e-7, and the Direct Form I terms a1·y and a2·y, near 2 and 1, round by as much as the input adds in a sample, so a float Direct Form I section settles far off its gain at DC. Here every term of d is small where the output settles, βx − κy and the increments, so d is 0 only at the gain at DC.

The rounding of y = y[n−1] + d is fed back (Dattorro 1988): e[n] = d[n] − Δy[n] is what y lost of d, exactly (Fast2Sum, where |d| ≤ |y[n−1]|), and the next increment takes it back. The section holds one value for both,

$$
s[n] = d[n] - (1 - a_2)\,\Delta y[n] = a_2\,\Delta y[n] + e[n],
$$

and adds it to the next d, on 1 − a2, the design's own as β and κ are. In z, with E the rounding, $Y\,A(z) = \ldots - (1 - z^{-1})\,E$: no rounding reaches the gain at DC. Without it, the rounding would reach the output as $(1 - a_2 z^{-1})\,E$, (1 − a2)/κ ulps of y at DC. `set_gains` moves s by the change in a2 times the last increment, which a section on members keeps.

Cost. On `Law<kRes, T>`, a coefficient that is exactly 0 costs no multiplication: the numerator at z = 1 of a high-pass or a band-pass, and b₂ of a first-order section, which then keeps x[n−1], y[n−1], and s. On members the section also keeps y[n−1] − y[n−2], so that `set_gains` keeps the delay line.

Limits. Next to Nyquist the poles approach z = −1, where 1 − a1 + a2 = 2·(1 + a2) − κ cancels, held to an ulp of 4 where a1 holds it to an ulp of 2: a float design within about 8e-5·fs of Nyquist is refused, where the taps alone lose it within about 3e-5·fs.

## References

- "New Recursive Digital Filter Structures Having Very Low Sensitivity and Roundoff Noise" (Agarwal & Burrus, 1975), IEEE Trans. Circuits and Systems 22(12): second-order sections for poles near z = 1, whose coefficient sensitivity and roundoff noise do not grow with the sampling rate
- "Improved Finite Word Length Characteristics in Digital Control Using Delta Operators" (Middleton & Goodwin, 1986), IEEE TAC 31(11): the delta operator, the increment in place of the shift, for better coefficient representation and less roundoff noise
- "The implementation of recursive digital filters for high-fidelity audio" (Dattorro, 1988), J. Audio Eng. Soc. 36(11): error feedback, the rounding of the accumulator fed into the next sample

## See also

- `BiquadCascade`, `FirstOrderSection`
