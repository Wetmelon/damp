# design::repetitive

Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all its harmonics with one delay loop.

Header <damp/controllers/repetitive.hpp>, Category Single-loop control

## Overview

The loop is the internal model of the periodic signal: a positive-feedback delay line of one fundamental period, $N = \operatorname{round}(1 / (f T_s))$ samples. That one model puts infinite or nearly infinite loop gain at the fundamental and at every harmonic at once, so it rejects more than a stack of individual resonators does. Use it where the disturbance has many harmonics, such as a rectifier's load on an inverter or a cogging torque; for a few harmonics, a `design::pr` with `Harmonics` targets each one. It sits beside any base controller and adds a correction: `u = base.step(r, y) + rc.step(r - y)`. It takes no limits, because the correction is clamped together with the command of the law it adds to, and that law holds them. Deploy as `Law<kRes, T>` or construct a `RepetitiveController` from the result.

## Example

```cpp
constexpr double kTs = 1e-4;
// at 10 kHz: N = 200
constexpr auto kRep = design::repetitive({.frequency = 50.0}, kTs, design::BinomialFilter{.half_width = 2});
static constinit Law<kRep, float> rc; // delay buffer of N + 2 samples
float u = base.step(r, y) + rc.step(r - y); // base: the loop's own law, such as a PR; rc adds its correction
```

## Description

- `design::repetitive(spec, Ts, opts...);`: Designs a plug-in repetitive controller, which rejects a periodic disturbance and all its harmonics, deployed at Ts.

```cpp
template<size_t MaxPeriod = 0, typename T = double, typename... Opts>
constexpr auto design::repetitive(const RepetitiveSpec<T>& spec, T Ts, const Opts&... opts);
```

The robustness filter is the scalar `Q = q`, or with a `BinomialFilter` among the options a zero-phase binomial FIR of the spec's `q` DC gain, the standard choice. The design refuses an invalid spec with a status and asserts nothing, so it can be used inside `constexpr` design code. The scalar type follows `Ts`, so a braced spec needs no template argument.

A design made at start-up, for example from a grid frequency measured at init, names its buffer's capacity as `MaxPeriod`: the largest `N` plus the filter's half-width it may have. Its Law's `::Dense` runs on that buffer, a `RepetitiveController<256, float>` in the example below. A period longer than `MaxPeriod` is refused with `DesignStatus::invalid_parameter`. A `constexpr` design that names one gives its Law's `::Tunable` that buffer, so `set_frequency()` follows a frequency that drops.

```cpp
static const auto kRep = design::repetitive<256>({.frequency = f_measured}, kTs);
Law<kRep, float>::Dense rc{kRep.as<float>()};
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `RepetitiveSpec<T>` | Fundamental frequency [Hz], learning gain `k_rc`, filter DC gain q, and phase lead (with m = round(lead/Ts) < N). |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### More

- `BinomialFilter`: Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics.

#### On design::repetitive

The robustness filter, a zero-phase binomial FIR of half-width M, its taps scaled by the spec's `q`. The lead in samples plus M must be below N, and `N + M` within a `MaxPeriod` named.

Read more about BinomialFilter →

Its result has no `to_state_space()`, as its model would have a state for each sample of the period, so `design::loop_margins` takes no loop with it. The condition on its loop is under Algorithm.

It takes no limits, `OperatingPoint`, or `Handover`, as it adds a correction to a law and never drives the plant alone. Give the point and the `Handover` to that law's design, and the `ActuatorLimits` and `ActuatorRateLimits` to `design::augment(law, rep, opts...)`, which clamps the sum and holds both against it.

## Output arguments

Design result (`RepetitiveResult`) holding the period N, learning gain, robustness filter, and phase lead in whole samples (`RepetitiveGains::lead_samples`), and Ts.

| Member | Meaning |
| --- | --- |
| `gains` | Period N, learning gain, robustness filter taps, and whole-sample phase lead. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr RepetitiveResult<damp::remove_const_t<U>, MaxQHalf, MaxPeriod> as() const;
```

The result runs as `RepetitiveController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A spec field is out of domain (a lead that is negative, not finite, or `N` samples or more with the filter's half-width included), the period is below 2 samples, a `BinomialFilter`'s half-width is above its `MaxHalfWidth`, or, with a `MaxPeriod`, the period plus the half-width is longer than it. |

## Algorithm

This is the standard discrete realization, with the robustness filter Q(z) and the phase lead m in whole samples:

$$
w_k = Q(z)\,w_{k-N} + e_k,\qquad u_{rc,k} = k_{rc}\,Q(z)\,w_{k-N+m} .
$$

The memory $w$ is a buffer of $N$ samples. The lead is a time, rounded to $m = \operatorname{round}(\text{lead}/T_s)$ samples, and it applies the correction $m$ samples early to offset the plant's lag. A scalar $Q \in (0, 1]$ lowers the model's gain uniformly over the harmonics, which trades some steady-state rejection for stability where the plant's phase is uncertain. A zero-phase FIR, $Q(z) = \sum_{i=-M}^{M} q_i z^{-i}$ with $q_i = q_{-i}$, keeps near-unity gain on the low harmonics and rolls off near Nyquist. It can run inside the loop because it multiplies the signal delayed by $N$ samples: its future taps read samples already in the buffer, as long as $m + M < N$. $Q$ filters the output tap as well as the memory, so it multiplies the whole learning loop, and the stability condition is $\|Q(1 - k_{rc} z^m G_o)\|_\infty < 1$, where $G_o$ is the base loop's map from the correction to $y$.

## Compare with MATLAB®

Compare with MATLAB®, which has no single builtin: the internal model is a delay loop, `N = round(1 / (f * Ts))`, `w(k) = q * w(k-N) + e(k)` and `u_rc(k) = k_rc * q * w(k-N+m)`.

## References

- "Repetitive control system: a new type servo system for periodic exogenous signals" (Hara, Yamamoto, Omata & Nakano, 1988), IEEE Trans. Automatic Control 33(7), doi:10.1109/9.1274
