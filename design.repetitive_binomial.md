# design::repetitive_binomial

Designs a repetitive controller whose robustness filter is a zero-phase binomial filter of half-width `M`. Its taps are $q_i = q\,\binom{2M}{M+i} / 4^M$, with the spec's `q` as the DC gain. `M = 1` gives `q * [1, 2, 1] / 4`, and `M = 2` gives `q * [1, 4, 6, 4, 1] / 16`. The filter rolls the model's gain off at the high harmonics for robust stability and keeps nearly full rejection of the low ones, so it is the standard choice over a scalar `Q`. The rest is as on `design::repetitive`.

Header <damp/controllers/repetitive.hpp>, Category PID and single-loop control

## Description

- `design::repetitive_binomial<M, MaxPeriod>(spec, Ts, opts...);`: Designs a plug-in repetitive controller with a binomial zero-phase FIR robustness filter, deployed at Ts.

```cpp
template<size_t M, size_t MaxPeriod = 0, typename T = double, typename... Opts>
constexpr RepetitiveResult<T, M, MaxPeriod> design::repetitive_binomial(
    const RepetitiveSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `M` | template argument, `size_t` | Half-width of the FIR robustness filter (the binomial order), the result's MaxQHalf. |
| `MaxPeriod` | template argument, `size_t`, default `0` | Buffer capacity in samples for a design made at start-up, at least N + M; 0 for a `constexpr` design. |
| `spec` | `RepetitiveSpec<T>` | Fundamental frequency ω₀, learning gain `k_rc`, binomial filter scale q, and phase lead (requiring m + M < N). |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | None: an option does not compile, as on `design::repetitive`. |

## Output arguments

Design result (`RepetitiveResult`) holding the period N, learning gain, binomial filter taps, and phase lead in whole samples.

| Member | Meaning |
| --- | --- |
| `config` | Period N, learning gain, robustness filter taps, and whole-sample phase lead. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `RepetitiveController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | As on `design::repetitive`, and also where `m + M ≥ N`, as the filter's window on the memory must lie in the past, or, with a `MaxPeriod`, where `N + M` is above it. |

## Algorithm

The robustness filter is a zero-phase FIR with symmetric taps,

$$
Q(z) = \sum_{i=-M}^{M} q_i z^{-i},\qquad q_i = q_{-i} .
$$

It keeps near-unity gain on the low harmonics, so rejection there is nearly full, and rolls off to about 0 near Nyquist for robust stability. It adds no phase. It can run inside the loop because $Q$ multiplies the signal delayed by $N$ samples: its future taps read samples that are already in the buffer, as long as $m + M < N$.
