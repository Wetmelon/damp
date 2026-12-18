# design::repetitive

Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all its harmonics with one delay loop. The loop is the internal model of the periodic signal: a positive-feedback delay line of one fundamental period, $N = \operatorname{round}(2\pi / (\omega_0 T_s))$ samples. That one model puts infinite or nearly infinite loop gain at the fundamental and at every harmonic at once, so it rejects more than a stack of individual resonators does. It sits beside any base controller and adds a correction: `u = base.step(r, y) + rc.step(r - y)`. It takes no options, because the correction is clamped together with the command of the law it adds to, and that law holds the limits. Deploy as `Law<kRes, T>` or construct a `RepetitiveController` from the result.

Header <damp/controllers/repetitive.hpp>, Category PID and single-loop control

## Description

- `design::repetitive<MaxPeriod>(spec, Ts, opts...);`: Designs a plug-in repetitive controller with a scalar robustness filter Q = q, deployed at Ts.

```cpp
template<size_t MaxPeriod = 0, typename T = double, typename... Opts>
constexpr RepetitiveResult<T, 0, MaxPeriod> design::repetitive(
    const RepetitiveSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

This overload computes the period `N`, checks the spec, and uses the scalar robustness filter `Q = q`. It refuses an invalid spec with a status and asserts nothing, so it can be used inside `constexpr` design code. The scalar type follows `Ts`, so a braced spec needs no template argument.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kRep = design::repetitive({.w0 = 2.0 * pi * 50.0}, kTs); // 50 Hz at 10 kHz: N = 200
static constinit Law<kRep, float> rc;                                   // delay buffer of N samples
float u = base.step(r, y) + rc.step(r - y);                             // plug-in correction
```

A design made at start-up, for example from a grid frequency measured at init, names its buffer's capacity as `MaxPeriod`: the largest `N` it may have. Its Law's `::Dense` runs on that buffer, a `RepetitiveController<256, float>` in the example below. A period longer than `MaxPeriod` is refused with `DesignStatus::invalid_parameter`.

```cpp
static const auto kRep = design::repetitive<256>({.w0 = w_measured}, kTs);
Law<kRep, float>::Dense rc{kRep.as<float>()};
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `MaxPeriod` | template argument, `size_t`, default `0` | Buffer capacity in samples for a design made at start-up, whose Law's ::Dense runs on it: at least N. 0 (default) is for a `constexpr` design, whose Law sizes its buffer from N. |
| `spec` | `RepetitiveSpec<T>` | Fundamental frequency ω₀, learning gain `k_rc`, filter DC gain q, and phase lead (with m = round(lead/Ts) < N). |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | None: an option does not compile, as the law it adds to holds the limits. |

## Output arguments

Design result (`RepetitiveResult`) holding the period N, learning gain, robustness filter, and phase lead in whole samples (`RepetitiveConfig::lead_samples`).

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
| `invalid_parameter` | A spec field is out of domain (a lead that is negative, not finite, or `N` samples or more included), the period is below 2 samples, or, with a `MaxPeriod`, the period is longer than it. |

## Algorithm

This is the standard discrete realization, with the robustness filter Q(z) and the phase lead m in whole samples:

$$
w_k = Q(z)\,w_{k-N} + e_k,\qquad u_{rc,k} = k_{rc}\,Q(z)\,w_{k-N+m} .
$$

The memory $w$ is a buffer of $N$ samples. The lead is a time, rounded to $m = \operatorname{round}(\text{lead}/T_s)$ samples, and it applies the correction $m$ samples early to offset the plant's lag. A scalar $Q \in (0, 1]$ lowers the model's gain uniformly over the harmonics, which trades some steady-state rejection for stability where the plant's phase is uncertain. $Q$ filters the output tap as well as the memory, so it multiplies the whole learning loop, and the stability condition is $\|Q(1 - k_{rc} z^m G_o)\|_\infty < 1$, where $G_o$ is the base loop's map from the correction to $y$.

## Compare with MATLAB®

Compare with MATLAB®, which has no single builtin: the internal model is a delay loop, `N = round(2 * pi / (w0 * Ts))`, `w(k) = q * w(k-N) + e(k)` and `u_rc(k) = k_rc * q * w(k-N+m)`.

## References

- S. Hara, Y. Yamamoto, T. Omata, M. Nakano, "Repetitive Control System: A New Type Servo System for Periodic Exogenous Signals," IEEE TAC 33(7), 1988, https://doi.org/10.1109/9.1274
