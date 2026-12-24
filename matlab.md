# MATLAB® names

The `matlab::` names, for Control System Toolbox habits. Include `damp/workbench.hpp`. Each calls Damp's own function, so its argument order, defaults, and result are Damp's: these are MATLAB®'s names, not drop-in MATLAB®. Where MATLAB® returns a bare gain or matrix, the name does too; a design returns its result, whose `success` and `status` say whether it worked.

Header <damp/matlab.hpp>

## Creating models

- `matlab::tf(array<T, Nnum> num, array<T, Nden> den);`: MATLAB®-style transfer function constructor.

```cpp
template<size_t Nnum, size_t Nden, typename T = double>
constexpr TransferFunction<Nnum, Nden, T> tf(const damp::array<T, Nnum>& num,
                                             const damp::array<T, Nden>& den);
```

Coefficients are highest power of s or z first, as MATLAB®'s: MATLAB® tf([1 2], [1 3 2]) is matlab::tf({1.0, 2.0}, {1.0, 3.0, 2.0}), (s + 2)/(s² + 3s + 2).

- `matlab::tf(TNum[Nnum] num, TDen[Nden] den);`: MATLAB®-style transfer function constructor from braced coefficient lists.

```cpp
template<typename TNum, size_t Nnum, typename TDen, size_t Nden>
constexpr TransferFunction<Nnum, Nden, std::common_type_t<TNum, TDen>> tf(
    const TNum (&num)[Nnum],
    const TDen (&den)[Nden]);
```

Enables calls like: tf({1.0, 2.0}, {1.0, 3.0, 2.0}) Coefficients are highest power of s or z first, as MATLAB®'s.

- `matlab::ss(A, B, C, D, Ts);`: MATLAB®-style state-space model constructor.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double>
constexpr StateSpace<NX, NU, NY, T> ss(const Matrix<NX, NX, T>& A,
                                       const Matrix<NX, NU, T>& B,
                                       const Matrix<NY, NX, T>& C,
                                       const Matrix<NY, NU, T>& D = Matrix<NY, NU, T>::zeros(),
                                       T Ts = T{0});
```

Builds a StateSpace from (A, B, C, D) with an optional sampling period (Ts = 0 for continuous, > 0 for discrete). Process/measurement noise channels are omitted (NW = NV = 0); construct StateSpace directly for those.

Note

Compare with MATLAB®'s sys = ss(A, B, C, D) / ss(A, B, C, D, Ts).

- `matlab::zpk(z, p, k);`: MATLAB®-style zero-pole-gain model constructor.

```cpp
template<size_t Nz, size_t Np, typename T = double>
constexpr ZPK<Nz, Np, T> zpk(const damp::array<damp::complex<T>, Nz>& z,
                             const damp::array<damp::complex<T>, Np>& p,
                             T k);
```

| Argument | Meaning |
| --- | --- |
| `z` | Zeros,. |
| `p` | Poles,. |
| `k` | Scalar gain. |

Note

Compare with MATLAB®'s sys = zpk(z, p, k).

- `matlab::pid(Kp, Ki, Kd, Tf);`: MATLAB®-style parallel-form continuous PID constructor.

```cpp
template<typename T = double>
constexpr design::PIDGains<T> pid(T Kp, T Ki = T{0}, T Kd = T{0}, T Tf = T{0});
```

Returns the continuous design::PIDGains, as the rest of the PID family (pidstd, pidstd2, make1DOF, make2DOF, pidtune) does; `Tf` is the derivative filter time constant (0 = unfiltered). Deploy with `PIDController{matlab::c2d(matlab::pid(...), Ts)}`, which ticks at Ts with step(r, y), or at a period measured each tick with step(r, y, dt). The design's own spelling is design::pid(design::Parallel{…}, Ts, opts...).

Note

Compare with MATLAB®'s C = pid(Kp, Ki, Kd, Tf). MATLAB®'s filter coefficient N maps to Tf = 1/N.

- `matlab::pidstd(Kp, Ti, Td, N);`: Standard-form continuous PID constructor (1-DOF).

```cpp
template<typename T = double>
constexpr design::PIDGains<T> pidstd(T Kp, T Ti, T Td = T{0}, T N = T{0});
```

Maps industrial standard form

$$
C(s) = K_p\Bigl(1 + \frac{1}{T_i s} + \frac{T_d s}{1+(T_d/N)s}\Bigr)
$$

to the shipped parallel `design::PIDGains` with $K_i = K_p/T_i$, $K_d = K_p T_d$, $T_f = T_d/N$ when `N` > 0 (else unfiltered). `N` = 0 (the default) means no derivative filter, matching MATLAB®'s default N = ∞. `Ti` <= 0 yields $K_i = 0$ (P/PD).

Deploy with matlab::c2d(gains, Ts) → PIDController, as the other PID constructors.

Note

Compare with MATLAB®'s C = pidstd(Kp, Ti, Td, N) (default N = ∞, spelled 0 here).

#### See also

- `design::Standard`, the design's own standard form
- `pidstd2` for the 2-DOF standard-form variant

- `matlab::pidstd2(Kp, Ti, Td, N, b, c);`: Standard-form continuous 2-DOF PID constructor.

```cpp
template<typename T = double>
constexpr design::PIDGains<T> pidstd2(T Kp, T Ti, T Td = T{0}, T N = T{0}, T b = T{1}, T c = T{1});
```

Same Ti/Td → Ki/Kd map as `pidstd`, with proportional/derivative setpoint weights `b` and `c` (see `design::PIDGains`). Both default to 1, as MATLAB®'s; c = 0 puts the derivative on the measurement (PI-D).

Note

Compare with MATLAB®'s C = pidstd2(Kp, Ti, Td, N, b, c).

#### See also

- `pidstd`, make1DOF, make2DOF

- `matlab::make1DOF(r);`: Force 1-DOF setpoint weights on a PID design result (b=c=1).

```cpp
template<typename T = double>
constexpr design::PIDGains<T> make1DOF(design::PIDGains<T> r);
```

Note

Compare with MATLAB®'s make1DOF (Control System Toolbox).

- `matlab::make2DOF(r, b, c);`: Apply 2-DOF setpoint weights on a PID design result.

```cpp
template<typename T = double>
constexpr design::PIDGains<T> make2DOF(design::PIDGains<T> r, T b = T{1}, T c = T{1});
```

`b` and `c` default to 1, as MATLAB®'s, so make2DOF(r) keeps the response of r; c = 0 puts the derivative on the measurement (PI-D).

Note

Compare with MATLAB®'s make2DOF(C1, b, c) (Control System Toolbox).

## Model conversion

- `ss2tf(StateSpace<NX, 1, 1, T, NW, NV> sys);`: Converts a SISO state-space model to a transfer function, as `to_transfer_function` does.

```cpp
template<size_t NX, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr TransferFunction<NX + 1, NX + 1, T> ss2tf(const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

Note

Compare with MATLAB®'s ss2tf.

- `ss2tf(StateSpace<NX, 1, 1, T, NW, NV> sys);`: Converts a SISO state-space model to a transfer function, as `to_transfer_function` does.

```cpp
template<size_t NX, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr TransferFunction<NX + 1, NX + 1, T> ss2tf(const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

Note

Compare with MATLAB®'s ss2tf.

- `ss2tf(StateSpace<NX, 1, 1, T, NW, NV> sys);`: Converts a SISO state-space model to a transfer function, as `to_transfer_function` does.

```cpp
template<size_t NX, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr TransferFunction<NX + 1, NX + 1, T> ss2tf(const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

Note

Compare with MATLAB®'s ss2tf.

- `matlab::tf2zpk(tf);`: MATLAB® short alias for to_zpk (transfer function → zero-pole-gain).

```cpp
template<size_t Nnum, size_t Nden, typename T = double>
constexpr auto tf2zpk(const TransferFunction<Nnum, Nden, T>& tf);
```

Note

Compare with MATLAB®'s [z, p, k] = tf2zpk(b, a) / zpk(tf).

- `matlab::zpk2tf(sys);`: MATLAB® short alias for ZPK::to_transfer_function.

```cpp
template<size_t Nz, size_t Np, typename T = double>
constexpr TransferFunction<Nz + 1, Np + 1, T> zpk2tf(const ZPK<Nz, Np, T>& sys);
```

Note

Compare with MATLAB®'s [b, a] = zpk2tf(z, p, k) / tf(zpk).

- `matlab::ss2zpk(sys);`: MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain).

```cpp
template<size_t NX, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr StateSpaceZPKResult<NX, T> ss2zpk(const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

Note

Compare with MATLAB®'s [z, p, k] = ss2zpk(A, B, C, D) / zpk(ss).

- `matlab::tf2sos(array<T, NB> b, array<T, NA> a);`: MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors.

```cpp
template<size_t NB, size_t NA, typename T = double>
constexpr auto tf2sos(const damp::array<T, NB>& b, const damp::array<T, NA>& a);
```

`b` and `a` are as MATLAB® takes them, ascending powers of z⁻¹ (b(1) + b(2)z⁻¹ + …), the shorter one padded with trailing zeros: MATLAB® tf2sos([1 3 3 1]/6, [3 0 1 0]/3) is matlab::tf2sos({1.0 / 6, 0.5, 0.5, 1.0 / 6}, {1.0, 0.0, 1.0 / 3, 0.0}). Run the result with BiquadCascade. MATLAB®'s vectors name no sample time, so the result's Ts is 1: one sample.

Note

Compare with MATLAB®'s sos = tf2sos(b, a): order 'up', the gain in the first section.

#### See also

- `design::second_order_sections`

- `matlab::tf2sos(TB[NB] b, TA[NA] a);`: MATLAB®-style tf2sos from braced coefficient lists, ascending powers of z⁻¹.

```cpp
template<typename TB, size_t NB, typename TA, size_t NA>
constexpr auto tf2sos(const TB (&b)[NB], const TA (&a)[NA]);
```

Note

Compare with MATLAB®'s sos = tf2sos(b, a).

- `matlab::zp2sos(z, p, k);`: MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos.

```cpp
template<size_t Nz, size_t Np, typename T = double>
constexpr auto zp2sos(const damp::array<damp::complex<T>, Nz>& z,
                      const damp::array<damp::complex<T>, Np>& p,
                      T k);
```

Note

Compare with MATLAB®'s sos = zp2sos(z, p, k).

#### See also

- `design::second_order_sections`

- `matlab::ss2ss(sys, transform);`: MATLAB® ss2ss(sys, T): the model in the state z = T·x.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, NU, NY, T, NW, NV> ss2ss(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const Matrix<NX, NX, T>& transform);
```

Note

Forwards to damp::similarity_transform. Compare with MATLAB®'s ss2ss(sys, T).

- `matlab::canon(sys);`: MATLAB® canon(sys) / canon(sys, 'modal'): real modal canonical form and its transform.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, NU, NY, T, NW, NV> canon(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Forwards to damp::modal_form; MATLAB®'s default form is 'modal'. Compare with MATLAB®'s [csys, T] = canon(sys, 'modal'): csys = result.sys, T = result.transform.

- `matlab::canon(sys, type);`: MATLAB® canon(sys, type): 'modal' or 'companion' canonical form and its transform.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateTransformResult<NX, NU, NY, T, NW, NV> canon(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    std::string_view type);
```

Note

Forwards to damp::modal_form or damp::companion_form (SISO only); any other type, or 'companion' on a MIMO model, is refused with DesignStatus::invalid_parameter. Compare with MATLAB®'s [csys, T] = canon(sys, type).

- `matlab::ssbal(sys);`: MATLAB® ssbal: diagonal state balancing of [A B; C 0].

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateScaling<NX, NU, NY, T, NW, NV> ssbal(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Forwards to damp::balance_states. Compare with MATLAB®'s [sysb, T] = ssbal(sys): T = diag(1 / scale()).

- `matlab::prescale(sys);`: MATLAB® prescale: diagonal state scaling that balances A, B, and C.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateScaling<NX, NU, NY, T, NW, NV> prescale(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Forwards to damp::balance_states, the ssbal-style balance. MATLAB®'s prescale(sys) chooses its factors over a frequency band; both return a scaled model and the scaling.

- `matlab::c2d(gains, Ts);`: MATLAB®-style c2d of a continuous PID: the design at `Ts` that PIDController runs.

```cpp
template<typename T>
constexpr design::PIDResult<T> c2d(const design::PIDGains<T>& gains, T Ts);
```

The gains of `gains`, their filter, setpoint weights, and tracking time, at the sample period `Ts` with unbounded limits (a result's `limits`, or the runtime's set_limits, bounds them): design::pid(design::Parallel{…}, Ts, DerivativeFilter, SetpointWeights, AntiWindup). The runtime's integral and derivative are backward Euler. Refused as that design refuses: Ts not finite and positive (invalid_sample_time), a gain, a Tf, or a tracking time out of its domain (invalid_parameter).

Note

Compare with MATLAB®'s c2d(C, Ts) on a pid object, with IFormula and DFormula 'BackwardEuler'.

- `matlab::c2d(tf_sys, sampling_time, method);`: MATLAB®-style c2d for SISO transfer functions.

```cpp
template<size_t Nnum, size_t Nden, typename T = double>
constexpr DiscretizationResult<Nden - 1, 1, 1, T> c2d(
    const TransferFunction<Nnum, Nden, T>& tf_sys,
    T sampling_time,
    DiscretizationMethod method = DiscretizationMethod::ZOH);
```

Realizes the TF then discretizes. Refused with DesignStatus::singular if the realization fails (den[0] = 0), otherwise with damp::discretize's status.

- `matlab::c2d(sys, sampling_time, method, prewarp_frequency);`: MATLAB® interface function c2d to discretize a continuous-time state-space system.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> c2d(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T sampling_time,
    DiscretizationMethod method = DiscretizationMethod::ZOH,
    T prewarp_frequency = T{0});
```

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous-time state-space model (Ts should be 0). |
| `sampling_time` | Desired sampling period for discrete system. |
| `method` | Discretization method (ZOH or Tustin). |
| `prewarp_frequency` | [rad/s] Tustin pre-warp frequency (c2dOptions 'PrewarpFrequency'); 0 for none. |

Returns: Discrete StateSpace and status, as damp::discretize (e.g. DesignStatus::singular for a singular Tustin factor).

- `matlab::d2c(sys, method, prewarp_frequency);`: MATLAB® d2c: the continuous model a discrete one samples.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> d2c(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    DiscretizationMethod method = DiscretizationMethod::ZOH,
    T prewarp_frequency = T{0});
```

Note

Forwards to damp::undiscretize. Compare with MATLAB®'s d2c(sysd, method) and d2cOptions('PrewarpFrequency', w0).

- `matlab::d2d(sys, sampling_time);`: MATLAB® d2d: resample a ZOH-discrete model to a new sample time.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr DiscretizationResult<NX, NU, NY, T, NW, NV> d2d(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T sampling_time);
```

Note

Forwards to damp::resample. Compare with MATLAB®'s d2d(sys, Ts) (ZOH method).

- `matlab::upsample<L>(sys);`: MATLAB® upsample: sys(z) → sys(zᴸ) at Ts / L.

```cpp
template<size_t L, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
    requires(L >= 1)
constexpr StateSpace<NX * L, NU, NY, T, NW, NV> upsample(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Forwards to damp::upsample. Compare with MATLAB®'s upsample(sys, L); L is a template argument here.

- `matlab::pade<N>(T_delay);`: Padé approximation of order N (1 or 2) of the pure delay e^{−sT}.

```cpp
template<size_t N, typename T = double>
    requires(N == 1 || N == 2)
constexpr auto pade(T T_delay);
```

Forwards to design::pade_delay_1st / design::pade_delay_2nd. The order is a template argument because the transfer function's size depends on it; a sampled delay is design::pade_delay_1st({.delay = T}, Ts) / design::pade_delay_2nd({.delay = T}, Ts), or matlab::c2d.

Note

Compare with MATLAB®'s sys = pade(T, N), spelled matlab::pade<N>(T).

#### See also

- `design::pade_delay_1st`, `design::pade_delay_2nd`

- `matlab::thiran<N>(tau, Ts);`: MATLAB® thiran: fractional-delay all-pass of order N for a delay tau at Ts.

```cpp
template<size_t N, typename T>
    requires(N >= 1)
constexpr damp::optional<TransferFunction<N + 1, N + 1, T>> thiran(T tau, T Ts);
```

Note

Forwards to damp::fractional_delay. Compare with MATLAB®'s thiran(tau, Ts), which chooses N = ⌈tau/Ts⌉; here N is a template argument.

## Model simplification

- `matlab::minreal(ZPK<Nz, Np, T> sys, T tol);`: MATLAB® short alias for design::minreal on a ZPK, with its default tolerance √ε.

```cpp
template<size_t Nz, size_t Np, typename T = double>
constexpr design::MinimalZPKResult<Nz, Np, T> minreal(
    const ZPK<Nz, Np, T>& sys,
    T tol = damp::sqrt(eps<T>()));
```

Note

Compare with MATLAB®'s minreal(zpk_sys, tol).

#### See also

- `design::minreal()`

- `matlab::minreal(StateSpace<NX, NU, NY, T, NW, NV> sys, T tol);`: MATLAB® short alias for design::minreal, with its default tolerance √ε.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr design::MinimalRealizationResult<NX, NU, NY, T, NW, NV> minreal(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T tol = damp::sqrt(eps<T>()));
```

Note

Compare with MATLAB®'s minreal(sys, tol).

#### See also

- `design::minreal()`

- `matlab::balreal(sys);`: MATLAB® short alias for design::balanced_realization.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr design::BalancedRealizationResult<NX, NU, NY, T, NW, NV> balreal(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Compare with MATLAB®'s [sysb, g] = balreal(sys).

- `matlab::balred<NR>(sys, method);`: MATLAB® short alias for design::balanced_reduction to NR states.

```cpp
template<size_t NR, size_t NX, size_t NU, size_t NY, size_t NW = 0, size_t NV = 0, typename T = double>
constexpr design::BalancedReductionResult<NR, NU, NY, T, NW, NV> balred(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    design::ModelReductionMethod method = design::ModelReductionMethod::Truncate);
```

Note

Compare with MATLAB®'s balred(sys, NR, balredOptions('StateElimMethod', …)); the default here is Truncate, MATLAB®'s is MatchDC.

- `matlab::modred<Elim>(sys, method);`: MATLAB® short alias for design::eliminate_states (0-based indices).

```cpp
template<size_t... Elim, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<StateSpace<NX - sizeof...(Elim), NU, NY, T, NW, NV>> modred(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    design::ModelReductionMethod method = design::ModelReductionMethod::MatchDC);
```

Note

Compare with MATLAB®'s modred(sys, elim, 'MatchDC'|'Truncate'); MATLAB® indices are 1-based.

- `matlab::hankelsv(sys);`: MATLAB® short alias for design::hankel_singular_values.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr damp::optional<ColVec<NX, T>> hankelsv(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Compare with MATLAB®'s hsv = hankelsv(sys).

## System gain and dynamics

- `matlab::pole(A);`: MATLAB® short alias for the open-loop poles of a system.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<damp::array<damp::complex<T>, NX>> pole(const Matrix<NX, NX, T>& A);
```

nullopt when the eigensolver does not converge or A has a non-finite entry.

Note

Compare with MATLAB®'s p = pole(sys). (analysis names it `poles`.)

- `matlab::tzero(sys);`: MATLAB® tzero(sys): the finite invariant zeros of a model with any number of inputs and outputs.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr TransmissionZerosResult<NX, T> tzero(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Forwards to damp::transmission_zeros. Compare with MATLAB®'s z = tzero(sys): result.zeros[0 .. result.n_zeros).

- `matlab::eig(A);`: MATLAB® short alias for the eigenvalues of a square matrix.

```cpp
template<size_t N, typename T>
constexpr damp::optional<damp::array<damp::complex<T>, N>> eig(const Matrix<N, N, T>& A);
```

Returns the eigenvalues, from balancing, Hessenberg reduction, and Francis double-shift QR, or nullopt when the iteration does not converge or A has a non-finite entry. For the real Schur basis, call mat::compute_eigenvalues() directly; neither returns eigenvectors of a general A.

Note

Compare with MATLAB®'s e = eig(A).

- `analysis::dcgain(StateSpace<NX, NU, NY, T, NW, NV> sys);`: Computes the steady-state gain of a model, its response to a constant input.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<Matrix<NY, NU, T>> dcgain(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

$G(0) = C(-A)^{-1}B + D$ for a continuous model, and $G(1) = C(I - A)^{-1}B + D$ for a discrete one, each by a solve.

Returns: DC gain matrix, or nullopt if A is singular at the evaluation point.

Note

Compare with MATLAB®'s dcgain(sys).

- `analysis::dcgain(StateSpace<NX, NU, NY, T, NW, NV> sys);`: Computes the steady-state gain of a model, its response to a constant input.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<Matrix<NY, NU, T>> dcgain(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

$G(0) = C(-A)^{-1}B + D$ for a continuous model, and $G(1) = C(I - A)^{-1}B + D$ for a discrete one, each by a solve.

Returns: DC gain matrix, or nullopt if A is singular at the evaluation point.

Note

Compare with MATLAB®'s dcgain(sys).

- `matlab::norm(sys);`: MATLAB® alias for the H2 system norm `norm`(sys,2).

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr damp::optional<T> norm(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Returns nullopt if infinite (non-strictly-proper continuous system) or the Gramian solve fails.

#### See also

- `analysis::norm_h2`.

- `matlab::hinfnorm(sys, tol);`: MATLAB® alias for the H∞ system norm `[ninf,]` fpeak] = hinfnorm(sys, tol).

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr analysis::HinfNormResult<T> hinfnorm(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                                               T tol = default_tol<T>());
```

Note

Forwards to analysis::norm_hinf: ninf = gain, fpeak = frequency [rad/s]; an unstable sys returns success = false. The default tol is 1e-12 (1e-6 for float), not MATLAB®'s 0.01.

- `matlab::bandwidth(sys, omega);`: -3 dB bandwidth of a SISO system over a frequency grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
damp::optional<T> bandwidth(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                            const std::vector<T>& omega);
```

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space system. |
| `omega` | Frequency grid (rad/s), ascending from ~DC. |

Returns: Bandwidth (rad/s), or nullopt if the response never drops 3 dB.

Note

Compare with MATLAB®'s fb = bandwidth(sys). Grid is explicit here.

- `matlab::isstable(tf);`: Stability predicate for a continuous transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T = double>
constexpr bool isstable(const TransferFunction<Nnum, Nden, T>& tf);
```

Realizes `tf` as companion state-space and tests the poles.

Note

Compare with MATLAB®'s isstable(sys).

- `matlab::isstable(sys);`: Stability predicate for a state-space model.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr bool isstable(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Continuous (`sys.Ts` == 0): left half-plane. Discrete (`sys.Ts` > 0): unit disk.

Note

Compare with MATLAB®'s tf = isstable(sys).

- `analysis::damp(Matrix<NX, NX, T> A);`: Computes the natural frequency, damping ratio, and time constant of each pole of A.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<damp::array<PoleInfo<T>, NX>> damp(const Matrix<NX, NX, T>& A);
```

Reads A as a continuous model's, its poles in the s-plane. For a discrete model's, map each pole z to $s = \ln(z) / T_s$ first.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |

Returns: Array of PoleInfo with ωn, ζ, τ for each pole, or nullopt if the eigensolver fails (as `poles`).

- `analysis::damp(Matrix<NX, NX, T> A);`: Computes the natural frequency, damping ratio, and time constant of each pole of A.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<damp::array<PoleInfo<T>, NX>> damp(const Matrix<NX, NX, T>& A);
```

Reads A as a continuous model's, its poles in the s-plane. For a discrete model's, map each pole z to $s = \ln(z) / T_s$ first.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |

Returns: Array of PoleInfo with ωn, ζ, τ for each pole, or nullopt if the eigensolver fails (as `poles`).

- `analysis::pzmap(Matrix<NX, NX, T> A);`: Returns the poles of a state matrix, the eigenvalues of A, with no zeros.

```cpp
template<size_t NX, typename T>
PoleZeroMap<T> pzmap(const Matrix<NX, NX, T>& A);
```

`pzmap(sys)` on a `StateSpace` adds the transmission zeros. No poles when the eigensolver fails.

- `analysis::pzmap(TransferFunction<Nnum, Nden, T> tf);`: Returns the poles and zeros of a SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
PoleZeroMap<T> pzmap(const TransferFunction<Nnum, Nden, T>& tf);
```

Poles are the roots of the denominator, zeros the roots of the numerator.

Note

Compare with MATLAB®'s pzmap(tf).

- `analysis::pzmap(StateSpace<NX, NU, NY, T, NW, NV> sys);`: Returns the poles and transmission zeros of a state-space model.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
PoleZeroMap<T> pzmap(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Any number of inputs and outputs. The poles are the eigenvalues of A, and the zeros are `transmission_zeros(sys)`, none when it fails.

Note

Compare with MATLAB®'s pzmap(sys).

- `analysis::pzmap(Matrix<NX, NX, T> A);`: Returns the poles of a state matrix, the eigenvalues of A, with no zeros.

```cpp
template<size_t NX, typename T>
PoleZeroMap<T> pzmap(const Matrix<NX, NX, T>& A);
```

`pzmap(sys)` on a `StateSpace` adds the transmission zeros. No poles when the eigensolver fails.

- `analysis::pzmap(TransferFunction<Nnum, Nden, T> tf);`: Returns the poles and zeros of a SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
PoleZeroMap<T> pzmap(const TransferFunction<Nnum, Nden, T>& tf);
```

Poles are the roots of the denominator, zeros the roots of the numerator.

Note

Compare with MATLAB®'s pzmap(tf).

- `analysis::pzmap(StateSpace<NX, NU, NY, T, NW, NV> sys);`: Returns the poles and transmission zeros of a state-space model.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
PoleZeroMap<T> pzmap(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Any number of inputs and outputs. The poles are the eigenvalues of A, and the zeros are `transmission_zeros(sys)`, none when it fails.

Note

Compare with MATLAB®'s pzmap(sys).

## Time-domain analysis

- `analysis::step(TransferFunction<Nnum, Nden, T> tf, vector<T> time);`: Computes the step response of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
TimeResponse<1, 1, T> step(const TransferFunction<Nnum, Nden, T>& tf, const std::vector<T>& time);
```

Empty if companion realization fails or the time grid is invalid.

Note

Compare with MATLAB®'s step(tf, t).

- `analysis::step(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<T> time);`: Computes the step response of a state-space model, a unit step on each input in turn.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
TimeResponse<NY, NU, T> step(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                             const std::vector<T>& time);
```

Applies a unit step to each input channel in turn (others held at zero) from zero initial state and records every output, so entry (i, j) of `y[k]` is output i at step k due to a step on input j. Continuous systems are ZOH-discretized on the (uniform) time grid; discrete systems are iterated directly.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete). |
| `time` | Uniformly spaced time vector (e.g. analysis::linspace(0, tf, n)). |

Returns: TimeResponse with per-channel output history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s step(sys, t).

- `analysis::step(TransferFunction<Nnum, Nden, T> tf, vector<T> time);`: Computes the step response of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
TimeResponse<1, 1, T> step(const TransferFunction<Nnum, Nden, T>& tf, const std::vector<T>& time);
```

Empty if companion realization fails or the time grid is invalid.

Note

Compare with MATLAB®'s step(tf, t).

- `analysis::step(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<T> time);`: Computes the step response of a state-space model, a unit step on each input in turn.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
TimeResponse<NY, NU, T> step(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                             const std::vector<T>& time);
```

Applies a unit step to each input channel in turn (others held at zero) from zero initial state and records every output, so entry (i, j) of `y[k]` is output i at step k due to a step on input j. Continuous systems are ZOH-discretized on the (uniform) time grid; discrete systems are iterated directly.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete). |
| `time` | Uniformly spaced time vector (e.g. analysis::linspace(0, tf, n)). |

Returns: TimeResponse with per-channel output history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s step(sys, t).

- `analysis::impulse(TransferFunction<Nnum, Nden, T> tf, vector<T> time);`: Computes the impulse response of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
TimeResponse<1, 1, T> impulse(const TransferFunction<Nnum, Nden, T>& tf,
                              const std::vector<T>& time);
```

Empty if companion realization fails or the time grid is invalid.

Note

Compare with MATLAB®'s impulse(tf, t).

- `analysis::impulse(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<T> time);`: Computes the impulse response of a state-space model, an impulse on each input in turn.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
TimeResponse<NY, NU, T> impulse(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                                const std::vector<T>& time);
```

On a continuous model, for each input j, the free response from the state $x_0 = b_j$, the input's column of B: $y(t) = C e^{At} b_j$, the strictly proper part (the feedthrough $D\,\delta(t)$ is left out). On a discrete model, the response to the unit pulse $u[0] = 1$: $y[0] = d_j$ and $y[k] = C A^{k-1} b_j$.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system. |
| `time` | Uniformly spaced time vector. |

Returns: TimeResponse with per-channel output history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s impulse(sys, t), which scales the discrete pulse by 1/Ts.

- `analysis::impulse(TransferFunction<Nnum, Nden, T> tf, vector<T> time);`: Computes the impulse response of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
TimeResponse<1, 1, T> impulse(const TransferFunction<Nnum, Nden, T>& tf,
                              const std::vector<T>& time);
```

Empty if companion realization fails or the time grid is invalid.

Note

Compare with MATLAB®'s impulse(tf, t).

- `analysis::impulse(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<T> time);`: Computes the impulse response of a state-space model, an impulse on each input in turn.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
TimeResponse<NY, NU, T> impulse(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                                const std::vector<T>& time);
```

On a continuous model, for each input j, the free response from the state $x_0 = b_j$, the input's column of B: $y(t) = C e^{At} b_j$, the strictly proper part (the feedthrough $D\,\delta(t)$ is left out). On a discrete model, the response to the unit pulse $u[0] = 1$: $y[0] = d_j$ and $y[k] = C A^{k-1} b_j$.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system. |
| `time` | Uniformly spaced time vector. |

Returns: TimeResponse with per-channel output history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s impulse(sys, t), which scales the discrete pulse by 1/Ts.

- `analysis::initial(StateSpace<NX, NU, NY, T, NW, NV> sys, ColVec<NX, T> x0, vector<T> time);`: Computes the free response of a state-space model from a starting state, its input at zero.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
LsimResult<NX, NY, T> initial(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                              const ColVec<NX, T>& x0,
                              const std::vector<T>& time);
```

Computes $y(t) = C e^{At} x_0$ with u = 0.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system. |
| `x0` | Initial state. |
| `time` | Uniformly spaced time vector. |

Returns: LsimResult with time, output, and state history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s initial(sys, x0, t).

- `analysis::initial(StateSpace<NX, NU, NY, T, NW, NV> sys, ColVec<NX, T> x0, vector<T> time);`: Computes the free response of a state-space model from a starting state, its input at zero.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
LsimResult<NX, NY, T> initial(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                              const ColVec<NX, T>& x0,
                              const std::vector<T>& time);
```

Computes $y(t) = C e^{At} x_0$ with u = 0.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system. |
| `x0` | Initial state. |
| `time` | Uniformly spaced time vector. |

Returns: LsimResult with time, output, and state history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s initial(sys, x0, t).

- `analysis::lsim(StateSpace<NX, 1, NY, T, NW, NV> sys, vector<T> u, vector<T> time, ColVec<NX, T> x0);`: Computes the response of a single-input state-space model to an input signal given as numbers.

```cpp
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV>
LsimResult<NX, NY, T> lsim(const StateSpace<NX, 1, NY, T, NW, NV>& sys,
                           const std::vector<T>& u,
                           const std::vector<T>& time,
                           const ColVec<NX, T>& x0 = {});
```

As MATLAB®'s lsim(sys, u, t) with a plain vector u.

- `analysis::lsim(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<ColVec<NU, T>> u, vector<T> time, ColVec<NX, T> x0);`: Computes the response of a state-space model to an input signal of your own, sampled on the grid.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
LsimResult<NX, NY, T> lsim(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                           const std::vector<ColVec<NU, T>>& u,
                           const std::vector<T>& time,
                           const ColVec<NX, T>& x0 = {});
```

Simulates ẋ = Ax + Bu, y = Cx + Du driven by the supplied input samples, from initial state x₀. Continuous systems are ZOH-discretized on the (uniform) time grid — exact at the sample points for piecewise-constant input — and discrete systems are iterated directly.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete). |
| `u` | Input samples, a `ColVec` of the inputs at each time of the grid (as many as `time`). |
| `time` | Uniformly spaced time vector. |
| `x0` | Initial state (defaults to zero). |

Returns: LsimResult with time, output, and state history; empty on length/Ts mismatch.

Note

Compare with MATLAB®'s lsim(sys, u, t, x0).

- `analysis::lsim(StateSpace<NX, 1, NY, T, NW, NV> sys, vector<T> u, vector<T> time, ColVec<NX, T> x0);`: Computes the response of a single-input state-space model to an input signal given as numbers.

```cpp
template<size_t NX, size_t NY, typename T, size_t NW, size_t NV>
LsimResult<NX, NY, T> lsim(const StateSpace<NX, 1, NY, T, NW, NV>& sys,
                           const std::vector<T>& u,
                           const std::vector<T>& time,
                           const ColVec<NX, T>& x0 = {});
```

As MATLAB®'s lsim(sys, u, t) with a plain vector u.

- `analysis::lsim(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<ColVec<NU, T>> u, vector<T> time, ColVec<NX, T> x0);`: Computes the response of a state-space model to an input signal of your own, sampled on the grid.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
LsimResult<NX, NY, T> lsim(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                           const std::vector<ColVec<NU, T>>& u,
                           const std::vector<T>& time,
                           const ColVec<NX, T>& x0 = {});
```

Simulates ẋ = Ax + Bu, y = Cx + Du driven by the supplied input samples, from initial state x₀. Continuous systems are ZOH-discretized on the (uniform) time grid — exact at the sample points for piecewise-constant input — and discrete systems are iterated directly.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete). |
| `u` | Input samples, a `ColVec` of the inputs at each time of the grid (as many as `time`). |
| `time` | Uniformly spaced time vector. |
| `x0` | Initial state (defaults to zero). |

Returns: LsimResult with time, output, and state history; empty on length/Ts mismatch.

Note

Compare with MATLAB®'s lsim(sys, u, t, x0).

- `matlab::stepinfo(sys, time);`: Step-response characteristics of a SISO system over `time`, from 0 to its last sample.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
analysis::StepInfo<T> stepinfo(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                               const std::vector<T>& time);
```

Note

Compare with MATLAB®'s [y, t] = step(sys, time); S = stepinfo(y, t).

- `matlab::stepinfo(y, t, yfinal, yinit, threshold);`: Step-response characteristics of a signal, by MATLAB®'s definitions.

```cpp
template<typename T>
analysis::StepInfo<T> stepinfo(const std::vector<T>& y,
                               const std::vector<T>& t,
                               T yfinal,
                               T yinit = T{0},
                               T threshold = static_cast<T>(0.02));
```

Unlike analysis::step_info, which measures the change from y(0), every measure is from `yinit`, 0 unless given: the rise, the band, the overshoot, and the peak of |y − yinit|. `settling_min` and `settling_max` are the extremes once the response has risen, at 90 % of the change, not once it is inside the settling band; `yfinal` where it never rises.

| Argument | Meaning |
| --- | --- |
| `y` | Output samples. |
| `t` | Matching time samples. |
| `yfinal` | Steady-state value the response settles to. |
| `yinit` | The value before the step (default 0). |
| `threshold` | The settling band, a fraction of \|yfinal − yinit\| (default 0.02). |

Note

Compare with MATLAB®'s S = stepinfo(y, t, yfinal, yinit, 'SettlingTimeThreshold', threshold).

- `matlab::lsiminfo(y, t, yfinal, threshold);`: Transient characteristics of a signal: analysis::response_info.

```cpp
template<typename T>
analysis::ResponseInfo<T> lsiminfo(const std::vector<T>& y,
                                   const std::vector<T>& t,
                                   T yfinal,
                                   T threshold = static_cast<T>(0.02));
```

| Argument | Meaning |
| --- | --- |
| `y` | Output samples. |
| `t` | Matching time samples. |
| `yfinal` | The value it settles to. |
| `threshold` | The settling band, a fraction of the peak error max\|y − yfinal\| (default 0.02). |

Note

Compare with MATLAB®'s S = lsiminfo(y, t, yfinal, 'SettlingTimeThreshold', threshold).

## Frequency-domain analysis

- `analysis::bode(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the Bode data of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(const TransferFunction<Nnum, Nden, T>& tf,
                             const std::vector<T>& omega);
```

Note

Compare with MATLAB®'s bode(sys, w) (its data).

- `analysis::bode(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> omega);`: Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr BodeResult<T> bode(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                             const std::vector<T>& omega);
```

A continuous model is evaluated at $G(j\omega) = C(j\omega I - A)^{-1}B + D$, and a discrete one (`Ts > 0`) on the unit circle, at $z = e^{j\omega T_s}$.

Frequencies where $sI-A$ (or $zI-A$) is singular — i.e. the evaluation point sits exactly on a jω-axis / unit-circle pole — are omitted from the result. No infinite or NaN samples are fabricated; the returned grid may be shorter than `omega`. `eval_frf` returns `nullopt` at those points and this function skips them.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space system (continuous or discrete). |
| `omega` | Vector of frequencies (rad/s). |

Returns: BodeResult with magnitude and phase at each successfully evaluated frequency.

Note

Compare with MATLAB®'s bode(sys, w) (data portion).

#### See also

- `eval_frf()`, nyquist(), sigma()

- `analysis::bode(array<T, Nnum> num, array<T, Nden> den, vector<T> omega);`: Computes the Bode data of a continuous SISO transfer function given by its coefficients.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(const damp::array<T, Nnum>& num,
                             const damp::array<T, Nden>& den,
                             const std::vector<T>& omega);
```

Evaluates $H(j\omega) = \mathrm{num}(j\omega) / \mathrm{den}(j\omega)$ over the grid. Samples where den(jω) vanishes to round-off relative to Σ|den_i|·|ω|^i (jω-axis poles) are omitted — same honest skip policy as the state-space overload.

| Argument | Meaning |
| --- | --- |
| `num` | Numerator coefficients, highest power of s first. |
| `den` | Denominator coefficients, highest power of s first. |
| `omega` | Vector of frequencies (rad/s). |

Returns: BodeResult with magnitude and phase at each successfully evaluated frequency.

- `analysis::bode(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the Bode data of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(const TransferFunction<Nnum, Nden, T>& tf,
                             const std::vector<T>& omega);
```

Note

Compare with MATLAB®'s bode(sys, w) (its data).

- `analysis::bode(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> omega);`: Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr BodeResult<T> bode(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                             const std::vector<T>& omega);
```

A continuous model is evaluated at $G(j\omega) = C(j\omega I - A)^{-1}B + D$, and a discrete one (`Ts > 0`) on the unit circle, at $z = e^{j\omega T_s}$.

Frequencies where $sI-A$ (or $zI-A$) is singular — i.e. the evaluation point sits exactly on a jω-axis / unit-circle pole — are omitted from the result. No infinite or NaN samples are fabricated; the returned grid may be shorter than `omega`. `eval_frf` returns `nullopt` at those points and this function skips them.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space system (continuous or discrete). |
| `omega` | Vector of frequencies (rad/s). |

Returns: BodeResult with magnitude and phase at each successfully evaluated frequency.

Note

Compare with MATLAB®'s bode(sys, w) (data portion).

#### See also

- `eval_frf()`, nyquist(), sigma()

- `analysis::bode(array<T, Nnum> num, array<T, Nden> den, vector<T> omega);`: Computes the Bode data of a continuous SISO transfer function given by its coefficients.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(const damp::array<T, Nnum>& num,
                             const damp::array<T, Nden>& den,
                             const std::vector<T>& omega);
```

Evaluates $H(j\omega) = \mathrm{num}(j\omega) / \mathrm{den}(j\omega)$ over the grid. Samples where den(jω) vanishes to round-off relative to Σ|den_i|·|ω|^i (jω-axis poles) are omitted — same honest skip policy as the state-space overload.

| Argument | Meaning |
| --- | --- |
| `num` | Numerator coefficients, highest power of s first. |
| `den` | Denominator coefficients, highest power of s first. |
| `omega` | Vector of frequencies (rad/s). |

Returns: BodeResult with magnitude and phase at each successfully evaluated frequency.

- `analysis::nyquist(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the Nyquist curve of a continuous SISO transfer function over a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr NyquistResult<T> nyquist(const TransferFunction<Nnum, Nden, T>& tf,
                                   const std::vector<T>& omega);
```

Realizes `tf` in companion form and takes the state-space path. Returns an empty result where the leading coefficient of the denominator is zero.

- `analysis::nyquist(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> omega);`: Computes the Nyquist curve of a SISO state-space loop over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NyquistResult<T> nyquist(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                   const std::vector<T>& omega);
```

A continuous model is evaluated at $s = j\omega$, a discrete one at $z = e^{j\omega T_s}$. A frequency on a pole is skipped, as by bode().

Note

Compare with MATLAB®'s nyquist(sys, w) (data portion).

- `analysis::nyquist(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the Nyquist curve of a continuous SISO transfer function over a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr NyquistResult<T> nyquist(const TransferFunction<Nnum, Nden, T>& tf,
                                   const std::vector<T>& omega);
```

Realizes `tf` in companion form and takes the state-space path. Returns an empty result where the leading coefficient of the denominator is zero.

- `analysis::nyquist(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> omega);`: Computes the Nyquist curve of a SISO state-space loop over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NyquistResult<T> nyquist(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                   const std::vector<T>& omega);
```

A continuous model is evaluated at $s = j\omega$, a discrete one at $z = e^{j\omega T_s}$. A frequency on a pole is skipped, as by bode().

Note

Compare with MATLAB®'s nyquist(sys, w) (data portion).

- `analysis::nichols(BodeResult<T> bode);`: Builds the Nichols locus from Bode data already computed.

```cpp
template<typename T>
constexpr NicholsResult<T> nichols(const BodeResult<T>& bode);
```

Copies $(\phi(\omega),\,|G|_{\mathrm{dB}}(\omega))$ from each Bode sample. Phase is left as stored on the Bode result (typically principal value in $[-180, 180]$); unwrap with unwrap_phase_deg if a continuous locus is needed.

| Argument | Meaning |
| --- | --- |
| `bode` | BodeResult from analysis::bode(). |

Returns: NicholsResult with the same frequency samples.

Note

Compare with MATLAB®'s nichols(sys) (data portion).

- `analysis::nichols(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the Nichols locus of a continuous SISO transfer function over a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr NicholsResult<T> nichols(const TransferFunction<Nnum, Nden, T>& tf,
                                   const std::vector<T>& omega);
```

Note

Compare with MATLAB®'s nichols(sys, w).

- `analysis::nichols(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> omega);`: Computes the Nichols locus of a SISO state-space model over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NicholsResult<T> nichols(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                   const std::vector<T>& omega);
```

Continuous-time systems use $s = j\omega$; discrete-time systems use $z = e^{j\omega T_s}$ (same dispatch as bode()).

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space system. |
| `omega` | Frequency grid (rad/s). |

Returns: NicholsResult open-loop phase vs magnitude locus.

Note

Compare with MATLAB®'s nichols(sys, w).

- `analysis::nichols(BodeResult<T> bode);`: Builds the Nichols locus from Bode data already computed.

```cpp
template<typename T>
constexpr NicholsResult<T> nichols(const BodeResult<T>& bode);
```

Copies $(\phi(\omega),\,|G|_{\mathrm{dB}}(\omega))$ from each Bode sample. Phase is left as stored on the Bode result (typically principal value in $[-180, 180]$); unwrap with unwrap_phase_deg if a continuous locus is needed.

| Argument | Meaning |
| --- | --- |
| `bode` | BodeResult from analysis::bode(). |

Returns: NicholsResult with the same frequency samples.

Note

Compare with MATLAB®'s nichols(sys) (data portion).

- `analysis::nichols(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the Nichols locus of a continuous SISO transfer function over a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr NicholsResult<T> nichols(const TransferFunction<Nnum, Nden, T>& tf,
                                   const std::vector<T>& omega);
```

Note

Compare with MATLAB®'s nichols(sys, w).

- `analysis::nichols(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> omega);`: Computes the Nichols locus of a SISO state-space model over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NicholsResult<T> nichols(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                   const std::vector<T>& omega);
```

Continuous-time systems use $s = j\omega$; discrete-time systems use $z = e^{j\omega T_s}$ (same dispatch as bode()).

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space system. |
| `omega` | Frequency grid (rad/s). |

Returns: NicholsResult open-loop phase vs magnitude locus.

Note

Compare with MATLAB®'s nichols(sys, w).

- `analysis::sigma(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the gain of a continuous SISO transfer function over a grid, as its one singular value.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr SigmaResult<1, T> sigma(const TransferFunction<Nnum, Nden, T>& tf,
                                  const std::vector<T>& omega);
```

Returns an empty result if companion realization fails.

Note

Compare with MATLAB®'s sigma(sys, w).

- `analysis::sigma(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<T> omega);`: Computes the singular values of a state-space model's response over a grid, MIMO or SISO.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr SigmaResult<(NY < NU ? NY : NU), T> sigma(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<T>& omega);
```

At each `omega` sample evaluates $G$ on the stability boundary (continuous: $s=j\omega$; discrete: $z=e^{j\omega T_s}$) and returns all singular values of $G$ in descending order. SISO reduces to $\sigma_1 = |G|$ without forming an SVD.

A frequency on a pole is skipped, as by bode(), so the result may hold fewer points than `omega`.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (any NU, NY). |
| `omega` | Frequency grid (rad/s). |

Returns: SigmaResult with NS = min(NY, NU) singular values per frequency.

Note

Compare with MATLAB®'s sigma(sys, w).

#### See also

- `norm_hinf()` for the peak of σ̄ over all frequencies
- `mat::svd()` for the underlying decomposition

- `analysis::sigma(TransferFunction<Nnum, Nden, T> tf, vector<T> omega);`: Computes the gain of a continuous SISO transfer function over a grid, as its one singular value.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr SigmaResult<1, T> sigma(const TransferFunction<Nnum, Nden, T>& tf,
                                  const std::vector<T>& omega);
```

Returns an empty result if companion realization fails.

Note

Compare with MATLAB®'s sigma(sys, w).

- `analysis::sigma(StateSpace<NX, NU, NY, T, NW, NV> sys, vector<T> omega);`: Computes the singular values of a state-space model's response over a grid, MIMO or SISO.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr SigmaResult<(NY < NU ? NY : NU), T> sigma(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<T>& omega);
```

At each `omega` sample evaluates $G$ on the stability boundary (continuous: $s=j\omega$; discrete: $z=e^{j\omega T_s}$) and returns all singular values of $G$ in descending order. SISO reduces to $\sigma_1 = |G|$ without forming an SVD.

A frequency on a pole is skipped, as by bode(), so the result may hold fewer points than `omega`.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (any NU, NY). |
| `omega` | Frequency grid (rad/s). |

Returns: SigmaResult with NS = min(NY, NU) singular values per frequency.

Note

Compare with MATLAB®'s sigma(sys, w).

#### See also

- `norm_hinf()` for the peak of σ̄ over all frequencies
- `mat::svd()` for the underlying decomposition

- `matlab::margin(sys, omega);`: Gain and phase margins of a SISO loop over a frequency grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
MarginResult<T> margin(const StateSpace<NX, 1, 1, T, NW, NV>& sys, const std::vector<T>& omega);
```

Thin composition of analysis::bode and BodeResult::gain_margin / phase_margin. Unlike MATLAB®'s margin(sys), the grid is explicit — pass e.g. matlab::logspace(...) — since damp does no automatic frequency gridding.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space loop (continuous or discrete). |
| `omega` | Frequency grid (rad/s). |

Returns: MarginResult{Gm, Pm, Wcg, Wcp}.

Note

Compare with MATLAB®'s [Gm, Pm, Wcg, Wcp] = margin(sys, w).

- `matlab::allmargin(sys, omega);`: Gain, phase, and delay margins of a SISO loop over a frequency grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
AllMarginResult<T> allmargin(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                             const std::vector<T>& omega);
```

Thin extension of margin: delay margin is the classical conversion of phase margin at the gain crossover. Grid is explicit (pass `logspace`).

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space loop (continuous or discrete). |
| `omega` | Frequency grid (rad/s). |

Returns: AllMarginResult{Gm, Pm, Dm, Wcg, Wcp}.

Note

Compare with MATLAB®'s S = allmargin(sys).

- `matlab::diskmargin(StateSpace<NX, 1, 1, T, NW, NV> L, T sigma);`: Disk margin of a SISO loop.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr analysis::DiskMarginResult<T> diskmargin(
    const StateSpace<NX, 1, 1, T, NW, NV>& L,
    T sigma = T{0});
```

Note

Forwards to analysis::disk_margin. Compare with MATLAB®'s DM = diskmargin(L, sigma): DiskMargin = alpha, GainMargin = [gain_low gain_high], PhaseMargin = ±phase_margin_deg, Frequency = frequency.

- `matlab::diskmargin(StateSpace<NX, N, N, T, NW, NV> L, T sigma);`: Loop-at-a-time disk margins of a square MIMO loop.

```cpp
template<size_t NX, size_t N, size_t NW, size_t NV, typename T>
    requires(N > 1)
constexpr analysis::LoopDiskMarginResult<N, T> diskmargin(
    const StateSpace<NX, N, N, T, NW, NV>& L,
    T sigma = T{0});
```

Note

Forwards to analysis::loop_at_a_time_disk_margin. Compare with MATLAB®'s DM = diskmargin(L, sigma) for a MIMO L: DM(i) is channel[i]. The multiloop margin MM needs μ and is not computed.

- `analysis::rlocus(TransferFunction<Nnum, Nden, T> tf, vector<T> gains);`: Computes the root locus of a SISO transfer function: its closed-loop poles at each gain of a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
RootLocusResult<T> rlocus(const TransferFunction<Nnum, Nden, T>& tf, const std::vector<T>& gains);
```

Realizes the transfer function in companion form and takes the state-space path. Open-loop zeros are filled from the numerator roots. Returns an empty result (zeros still filled when possible) if companion realization fails (zero leading denominator coefficient).

Note

Compare with MATLAB®'s r = rlocus(sys, k).

- `analysis::rlocus(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> gains);`: Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
RootLocusResult<T> rlocus(const StateSpace<NX, 1, 1, T, NW, NV>& sys, const std::vector<T>& gains);
```

Samples the closed-loop poles of the negative feedback $u = -k y$ at each gain in `gains`. Points where $|1 + k D|$ is near zero (infinite closed-loop pole from direct feedthrough) are skipped.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO plant (continuous or discrete; same A_cl formula). |
| `gains` | Gain samples (typically non-negative, increasing). |

Returns: RootLocusResult with per-gain pole vectors and open-loop poles.

Note

Compare with MATLAB®'s r = rlocus(sys, k).

- `analysis::rlocus(TransferFunction<Nnum, Nden, T> tf, vector<T> gains);`: Computes the root locus of a SISO transfer function: its closed-loop poles at each gain of a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
RootLocusResult<T> rlocus(const TransferFunction<Nnum, Nden, T>& tf, const std::vector<T>& gains);
```

Realizes the transfer function in companion form and takes the state-space path. Open-loop zeros are filled from the numerator roots. Returns an empty result (zeros still filled when possible) if companion realization fails (zero leading denominator coefficient).

Note

Compare with MATLAB®'s r = rlocus(sys, k).

- `analysis::rlocus(StateSpace<NX, 1, 1, T, NW, NV> sys, vector<T> gains);`: Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
RootLocusResult<T> rlocus(const StateSpace<NX, 1, 1, T, NW, NV>& sys, const std::vector<T>& gains);
```

Samples the closed-loop poles of the negative feedback $u = -k y$ at each gain in `gains`. Points where $|1 + k D|$ is near zero (infinite closed-loop pole from direct feedthrough) are skipped.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO plant (continuous or discrete; same A_cl formula). |
| `gains` | Gain samples (typically non-negative, increasing). |

Returns: RootLocusResult with per-gain pole vectors and open-loop poles.

Note

Compare with MATLAB®'s r = rlocus(sys, k).

- `analysis::linspace(pair<T, T> span, size_t num);`: Returns `num` evenly spaced values over a span {start, end}, both ends included.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(const damp::pair<T, T>& span, size_t num);
```

- `analysis::linspace(T start, T end, size_t num);`: Returns `num` evenly spaced values from `start` to `end`, both included: a time grid.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(T start, T end, size_t num);
```

`num` = 1 returns {start}; `num` = 0 returns an empty vector.

Note

Compare with NumPy's numpy.linspace(start, stop, num).

- `analysis::linspace(pair<T, T> span, size_t num);`: Returns `num` evenly spaced values over a span {start, end}, both ends included.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(const damp::pair<T, T>& span, size_t num);
```

- `analysis::linspace(T start, T end, size_t num);`: Returns `num` evenly spaced values from `start` to `end`, both included: a time grid.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(T start, T end, size_t num);
```

`num` = 1 returns {start}; `num` = 0 returns an empty vector.

Note

Compare with NumPy's numpy.linspace(start, stop, num).

- `matlab::logspace(a, b, n);`: `n` points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s).

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
std::vector<T> logspace(T a, T b, size_t n);
```

analysis::geomspace(10ᵃ, 10ᵇ, n): the endpoints are exact powers of ten.

Note

Compare with MATLAB®'s y = logspace(a, b, n).

## Compensator design

- `matlab::lqr(A, B, Q, R, N);`: Continuous-time LQR design (MATLAB®'s lqr).

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr design::LQRResult<NX, NU, T> lqr(const Matrix<NX, NX, T>& A,
                                           const Matrix<NX, NU, T>& B,
                                           const Matrix<NX, NX, T>& Q,
                                           const Matrix<NU, NU, T>& R,
                                           const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{});
```

design::state_feedback on the continuous plant (A, B) with the weights {Q, R, N}: the optimal gain K for u = −Kx minimizing ∫(xᵀQx + uᵀRu + 2xᵀNu) dt via the continuous ARE (care()), checked as that design checks it. MATLAB®'s bare gain: no runtime takes it (a law on a continuous plant is design::state_feedback(sys, Ts, …)).

Returns: design::LQRResult with K, the CARE solution S, closed-loop poles e, and success / status.

Note

Compare with MATLAB®'s [K,S,e] = lqr(A, B, Q, R, N). MATLAB®'s several outputs are one design::LQRResult here.

- `matlab::dlqr(A, B, Q, R, N);`: Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr).

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr design::LQRResult<NX, NU, T> dlqr(const Matrix<NX, NX, T>& A,
                                            const Matrix<NX, NU, T>& B,
                                            const Matrix<NX, NX, T>& Q,
                                            const Matrix<NU, NU, T>& R,
                                            const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{});
```

design::state_feedback on the discrete plant (A, B) with the weights {Q, R, N}, the DARE, checked as that design checks it. The matrices carry no sample time, so neither does the gain: design::LQRResult's `discrete` flag says it is one, and lqgreg takes the filter's Ts.

Note

Compare with MATLAB®'s [K,S,e] = dlqr(A, B, Q, R, N).

- `matlab::lqrd(sys, Q, R, Ts, N);`: Sampled-data LQR from a continuous state-space plant (MATLAB®'s lqrd).

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr auto lqrd(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                    const Matrix<NX, NX, T>& Q,
                    const Matrix<NU, NU, T>& R,
                    T Ts,
                    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{});
```

Note

Forwards to design::state_feedback(sys, Ts, w). Compare with MATLAB®'s lqrd(sys, Q, R, Ts).

- `matlab::lqrd(A, B, Q, R, Ts, N);`: Sampled-data LQR from a continuous plant: ZOH dynamics + Van Loan cost (MATLAB®'s lqrd).

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr auto lqrd(const Matrix<NX, NX, T>& A,
                    const Matrix<NX, NU, T>& B,
                    const Matrix<NX, NX, T>& Q,
                    const Matrix<NU, NU, T>& R,
                    T Ts,
                    const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{});
```

Note

Forwards to design::state_feedback(sys, Ts, w). Compare with MATLAB®'s lqrd(A, B, Q, R, Ts, N).

- `matlab::lqry(sys, Qy, R);`: Output-weighted LQR for a state-space plant.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr auto lqry(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                    const Matrix<NY, NY, T>& Qy,
                    const Matrix<NU, NU, T>& R);
```

Follows the plant's time domain through `design::state_feedback()` CARE when `sys.Ts` == 0, DARE when `sys.Ts` > 0. Same $Q_x/N/R_u$ map as the matrix overload.

Note

Compare with MATLAB®'s [K,S,e] = lqry(sys, Qy, R).

#### See also

- `lqry(A,B,C,D,Qy,R)`, `design::state_feedback`

- `matlab::lqry(A, B, C, D, Qy, R);`: Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C).

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double>
constexpr design::LQRResult<NX, NU, T> lqry(const Matrix<NX, NX, T>& A,
                                            const Matrix<NX, NU, T>& B,
                                            const Matrix<NY, NX, T>& C,
                                            const Matrix<NY, NU, T>& D,
                                            const Matrix<NY, NY, T>& Qy,
                                            const Matrix<NU, NU, T>& R);
```

Builds the equivalent state-feedback LQR problem from output weights:

$$
Q_x = C^\top Q_y C,\quad
   N = C^\top Q_y D,\quad
   R_u = R + D^\top Q_y D
$$

then calls `design::state_feedback` on the continuous plant, as lqr does: MATLAB®'s bare gain. When `D` is zero this reduces to pure output weighting $Q_x = C^\top Q_y C$.

Note

Compare with MATLAB®'s [K,S,e] = lqry(A, B, C, D, Qy, R).

#### See also

- `lqr`, dlqr, lqrd

- `matlab::lqi(sys, Q, R);`: Linear-Quadratic Integral design for tracking.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr auto lqi(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                   const Matrix<NX + NY, NX + NY, T>& Q,
                   const Matrix<NU, NU, T>& R);
```

Discrete plants only (`sys.Ts` > 0): a continuous `sys` is refused with DesignStatus::invalid_sample_time rather than a DARE solution of the wrong problem.

Q is MATLAB®'s, on [x; xi], (NX+NI)×(NX+NI): its diagonal blocks are the design's LQRCost::Q and the IntegralAction's .Q. Cross weights between x and xi are refused with DesignStatus::bad_weights, as design::state_feedback weighs the two apart. Integrates every output. To integrate a subset, add an index list, `lqi(sys, Q, R, {0, 3})`, or an NI×NY selector Ci, one 1 per row and zeros elsewhere (another Ci is refused with bad_index_lists). The integrators are unbounded and hold against a clamp (tracking_time 0), as design::state_feedback's IntegralAction{.Q} without limits: a law with them is that call.

Note

Calls design::state_feedback(sys, design::LQRCost{.Q, .R}, IntegralAction{.Q, .outputs}). Compare with MATLAB®'s lqi(sys, Q, R).

- `matlab::lqi(sys, Q, R, Ci);`: LQI integrating the outputs `Ci` selects (NI×NY, one 1 per row). Discrete plants only.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI>
constexpr auto lqi(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                   const Matrix<NX + NI, NX + NI, T>& Q,
                   const Matrix<NU, NU, T>& R,
                   const Matrix<NI, NY, T>& Ci);
```

- `matlab::lqi(sys, Q, R, outputs);`: LQI integrating the listed outputs, e.g. `lqi(sys, Q, R, {0, 3})`. Discrete plants only.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI>
constexpr auto lqi(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                   const Matrix<NX + NI, NX + NI, T>& Q,
                   const Matrix<NU, NU, T>& R,
                   const size_t (&outputs)[NI]);
```

- `matlab::lqg(sys, Q_lqr, R_lqr, Q_kf, R_kf, N);`: Linear-Quadratic-Gaussian regulator design.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr auto lqg(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                   const Matrix<NX, NX, T>& Q_lqr,
                   const Matrix<NU, NU, T>& R_lqr,
                   const auto& Q_kf,
                   const auto& R_kf,
                   const Matrix<NX, NU, T>& N = Matrix<NX, NU, T>{});
```

Discrete plants only (`sys.Ts` > 0); a continuous `sys` is refused with DesignStatus::invalid_sample_time. The noise is sized as design::state_feedback's KalmanNoise: on the columns of G and H the plant names, else NX × NX and NY × NY.

Note

Alias for design::state_feedback with a KalmanNoise. Compare with MATLAB®'s lqg(sys, ...).

- `matlab::lqgreg(kest, K);`: Combine a Kalman filter design and a gain given as a bare matrix into an LQG controller.

```cpp
template<ObserverShape SK, typename T>
    requires(SK.nd == 0 && !SK.about_point())
constexpr auto lqgreg(const design::KalmanResult<SK, T>& kest, const Matrix<SK.nu, SK.nx, T>& K);
```

MATLAB®'s own form, K from any source. The gain is checked as design::state_feedback checks a Gain{.K} (design::detail::given_gain_on), on the filter's model at its Ts: refused with DesignStatus::invalid_parameter for an entry that is not finite and with not_stabilizable when A − B·K is not Schur stable, its eigenvalues the result's closed-loop poles e, S zero; a refused filter's status is the result's. The rest is lqgreg(kest, reg)'s, the law at the filter's Ts, unbounded.

| Argument | Meaning |
| --- | --- |
| `kest` | The steady-state Kalman design (design::kalman, no options). |
| `K` | The regulator's gain on the plant's states, discrete: u = −K·x̂. |

Returns: The LQG design: deploy with `LQG law{res}`.

Note

Compare with MATLAB®'s lqgreg(kest, k).

- `matlab::lqgreg(kest, reg);`: Combine separate Kalman filter and LQR designs into an LQG controller.

```cpp
template<ObserverShape SK, typename T = double, typename Reg>
constexpr auto lqgreg(const design::KalmanResult<SK, T>& kest, const Reg& reg);
```

The LQG design of design::state_feedback(plant, LQRCost{…}, KalmanNoise{…}) assembled from its halves, through the steps state_feedback takes: the gain of `reg` (with_gain), its limits (with_limits), then the filter `kest`, the status the first failure (the regulator's, its limits', the filter's). The regulator must be discrete: a continuous one (not discrete, or Ts = 0) or one whose Ts is not the filter's is refused with DesignStatus::invalid_sample_time. A gain on bare matrices (dlqr) is discrete with no sample time, so the law takes the filter's.

| Argument | Meaning |
| --- | --- |
| `kest` | The steady-state Kalman design (design::kalman, no options). |
| `reg` | The regulator on the measured state: design::state_feedback's result, or dlqr's. |

Returns: The LQG design: deploy with `LQG law{res}`.

Note

Compare with MATLAB®'s lqgreg(kest, k).

- `matlab::lqgtrack(sys, Q_aug, R, Q_kf, R_kf);`: Linear-Quadratic-Gaussian design with integral action for tracking.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr auto lqgtrack(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                        const Matrix<NX + NY, NX + NY, T>& Q_aug,
                        const Matrix<NU, NU, T>& R,
                        const auto& Q_kf,
                        const auto& R_kf);
```

Discrete plants only (`sys.Ts` > 0); a continuous `sys` is refused with DesignStatus::invalid_sample_time.

Q_aug is MATLAB®'s, on [x; xi], as for lqi: cross weights between x and xi are refused with DesignStatus::bad_weights. Integrates every output. To integrate a subset, add an index list, `lqgtrack(sys, Q_aug, R, Q_kf, R_kf, {0, 3})`, or an NI×NY selector Ci (one 1 per row). The noise is sized as lqg's, and the integrators as lqi's: unbounded, holding against a clamp.

Note

Calls design::state_feedback(sys, design::LQRCost{.Q, .R}, KalmanNoise{Q_kf, R_kf}, IntegralAction{.Q, .outputs}). Compare with MATLAB®'s lqgtrack(...).

- `matlab::lqgtrack(sys, Q_aug, R, Q_kf, R_kf, Ci);`: LQG servo integrating the outputs `Ci` selects (NI×NY, one 1 per row). Discrete plants only.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI>
constexpr auto lqgtrack(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                        const Matrix<NX + NI, NX + NI, T>& Q_aug,
                        const Matrix<NU, NU, T>& R,
                        const auto& Q_kf,
                        const auto& R_kf,
                        const Matrix<NI, NY, T>& Ci);
```

- `matlab::lqgtrack(sys, Q_aug, R, Q_kf, R_kf, outputs);`: LQG servo integrating the listed outputs, e.g. `lqgtrack(sys, Q_aug, R, Q_kf, R_kf, {0, 3})`. Discrete plants only.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NI>
constexpr auto lqgtrack(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                        const Matrix<NX + NI, NX + NI, T>& Q_aug,
                        const Matrix<NU, NU, T>& R,
                        const auto& Q_kf,
                        const auto& R_kf,
                        const size_t (&outputs)[NI]);
```

- `matlab::reg(sys, K, L);`: Form the observer-based compensator y → u from a plant, K, and L.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr StateSpace<NX, NY, NU, T> reg(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                                        const Matrix<NU, NX, T>& K,
                                        const Matrix<NX, NY, T>& L);
```

rsys = reg(sys, K, L) connects the state-feedback law u = −K x̂ with the full-order estimator of gain L (see estim). All plant inputs are controls and all outputs are measured, so the regulator's input is y and its output is u:

$$
\dot{\hat x} = (A - BK - LC + LDK)\,\hat x + L y, \qquad u = -K \hat x .
$$

Closing the loop with the plant places the poles at eig(A − BK) ∪ eig(A − LC) (separation principle), in continuous or discrete time alike.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space plant (discrete or continuous). |
| `K` | State-feedback gain (u = −K x̂). |
| `L` | Estimator gain. |

Returns: Compensator StateSpace<NX, NY, NU> (input y, output u), with sys.Ts.

Note

Compare with MATLAB®'s rsys = reg(sys, K, L).

- `matlab::place(A, B, p);`: Robust multi-input pole placement (MATLAB®'s place).

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr design::PlaceResult<NX, NU, T> place(const Matrix<NX, NX, T>& A,
                                               const Matrix<NX, NU, T>& B,
                                               const auto& p);
```

Forwards to the placement kernel, design::detail::place, which spends the freedom of several inputs on a lower condition number of the eigenvectors. design::state_feedback's Poles{…} and design::observer's poles go through the same kernel. The eigenvalues are read as continuous, as for acker.

As in MATLAB®, a pole repeated more than rank(B) times is refused (not_placeable), with one input any repeat: acker places that one, and design::state_feedback's Poles{…} a repeat of any length.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |
| `B` | Input matrix. |
| `p` | Desired poles (damp::array / std::array of damp::complex or std::complex). |

Returns: design::PlaceResult with K, the achieved poles e, and success / status.

Note

Compare with MATLAB®'s K = place(A, B, p).

- `matlab::acker(A, B, p);`: Single-input pole placement (MATLAB®'s acker).

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr design::PlaceResult<NX, NU, T> acker(const Matrix<NX, NX, T>& A,
                                               const Matrix<NX, NU, T>& B,
                                               const auto& p);
```

Forwards to the placement kernel, design::detail::place, which gives the unique single-input gain and assigns repeated poles as one Jordan chain, the case Ackermann's formula covers. The eigenvalues are read as continuous (MATLAB® place / acker carry no time domain); for a discrete law use design::state_feedback(sys_d, Poles{…}) on the discrete StateSpace.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |
| `B` | Input matrix (one column). |
| `p` | Desired poles (damp::array / std::array of damp::complex or std::complex). |

Returns: design::PlaceResult with K, the achieved poles e, and success / status.

Note

Compare with MATLAB®'s K = acker(A, B, p).

- `matlab::pidtune(sys, wc);`: Plant-aware PID tune at crossover ωc (MATLAB® pidtune spelling): a 60° PID, the continuous gains.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<design::PIDGains<T>> pidtune(const StateSpace<NX, 1, 1, T>& sys, T wc);
```

The fit of design::LoopShape{.wc = wc} on `sys` (design::detail::loop_shape), its continuous closed loop certified, as there is no Ts; nullopt where that refuses. design::pid(sys, Ts, design::LoopShape{.wc = wc}) certifies the loop sampled at Ts instead, and refuses a crossover too near the Nyquist frequency that this accepts. Deploy with matlab::c2d(*gains, Ts). The design's own spelling, at Ts with the phase margin, the law, a filter, and the setpoint weights, is design::pid with LoopShape.

Note

Compare with MATLAB®'s pidtune(sys, 'PID', wc).

- `matlab::fir1<MaxTaps>(n, Wn, type, window);`: MATLAB®'s fir1(n, Wn): a window-method FIR of order `n`, n + 1 taps, at the cutoff `Wn` on (0, 1), 1 the Nyquist frequency.

```cpp
template<size_t MaxTaps, typename T = double>
constexpr design::FirResult<MaxTaps, T> fir1(size_t n,
                                             T Wn,
                                             design::FirType type = design::FirType::Lowpass,
                                             design::FirWindow window = design::FirWindow::Hamming);
```

MATLAB®'s convention for design::fir: the order, not the taps, and the cutoff over Nyquist, 2·f_c·Ts, not in Hz. A Highpass of odd order takes the next even one when it fits MaxTaps, as MATLAB® does (one fewer otherwise). The taps are scaled to unit gain at the passband centre, MATLAB®'s default 'scale'. Wn names no sample time, so the result's Ts is 1: one sample.

Returns: design::fir's FirResult, refused as it is.

Note

Compare with MATLAB®'s b = fir1(n, Wn, ftype, window), its window one of design::FirWindow (Hamming, MATLAB®'s default).

- `matlab::fir1<MaxTaps>(n, Wn_lo, Wn_hi, type, window);`: MATLAB®'s fir1(n, [Wn_lo Wn_hi]): a Bandpass or Bandstop of order `n`, the band on (0, 1) with 1 the Nyquist frequency; a Bandstop of odd order takes the next even one.

```cpp
template<size_t MaxTaps, typename T = double>
constexpr design::FirResult<MaxTaps, T> fir1(size_t n,
                                             T Wn_lo,
                                             T Wn_hi,
                                             design::FirType type = design::FirType::Bandpass,
                                             design::FirWindow window = design::FirWindow::Hamming);
```

Note

Compare with MATLAB®'s b = fir1(n, [w1 w2], ftype, window).

## Estimator design

- `matlab::kalmd(sys, Qn, Rn, Ts);`: Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd).

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr auto kalmd(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                     const auto& Qn,
                     const auto& Rn,
                     T Ts);
```

Keeps MATLAB's convention: `Rn` is a continuous intensity, and the measurement variance per reading is Rd = Rn/Ts (an integrate-and-dump sampler). Converts, then forwards to design::kalman(sys, Ts, design::KalmanNoise{.Q = Qn, .R = Rn/Ts}): ZOH plant, Van Loan process noise. Qn enters through the plant's G and Rn through its H, on every state and reading when the plant names none (design::KalmanNoise's sizes). design::kalman itself takes the per-reading variance directly (see design::KalmanNoise and damp::reading_variance).

Note

Compare with MATLAB®'s [kest,L,P,M] = kalmd(sys, Qn, Rn, Ts): L (the predictor gain), P, and M (the innovation gain) are on the result.

- `matlab::dlqe(A, G, C, Q, R);`: Discrete linear-quadratic estimator from matrices (MATLAB®'s dlqe).

```cpp
template<size_t NX, size_t NW, size_t NY, typename T = double>
constexpr design::KalmanResult<ObserverShape{.nx = NX, .nu = 1, .ny = NY, .nw = NW, .nv = NY}, T> dlqe(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NW, T>& G,
    const Matrix<NY, NX, T>& C,
    const Matrix<NW, NW, T>& Q,
    const Matrix<NY, NY, T>& R);
```

Forwards to design::kalman on a carrier plant: process noise through `G`, H = I, B = D = 0 (they do not enter the gain), and Ts = 1 (the matrices are already discrete). The result's `sys` is that carrier: deploy the observer from the real plant and this M.

Note

Compare with MATLAB®'s [M,P,Z,E] = dlqe(A, G, C, Q, R): M (the innovation gain) and P are on the result, with the predictor gain L = A M.

- `matlab::estim(sys, L);`: Form the state estimator from a plant and an estimator gain.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr StateSpace<NX, NY, NX, T> estim(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                                          const Matrix<NX, NY, T>& L);
```

est = estim(sys, L) is the full-order estimator of gain L driven by the measured outputs y, with the state estimate as its output:

$$
\dot{\hat x} = (A - LC)\,\hat x + L y, \qquad \hat y = \hat x .
$$

The plant inputs u are not estimator inputs (as in matlab::reg), and the noise channels G, H do not carry over. `sys.Ts` carries over, so a discrete plant gives a discrete estimator.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space plant (discrete or continuous). |
| `L` | Estimator gain. |

Returns: Estimator StateSpace<NX, NY, NX> (input y, output x̂), with sys.Ts.

Note

Compare with MATLAB®'s est = estim(sys, L) with every output measured and no known input.

## State-space analysis

- `matlab::ctrb(sys);`: MATLAB® short alias for controllability_matrix taking StateSpace.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr Matrix<NX, NX * NU, T> ctrb(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

- `matlab::ctrb(A, B);`: MATLAB® short alias for controllability_matrix.

```cpp
template<size_t NX, size_t NU, typename T = double>
constexpr Matrix<NX, NX * NU, T> ctrb(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B);
```

- `matlab::obsv(sys);`: MATLAB® short alias for observability_matrix.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr Matrix<NX * NY, NX, T> obsv(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

- `matlab::obsv(A, C);`: MATLAB® short alias for observability_matrix.

```cpp
template<size_t NX, size_t NY, typename T = double>
constexpr Matrix<NX * NY, NX, T> obsv(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C);
```

- `matlab::ctrbf(sys);`: MATLAB® ctrbf(A, B, C): controllability staircase form, its orthogonal transform, and rank.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StaircaseFormResult<NX, NU, NY, T, NW, NV> ctrbf(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Forwards to damp::controllability_staircase. Compare with MATLAB®'s [Abar, Bbar, Cbar, T, k] = ctrbf(A, B, C): result.sys, result.transform, result.rank = sum(k).

- `matlab::obsvf(sys);`: MATLAB® obsvf(A, B, C): observability staircase form, its orthogonal transform, and rank.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StaircaseFormResult<NX, NU, NY, T, NW, NV> obsvf(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Note

Forwards to damp::observability_staircase. Compare with MATLAB®'s [Abar, Bbar, Cbar, T, k] = obsvf(A, B, C): result.sys, result.transform, result.rank = sum(k).

- `matlab::gram(sys, kind);`: MATLAB® alias for the controllability/observability Gramian of a system.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr damp::optional<Matrix<NX, NX, T>> gram(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    char kind = 'c');
```

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete, dispatched on Ts). |
| `kind` | `'c'` for the controllability Gramian, `'o'` for observability. |

Returns: Gramian (NX × NX), or nullopt if the Lyapunov solve fails.

Note

Compare with MATLAB®'s `gram`(sys,'c') / `gram`(sys,'o').

## Matrix equations and linear algebra

- `matlab::lyap(A, Q);`: MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<Matrix<NX, NX, T>> lyap(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NX, T>& Q);
```

Note

Compare with MATLAB®'s `X`=lyap(A,Q). Returns nullopt if no unique solution.

- `matlab::dlyap(A, Q);`: MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<Matrix<NX, NX, T>> dlyap(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NX, T>& Q);
```

Note

Compare with MATLAB®'s `X`=dlyap(A,Q). Returns nullopt if no unique solution.

- `matlab::lyapchol(A, B);`: MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR).

```cpp
template<size_t NX, size_t NU, typename T>
constexpr damp::optional<Matrix<NX, NX, T>> lyapchol(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B);
```

Note

Compare with MATLAB®'s `R`=lyapchol(A,B). Returns nullopt unless A is Hurwitz.

- `matlab::dlyapchol(A, B);`: MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR).

```cpp
template<size_t NX, size_t NU, typename T>
constexpr damp::optional<Matrix<NX, NX, T>> dlyapchol(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B);
```

Note

Compare with MATLAB®'s `R`=dlyapchol(A,B). Returns nullopt unless A is Schur stable.

- `matlab::expm(A);`: MATLAB® short alias for the matrix exponential (mat::expm).

```cpp
template<size_t N, typename T>
constexpr damp::optional<Matrix<N, N, T>> expm(const Matrix<N, N, T>& A);
```

Returns nullopt for a non-finite input or a failed Padé solve.

Note

Compare with MATLAB®'s expm(A).

- `matlab::logm(A);`: MATLAB® short alias for the principal matrix logarithm (mat::log).

```cpp
template<size_t N, typename T>
constexpr damp::optional<Matrix<N, N, T>> logm(const Matrix<N, N, T>& A);
```

Returns nullopt when mat::log does: an eigenvalue on the closed negative real axis, or a square root step that fails.

Note

Compare with MATLAB®'s logm(A).

- `matlab::sqrtm(A);`: MATLAB® short alias for the principal matrix square root (mat::sqrt).

```cpp
template<size_t N, typename T>
constexpr damp::optional<Matrix<N, N, T>> sqrtm(const Matrix<N, N, T>& A);
```

Returns nullopt when mat::sqrt does: a non-finite entry, no real principal root, or a result that fails its residual check.

Note

Compare with MATLAB®'s sqrtm(A).

- `matlab::svd(A);`: MATLAB® short alias for the singular value decomposition.

```cpp
template<size_t M, size_t N, typename T>
constexpr auto svd(const Matrix<M, N, T>& A);
```

Returns a mat::SVDResult{singular_U, singular_values, singular_V} rather than the MATLAB® [U, S, V] tuple; the singular values are a descending array, not a diagonal matrix.

Note

Compare with MATLAB®'s [U, S, V] = svd(A).

- `matlab::pinv(A);`: MATLAB® short alias for the Moore–Penrose pseudoinverse: an optional, empty when the SVD fails.

```cpp
template<size_t M, size_t N, typename T>
constexpr damp::optional<Matrix<N, M, T>> pinv(const Matrix<M, N, T>& A);
```

Note

Compare with MATLAB®'s pinv(A) (which returns NaN for a non-finite A).

- `matlab::null(A);`: MATLAB® short alias for an orthonormal null-space basis: an optional, empty when the SVD fails.

```cpp
template<size_t M, size_t N, typename T>
constexpr damp::optional<mat::NullSpace<N, T>> null(const Matrix<M, N, T>& A);
```

Holds a mat::NullSpace whose trailing `dim` columns are the kernel basis (MATLAB®'s null returns those columns directly as an N×dim matrix).

Note

Compare with MATLAB®'s null(A).

- `blkdiag(M0 m0, Ms... ms...);`: Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R].

```cpp
template<class M0, class... Ms>
    requires((SamePrecision<typename M0::value_type, typename Ms::value_type>) && ...)
constexpr auto blkdiag(const M0& m0, const Ms&... ms);
```

The blocks need not be square: the result has as many rows as theirs add up to, and as many columns. The blocks share one scalar, as the operators' operands do: a float block and a double one do not compile, so convert one with `.as<U>()`. A real block beside a complex one of its precision gives a complex result.

Note

Compare with MATLAB®'s blkdiag.

- `blkdiag(M0 m0, Ms... ms...);`: Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R].

```cpp
template<class M0, class... Ms>
    requires((SamePrecision<typename M0::value_type, typename Ms::value_type>) && ...)
constexpr auto blkdiag(const M0& m0, const Ms&... ms);
```

The blocks need not be square: the result has as many rows as theirs add up to, and as many columns. The blocks share one scalar, as the operators' operands do: a float block and a double one do not compile, so convert one with `.as<U>()`. A real block beside a complex one of its precision gives a complex result.

Note

Compare with MATLAB®'s blkdiag.

- `diag(Ts xs...);`: Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)`.

```cpp
template<class... Ts>
constexpr auto diag(Ts xs);
```

The size is the number of arguments. Integer arguments give a double matrix, so `diag(10, 1, 100)` is a valid Q, and beside a float they give a float one. A float and a double do not mix: write both in one precision.

Note

Compare with MATLAB®'s diag([a b …]).

- `diag(M A);`: Returns the diagonal of a square matrix as a column vector, a copy.

```cpp
template<class M>
    requires(M::rows() == M::cols())
constexpr auto diag(const M& A);
```

`A.diagonal()` is the same entries as a view, which writes them in place.

Note

Compare with MATLAB®'s diag(A).

- `diag(M v);`: Builds a square diagonal matrix from a column vector of two or more entries.

```cpp
template<class M>
    requires(M::cols() == 1 && M::rows() != 1)
constexpr auto diag(const M& v);
```

A vector of one entry is a 1×1 matrix, which is square, so `diag` of it returns its diagonal: the same one entry.

Note

Compare with MATLAB®'s diag(v).

- `diag(M v);`: Builds a square diagonal matrix from a row vector of two or more entries.

```cpp
template<class M>
    requires(M::rows() == 1 && M::cols() != 1)
constexpr auto diag(const M& v);
```

Note

Compare with MATLAB®'s diag(v).

- `diag(array<T, N> d);`: Builds a square diagonal matrix from a `damp::array` of its diagonal entries.

```cpp
template<size_t N, typename T>
    requires is_matrix_element_v<T>
constexpr Matrix<N, N, T> diag(const damp::array<T, N>& d);
```

Note

Compare with MATLAB®'s diag(v).

- `diag(Ts xs...);`: Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)`.

```cpp
template<class... Ts>
constexpr auto diag(Ts xs);
```

The size is the number of arguments. Integer arguments give a double matrix, so `diag(10, 1, 100)` is a valid Q, and beside a float they give a float one. A float and a double do not mix: write both in one precision.

Note

Compare with MATLAB®'s diag([a b …]).

- `diag(M A);`: Returns the diagonal of a square matrix as a column vector, a copy.

```cpp
template<class M>
    requires(M::rows() == M::cols())
constexpr auto diag(const M& A);
```

`A.diagonal()` is the same entries as a view, which writes them in place.

Note

Compare with MATLAB®'s diag(A).

- `diag(M v);`: Builds a square diagonal matrix from a column vector of two or more entries.

```cpp
template<class M>
    requires(M::cols() == 1 && M::rows() != 1)
constexpr auto diag(const M& v);
```

A vector of one entry is a 1×1 matrix, which is square, so `diag` of it returns its diagonal: the same one entry.

Note

Compare with MATLAB®'s diag(v).

- `diag(M v);`: Builds a square diagonal matrix from a row vector of two or more entries.

```cpp
template<class M>
    requires(M::rows() == 1 && M::cols() != 1)
constexpr auto diag(const M& v);
```

Note

Compare with MATLAB®'s diag(v).

- `diag(array<T, N> d);`: Builds a square diagonal matrix from a `damp::array` of its diagonal entries.

```cpp
template<size_t N, typename T>
    requires is_matrix_element_v<T>
constexpr Matrix<N, N, T> diag(const damp::array<T, N>& d);
```

Note

Compare with MATLAB®'s diag(v).

- `kron(A a, B b);`: Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each.

```cpp
template<class A, class B>
    requires SamePrecision<typename A::value_type, typename B::value_type>
constexpr auto kron(const A& a, const B& b);
```

An m × n A and a p × q B give an mp × nq `Matrix` whose block (i, j) is $a_{ij} B$. It assembles the matrices of a lifted model: `kron(Matrix<N, N>::identity(), A)` repeats A down the diagonal, and `kron(A, Matrix<2, 2>::identity())` gives each entry of A to two axes. A and B share one scalar, as the operators' operands do.

```cpp
constexpr Matrix A{{1.0, 2.0}, {3.0, 4.0}};
constexpr auto   K = kron(A, Matrix<2, 2>::identity()); // 4×4: [1·I 2·I; 3·I 4·I]
```

Note

Compare with MATLAB®'s kron(A, B).

- `kron(A a, B b);`: Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each.

```cpp
template<class A, class B>
    requires SamePrecision<typename A::value_type, typename B::value_type>
constexpr auto kron(const A& a, const B& b);
```

An m × n A and a p × q B give an mp × nq `Matrix` whose block (i, j) is $a_{ij} B$. It assembles the matrices of a lifted model: `kron(Matrix<N, N>::identity(), A)` repeats A down the diagonal, and `kron(A, Matrix<2, 2>::identity())` gives each entry of A to two axes. A and B share one scalar, as the operators' operands do.

```cpp
constexpr Matrix A{{1.0, 2.0}, {3.0, 4.0}};
constexpr auto   K = kron(A, Matrix<2, 2>::identity()); // 4×4: [1·I 2·I; 3·I 4·I]
```

Note

Compare with MATLAB®'s kron(A, B).

- `matlab::times(a, b);`: MATLAB® spelling of the entry-wise product, damp::hadamard.

```cpp
template<class A, class B>
    requires(A::rows() == B::rows() && A::cols() == B::cols() && SamePrecision<typename A::value_type, typename B::value_type>)
constexpr auto times(const A& a, const B& b);
```

Note

Compare with MATLAB®'s times(A, B), or A .* B.

- `matlab::eye<N>();`: Create an identity matrix of size n x n.

```cpp
template<size_t N, typename T = double>
constexpr auto eye();
```

Returns: constexpr Matrix<N, N, T>.

- `matlab::ones<N>();`: N×N matrix of ones.

```cpp
template<size_t N, typename T = double>
constexpr auto ones();
```

Note

Compare with MATLAB®'s ones(N).

## Linearization and optimization

- `matlab::linmod(dynamics, output, x_op, u_op, epsilon);`: MATLAB®-style nonlinear linearization about an operating point.

```cpp
template<size_t NX, size_t NU, typename T = double, typename F, typename H>
constexpr auto linmod(const F& dynamics,
                      const H& output,
                      const ColVec<NX, T>& x_op,
                      const ColVec<NU, T>& u_op,
                      T epsilon = T{0});
```

Forwards to design::linearize with the point (x_op, u_op) as an OperatingPoint: the Jacobians of the Dynamics ẋ = f(x, u) and the Measurement y = h(x, u) there, analytic when the model provides them, else by central differences.

| Argument | Meaning |
| --- | --- |
| `epsilon` | The relative central-difference step, a JacobianStep; 0 (or less): ∛eps, as MATLAB®'s linmod takes an empty perturbation. |

Returns: design::LinearizationResult with Jacobians A, B, C, D, and the operating point.

Note

Compare with MATLAB®'s [A,B,C,D] = linmod(model, x, u). MATLAB®'s several outputs are one design::LinearizationResult here.

- `matlab::quadprog(H, f, A, b);`: MATLAB® alias for the dense inequality-constrained QP solve.

```cpp
template<size_t NV, size_t NI, typename T = double>
constexpr damp::optional<ColVec<NV, T>> quadprog(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>& f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>& b);
```

Note

Compare with MATLAB®'s `x`=quadprog(H,f,A,b). Returns only the minimizer (`nullopt` unless the solve succeeded); for multipliers, objective, and status call design::solve_qp directly.

- `matlab::quadprog(H, f, A, b, Aeq, beq);`: MATLAB® alias for the equality-constrained QP solve.

```cpp
template<size_t NV, size_t NI, size_t NE, typename T = double>
constexpr damp::optional<ColVec<NV, T>> quadprog(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>& f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>& b,
    const Matrix<NE, NV, T>& Aeq,
    const ColVec<NE, T>& beq);
```

Note

Compare with MATLAB®'s `x`=quadprog(H,f,A,b,Aeq,beq). Returns only the minimizer (`nullopt` unless the solve succeeded); call design::solve_qp directly for multipliers and status.
