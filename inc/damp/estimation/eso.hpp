// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file eso.hpp
 * @brief Extended-state observer: design::eso → ESOResult → ESO
 *
 * The Han–Gao ESO for the SISO chain y⁽ⁿ⁾ = f + b₀ u. It estimates the output, its
 * derivatives, and the lumped disturbance f (model error, load, unknown input). ADRC is
 * this observer plus state feedback that cancels f̂; the observer is the part people run on its
 * own (a robust differentiator / disturbance estimate without a plant A, B, C).
 *
 * The runtime is the discrete current estimator of Miklosovic, Radke and Gao: the ESO's
 * linear dynamics discretized by ZOH, poles at e^{−ω_o T_s}. predict advances the state,
 * update corrects it with the measurement; step does both.
 *
 * @code
 * using namespace damp;
 * constexpr double kTs = 1e-3;
 * constexpr auto kRes = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, kTs); // ω_o, b₀, then T_s
 * static constinit ESO obs{kRes.as<float>()};
 *
 * // The ISR, with the reading and the input applied over the period before it
 * float tick(float y, float u_applied) {
 *     obs.step(y, u_applied);            // the estimate [ŷ, ẏ, f̂], also as obs.state()
 *     return obs.disturbance_estimate(); // f̂ / b₀, in u's units
 * }
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp {
namespace design {

/**
 * @struct ESOGains
 * @brief Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀.
 *
 * It is the input of `design::eso`, as in `design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, Ts)`, and the
 * observer half of the gains `design::adrc` takes (ADRCGains), whose observer has the same poles. On a plant,
 * `design::eso(plant, Ts, ESOGains{.bandwidth = 40.0})`, the order and a `b0` left at 0 are the plant's.
 *
 * @tparam T Scalar type (deduced from bandwidth when the type is named)
 */
template<typename T = double>
struct ESOGains {
    using option_kind = kind::ESOGains; ///< The spec of design::eso on a plant, the argument after the plant and Ts, never an option

    T bandwidth{}; ///< Observer bandwidth ωo [rad/s], > 0: every observer pole is at −ωo

    /**
     * @brief Plant high-frequency gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite (< 0 for a reverse-acting plant; 0 for a
     *        plain differentiator); on a plant, left at 0 it is the plant's.
     */
    damp::type_identity_t<T> b0{};
};

/**
 * @brief Extended-state observer design: the continuous gains β and the discrete ESO at Ts.
 *
 * The runtime ticks @f$\bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1}@f$, then
 * @f$\hat z_k = \bar z_k + L (y_k - \bar z_{k,0})@f$. Use `.as<U>()` to convert to another scalar, such
 * as `double` to `float`.
 *
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC
 */
template<size_t NX, typename T = double>
struct [[nodiscard]] ESOResult {
    static_assert(NX == 1 || NX == 2, "ESO supports 1st- and 2nd-order plants only");

    T bandwidth{}; ///< Observer bandwidth ωo [rad/s], placing all continuous poles at −ωo
    T b0{};        ///< Plant high-frequency gain b₀ in y⁽ⁿ⁾ = f + b₀u

    ColVec<NX + 1, T> beta{}; ///< Continuous ESO gains β placing poles at −ωo (for analysis)

    Matrix<NX + 1, NX + 1, T> Phi{};   ///< Discrete ZOH state transition matrix Φ of the integrator chain
    ColVec<NX + 1, T>         Gamma{}; ///< Discrete ZOH input vector Γ applied to the previous command u[k−1]
    ColVec<NX + 1, T>         L{};     ///< Current-estimator innovation gain L on y − z̄₀

    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed
    T            Ts{0};                               ///< Fixed-rate tick sample period [s]

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Estimation-error dynamics (I − L C)Φ, with all eigenvalues at exp(−ωo·Ts). */
    constexpr Matrix<NX + 1, NX + 1, T> error_dynamics() const {
        Matrix<NX + 1, NX + 1, T> E{};
        for (size_t i = 0; i <= NX; ++i) {
            for (size_t j = 0; j <= NX; ++j) {
                E(i, j) = Phi(i, j) - (L(i) * Phi(0, j)); // C picks row 0
            }
        }
        return E;
    }

    /** @brief The observer as a discrete state-space block from [u; y] to the estimate ẑ(k|k): the output's, its derivative's (NX = 2), then the disturbance's. */
    [[nodiscard]] constexpr StateSpace<NX + 1, 2, NX + 1, T> to_state_space() const {
        Matrix<1, NX + 1, T> C{};
        C(0, 0) = T{1};
        return detail::current_estimator(Phi, Matrix<NX + 1, 1, T>(Gamma), C, Matrix<1, 1, T>{}, Matrix<NX + 1, 1, T>(L), Ts);
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr ESOResult<NX, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief Fill the discrete ESO of @p r (Φ, Γ, L) from its b0, bandwidth, and Ts > 0: the ZOH model of
 *        the chain of integrators and the current-estimator gain with every pole at e^{−ω_o T_s}.
 *
 * Refuses (invalid_parameter) an ω_o T_s below eps of T, where λ is within an ulp of 1 and L ≈ 0
 * would never correct, and gains that do not fit in T.
 *
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC
 */
template<size_t NX, typename T>
constexpr void discrete_eso(ESOResult<NX, T>& r) {
    constexpr size_t       n = NX + 1;
    StateSpace<n, 1, 1, T> eso{};
    for (size_t i = 0; i < NX; ++i) {
        eso.A(i, i + 1) = T{1}; // ż_i = ẑ_{i+1}; f̂ enters the highest derivative
    }
    eso.B(NX - 1, 0) = r.b0;
    eso.C(0, 0) = T{1};
    const auto d_opt = discretize_zoh_impl(eso, r.Ts); // exact: A is nilpotent
    if (!d_opt) {
        set_status(r, DesignStatus::invalid_parameter); // b0 and Ts are checked finite first
        return;
    }
    const auto& d = *d_opt;

    const T h = r.Ts;
    const T wo_h = r.bandwidth * h;
    // Decided on ω_o T_s itself: under -ffast-math GCC 15 folds 1 − e^{−x} > 0 into x > 0, so a
    // test on m would pass while m rounds to 0.
    if (!(wo_h >= eps<T>())) {
        set_status(r, DesignStatus::invalid_parameter);
        return;
    }
    const T lambda = damp::exp(-wo_h);
    const T m = T{1} - lambda;
    if constexpr (NX == 1) {
        r.L(0) = m * (T{1} + lambda);
        r.L(1) = (m * m) / h;
    } else {
        r.L(0) = m * (T{1} + lambda + (lambda * lambda));
        r.L(1) = (T{3} * m * m * (T{1} + lambda)) / (T{2} * h);
        r.L(2) = (m * m * m) / (h * h);
    }

    r.Phi = d.A;
    for (size_t i = 0; i < n; ++i) {
        r.Gamma(i) = d.B(i, 0);
        bool finite = damp::isfinite(r.L(i)) && damp::isfinite(r.Gamma(i));
        for (size_t j = 0; j < n; ++j) {
            finite = finite && damp::isfinite(r.Phi(i, j));
        }
        if (!finite) {
            set_status(r, DesignStatus::invalid_parameter);
            return;
        }
    }
}

/** @brief The options design::eso takes: none. */
using eso_options = option_set<>;

/** @brief The spec design::eso takes after a plant and Ts. */
using eso_spec = spec_set<kind::ESOGains>;

/**
 * @brief What an ESO or an ADRC reads of its plant @p P, the chain y⁽ⁿ⁾ = f + b₀u it is taken as:
 *        its scalar and its order n, a StateSpace's states or a TransferFunction's relative degree
 */
template<typename P>
struct chain_plant {};
/** @brief A continuous SISO StateSpace: n its states. */
template<size_t NX, typename T, size_t NW, size_t NV>
struct chain_plant<StateSpace<NX, 1, 1, T, NW, NV>> {
    using scalar = T;                   ///< The plant's scalar
    static constexpr size_t order = NX; ///< n
};
/** @brief A TransferFunction: n its relative degree, the denominator's degree less the numerator's. */
template<size_t NN, size_t ND, typename T>
struct chain_plant<TransferFunction<NN, ND, T>> {
    using scalar = T;                                        ///< The plant's scalar
    static constexpr size_t order = (ND > NN) ? ND - NN : 0; ///< n
};

/** @brief A plant an ESO or an ADRC takes (chain_plant). */
template<typename P>
concept ChainPlant = requires { typename chain_plant<P>::scalar; };

/** @brief The scalar of the plant @p P of an ESO or an ADRC. */
template<typename P>
using chain_plant_scalar_t = chain_plant<P>::scalar;

/** @brief The order of the plant @p P of an ESO, 1 or 2; another does not compile. */
template<typename P>
consteval bool chain_order_fits() {
    constexpr size_t n = chain_plant<P>::order;
    static_assert(
        n == 1 || n == 2,
        "An ESO's order is its plant's, 1 or 2: a StateSpace of one or two states, "
        "or a TransferFunction whose denominator's degree is one or two above its numerator's, "
        "y⁽ⁿ⁾ = f + b₀u with the rest of the plant in f. Reduce a plant of higher order to the chain it acts as at the bandwidth."
    );
    return n == 1 || n == 2;
}

/**
 * @brief The plant's high-frequency gain b₀ = C·Aⁿ⁻¹·B, or 0 where its relative degree is below its
 *        n states: a D that is not 0, or a Markov parameter C·Aᵏ·B, k < n − 1, above its operands'
 *        roundoff
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr T chain_gain(const StateSpace<NX, 1, 1, T, NW, NV>& sys) {
    if (sys.D(0, 0) != T{0}) {
        return T{0};
    }
    Matrix<NX, 1, T> v = sys.B; // Aᵏ·B
    for (size_t k = 0; k + 1 < NX; ++k) {
        T m = T{0};
        T scale = T{0};
        for (size_t i = 0; i < NX; ++i) {
            m += sys.C(0, i) * v(i, 0);
            scale += damp::abs(sys.C(0, i) * v(i, 0));
        }
        if (damp::abs(m) > static_cast<T>(64 * NX) * eps<T>() * scale) {
            return T{0};
        }
        v = sys.A * v;
    }
    return (sys.C * v)(0, 0);
}

/** @brief b₀ of a TransferFunction, num[0]/den[0], or 0 where den[0] is. */
template<size_t NN, size_t ND, typename T>
[[nodiscard]] constexpr T chain_gain(const TransferFunction<NN, ND, T>& tf) {
    return (tf.den[0] != T{0}) ? (tf.num[0] / tf.den[0]) : T{0};
}

/** @brief The plant @p P's realization as a StateSpace: itself, or a TransferFunction's controllable form (nullopt where den[0] = 0). */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<StateSpace<NX, 1, 1, T, NW, NV>> chain_realization(const StateSpace<NX, 1, 1, T, NW, NV>& sys) {
    return sys;
}
/** @brief A TransferFunction's. */
template<size_t NN, size_t ND, typename T>
[[nodiscard]] constexpr auto chain_realization(const TransferFunction<NN, ND, T>& tf) {
    return tf.to_state_space();
}

/**
 * @brief Readies the gains @p g of an ESO or an ADRC on @p plant at @p Ts: its `b0` the plant's
 *        where left at 0
 * @return plant_status's for the plant's realization at Ts (invalid_sample_time for a discrete one
 *         or a Ts that is not finite and positive, bad_weights for an entry that is not finite);
 *         invalid_parameter for a `b0` that is not finite, a TransferFunction with den[0] = 0, or a
 *         plant whose relative degree is not its order, so that no b₀ is the plant's; else ok
 */
template<typename P, typename Gains>
[[nodiscard]] constexpr DesignStatus chain_gains(const P& plant, chain_plant_scalar_t<P> Ts, Gains& g) {
    using T = chain_plant_scalar_t<P>;
    const auto sys = chain_realization(plant);
    if (!sys) {
        return DesignStatus::invalid_parameter; // den[0] = 0
    }
    if (const DesignStatus st = plant_status(*sys, Ts, Domain::sampled); st != DesignStatus::ok) {
        return st;
    }
    if (!damp::isfinite(g.b0)) {
        return DesignStatus::invalid_parameter; // before the test for 0, which a NaN may pass under -ffinite-math-only
    }
    if (g.b0 == T{0}) {
        g.b0 = chain_gain(plant);
    }
    return (damp::isfinite(g.b0) && g.b0 != T{0}) ? DesignStatus::ok : DesignStatus::invalid_parameter;
}

} // namespace detail

/**
 * @brief Designs an extended-state observer of a first- or second-order chain, every pole at −ωo,
 *        deployed at Ts.
 *
 * Designs an extended-state observer (ESO), which estimates a plant's output, its derivatives, and the lumped
 * disturbance on it (model error, load, unknown input). It is the Han–Gao observer for the SISO chain
 * y⁽ⁿ⁾ = f + b₀u, with f the disturbance, and needs no plant matrices A, B, C. ADRC is this observer plus state feedback that cancels f̂ (see `design::adrc`). The
 * observer also serves on its own, as a differentiator or a disturbance estimate. The result runs on ESO,
 * `ESO obs{res.as<float>()}` or `Law<kRes, T>`. Its `predict` advances the state, `update` corrects it
 * with the measurement, and `step` does both.
 *
 * The estimate is [ŷ, f̂] for NX = 1 and [ŷ, ẏ, f̂] for NX = 2, with every observer pole at
 * @f$-\omega_o@f$. On a plant, `eso(plant, Ts, ESOGains{…})`, the order and @f$b_0@f$ are the
 * plant's. The continuous design's gains β (binomial) are in the result for analysis. Only plant
 * orders NX = 1 and NX = 2 are supported, as in linear ADRC. The observer never divides by b₀. A negative
 * b₀ is a reverse-acting plant, which `design::adrc` takes too, and b₀ = 0 with u = 0 is a plain
 * differentiator of y.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRes = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, kTs); // the gains, then Ts
 * static constinit ESO obs{kRes.as<float>()};
 *
 * // The ISR, with the reading and the input applied over the period before it
 * float tick(float y, float u_applied) {
 *     obs.step(y, u_applied);            // z = [ŷ, ẏ, f̂]
 *     return obs.disturbance_estimate(); // f̂ / b₀, in u's units
 * }
 * @endcode
 *
 * @tparam NX The plant's order n: 1 or 2, another does not compile. The observer estimates NX + 1 states.
 * @param gains The observer bandwidth ωo [rad/s] and the plant's high-frequency gain b₀.
 * @param Ts The runtime's sample period [s], finite and positive.
 * @param opts No option yet: the pack keeps the shape every design shares, and an option given here does not compile.
 * @return The design, an @ref ESOResult, with β, Φ, Γ, L, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive. This is checked first.
 * - `invalid_parameter`: `bandwidth` is not finite and positive; `b0` is not finite; the product
 *   `bandwidth * Ts` is below the machine epsilon of T, where the observer would never correct; or a gain does
 *   not fit in T.
 *
 * @par Algorithm
 * The design builds the discrete ESO the runtime ticks (Miklosovic, Radke & Gao, 2006). The ESO's linear
 * dynamics, with A the chain of integrators,
 * @f[
 *   \dot z = A z + B u + \beta (y - C z)
 * @f]
 * are discretized by ZOH (`discretize`), exact for this model, to @f$(\Phi, \Gamma)@f$. The current
 * estimator
 * @f[
 *   \bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1},\qquad
 *   \hat z_k = \bar z_k + L\,(y_k - C \bar z_k)
 * @f]
 * has error dynamics @f$(I - L C)\Phi@f$, and @f$L@f$ places all its poles at
 * @f$\lambda = e^{-\omega_o T_s}@f$, the image of the continuous poles at @f$-\omega_o@f$:
 * @f[
 *   n = 2:\ L = \begin{bmatrix} 1-\lambda^2 \\ (1-\lambda)^2/T_s \end{bmatrix},\qquad
 *   n = 3:\ L = \begin{bmatrix} 1-\lambda^3 \\ \tfrac{3}{2}(1-\lambda)^2(1+\lambda)/T_s \\
 *              (1-\lambda)^3/T_s^2 \end{bmatrix}.
 * @f]
 * The runtime ticks the two equations of the current estimator directly. It forms the innovation
 * @f$y_k - C \bar z_k@f$ first, so a large @f$|y|@f$ does not cancel inside the disturbance estimate. The
 * poles stay at @f$e^{-\omega_o T_s}@f$ for any @f$\omega_o T_s@f$. Those of a forward-Euler step of the
 * continuous ESO, @f$1 - \omega_o T_s@f$, leave the unit circle for @f$\omega_o T_s > 2@f$.
 *
 * @see "From PID to Active Disturbance Rejection Control" (Han, 2009), IEEE Transactions on Industrial Electronics 56(3)
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains
 * @see design::adrc — this observer plus state feedback that cancels f̂
 */
template<size_t NX, typename T, typename... Opts>
    requires(!detail::design_option<T>)
constexpr ESOResult<NX, T> eso(const ESOGains<T>& gains, T Ts, const Opts&... opts) {
    static_assert(NX == 1 || NX == 2, "ESO supports 1st- and 2nd-order plants only");
    detail::eso_options::check<Opts...>();
    (static_cast<void>(opts), ...);

    if (!damp::finite_positive(Ts)) {
        return detail::refused<ESOResult<NX, T>>(DesignStatus::invalid_sample_time);
    }
    const T    wo = gains.bandwidth;
    const T    b0 = gains.b0;
    const bool ok = damp::finite_positive(wo) && damp::isfinite(b0);
    if (!ok) {
        return detail::refused<ESOResult<NX, T>>(DesignStatus::invalid_parameter);
    }

    ColVec<NX + 1, T> beta{};
    constexpr size_t  n = NX + 1;
    for (size_t i = 1; i <= n; ++i) {
        T binom = T{1};
        for (size_t k = 1; k <= i; ++k) {
            binom *= static_cast<T>(n - k + 1);
            binom /= static_cast<T>(k);
        }
        const T power = damp::pow(wo, static_cast<int>(i)); // saturates at max()
        if (!(power < (damp::numeric_limits<T>::max() / binom))) {
            return detail::refused<ESOResult<NX, T>>(DesignStatus::invalid_parameter);
        }
        beta[i - 1] = binom * power;
    }

    ESOResult<NX, T> out{
        .bandwidth = wo,
        .b0 = b0,
        .beta = beta,
        .success = true,
        .status = DesignStatus::ok,
        .Ts = Ts,
    };
    detail::discrete_eso(out);
    if (!out.success) {
        return detail::refused<ESOResult<NX, T>>(out.status);
    }
    return out;
}

/** @brief Refuses a call without `Ts`. */
template<size_t NX, typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto eso(const ESOGains<T>& gains, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return eso<NX>(gains, T{0}, opts...);
}

/**
 * @brief Designs an extended-state observer of a continuous plant, its order and b₀ the plant's,
 *        deployed at Ts.
 *
 * The plant is the chain @f$y^{(n)} = f + b_0 u@f$ it acts as: a `StateSpace` of n states, its
 * @f$b_0 = C A^{n-1} B@f$, or a `TransferFunction` of relative degree n, its @f$b_0@f$ the ratio of
 * the leading coefficients. So the order is deduced, and a `b0` left at 0 in the gains is the
 * plant's; one given is used as given, a deliberate mismatch included. The rest of the plant's
 * dynamics is the disturbance the observer estimates. A plant of another order does not compile.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kMotor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}}; // 20/(s(0.05s + 1)): n = 2, b₀ = 400
 * constexpr auto res = design::eso(kMotor, kTs, design::ESOGains{.bandwidth = 40.0});
 * static constinit ESO obs{res.as<float>()};
 * @endcode
 *
 * @param plant Continuous SISO plant, a `StateSpace` of 1 or 2 states or a `TransferFunction` of relative degree 1 or 2.
 * @param Ts The runtime's sample period [s], finite and positive.
 * @param gains `ESOGains`, its type named: the bandwidth ωo, and `b0` left at 0 for the plant's.
 * @param opts None: an option does not compile.
 * @return The design, an @ref ESOResult of the plant's order, with β, Φ, Γ, L, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive, or the plant is discrete.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: as without a plant, and for a `TransferFunction` with `den[0] = 0`, or a `StateSpace` whose relative degree is
 *   below its states (a feedthrough, or @f$C A^k B \neq 0@f$ for @f$k < n - 1@f$), so that it gives
 *   no @f$b_0@f$.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::ChainPlant<P>
[[nodiscard]] constexpr auto eso(const P& plant, damp::type_identity_t<detail::chain_plant_scalar_t<P>> Ts, const Spec& gains = Spec{}, const Opts&... opts) {
    using T = detail::chain_plant_scalar_t<P>;
    constexpr bool kFits = detail::eso_spec::check<Spec>() && detail::chain_order_fits<P>();
    using Result = ESOResult<kFits ? detail::chain_plant<P>::order : 1, T>;
    if constexpr (!kFits) {
        static_cast<void>(plant);
        static_cast<void>(Ts);
        static_cast<void>(gains);
        (static_cast<void>(opts), ...);
        return Result{}; // the message says why: nothing further
    } else {
        ESOGains<T> g{.bandwidth = static_cast<T>(gains.bandwidth), .b0 = static_cast<T>(gains.b0)};
        if (const DesignStatus st = detail::chain_gains(plant, Ts, g); st != DesignStatus::ok) {
            detail::eso_options::check<Opts...>();
            return detail::refused<Result>(st);
        }
        return eso<detail::chain_plant<P>::order>(g, Ts, opts...);
    }
}

/** @brief Refuses a call without `Ts`. */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::ChainPlant<P> && (!detail::gives_sample_time<Spec>)
constexpr auto eso(const P& plant, const Spec& gains = Spec{}, const Opts&... opts) {
    detail::refuse_without_ts<P, Spec, Opts...>();
    return eso(plant, detail::chain_plant_scalar_t<P>{0}, gains, opts...);
}

} // namespace design

namespace detail {

/** @brief Where an ESO keeps its maps: in the object, dense, any value at run time (Law<kRes, T>::Dense's). */
template<size_t NX, typename T>
struct HeldESO {
    static constexpr bool    constant = false;               ///< The matrices are members
    static constexpr Checked checked = Checked::at_run_time; ///< The design is checked at run time: valid() reports it
    using Phi = Matrix<NX + 1, NX + 1, T>;                   ///< Φ
    using Gamma = ColVec<NX + 1, T>;                         ///< Γ
    using L = ColVec<NX + 1, T>;                             ///< L
    using Period = HeldValue<T>;                             ///< T_s
};

/**
 * @brief A `constexpr` ESO design's maps on its nonzeros, in the runtime's scalar: the store of its
 *        Law<kRes, T>, constants of the type, or of its ::Tunable, members, which set_gains replaces
 *        within that structure. The chain of integrators' zeros are no code and no storage, and on
 *        constants its ones no multiply.
 *
 * @tparam Res   design::eso's result, `constexpr`
 * @tparam Where Where the maps live: members (::Tunable), or constants of the type (Law<kRes, T>)
 */
template<const auto& Res, typename T, Storage Where>
struct ESOStore {
    static constexpr bool    constant = Where == Storage::constants; ///< The maps are constants of the type
    static constexpr Checked checked = Checked::where_declared;      ///< The design was checked where the Law is declared

    static constexpr auto            design = damp::as<T>(Res);        ///< The design, in the runtime's scalar
    static constexpr size_t          N = decltype(design.Phi)::rows(); ///< The observer's states
    static constexpr auto            kPhi = design.Phi;                ///< Φ
    static constexpr Matrix<N, 1, T> kGamma = design.Gamma;            ///< Γ
    static constexpr Matrix<N, 1, T> kL = design.L;                    ///< L
    static constexpr T               kPeriod = design.Ts;              ///< T_s

    using Phi = OnDesign<kPhi, Where>;     ///< Φ
    using Gamma = OnDesign<kGamma, Where>; ///< Γ
    using L = OnDesign<kL, Where>;         ///< L
    using Period = TypeConstant<kPeriod>;  ///< T_s: the design's on both, as set_gains refuses another
};

} // namespace detail

/**
 * @ingroup discrete_estimators
 * @brief Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped
 *        disturbance on it.
 *
 * Call `step(y, u)` once per period, with the reading and the input applied over the period before it:
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kRes = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, kTs);
 * static constinit ESO obs{kRes.as<float>()}; // a failed design does not compile
 *
 * // Each tick, with the reading y and the input u_previous applied over the period before it
 * float tick(float y, float u_previous) {
 *     const auto& z = obs.step(y, u_previous); // [ŷ, ẏ, f̂]
 *     return z[1];                             // ẏ
 * }
 * @endcode
 *
 * The estimate is [ŷ, f̂] on a plant of order 1 and [ŷ, ẏ, f̂] on one of order 2, with the disturbance f in
 * the units of the output's highest derivative, y⁽ⁿ⁾ = f + b₀u. `disturbance_estimate()` gives it in the units
 * of u instead, f̂/b₀, as every estimator's does: `u − obs.disturbance_estimate()` cancels it.
 *
 * `predict(u)` and `update(y)` are the two halves of a step. For low latency, call `update(y)`, compute, and
 * write the command, then `back_calculate(u_sat)` with the input the plant received, and `predict()`.
 * Through a missed sample, call `predict` alone.
 *
 * A reading that is not finite, or any reading on an observer that is not valid(), is refused: the estimate
 * stays as it was, and `last_status()` says so.
 *
 * @par Algorithm
 * The observer runs the discrete current estimator that `design::eso` builds:
 * @f[
 *   \bar z_k = \Phi \hat z_{k-1} + \Gamma u_{k-1}, \qquad
 *   \hat z_k = \bar z_k + L\,(y_k - \bar z_{k,0}) .
 * @f]
 *
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC
 *
 * @tparam NX    Order of the plant, 1 or 2. The observer estimates NX + 1 states.
 * @tparam T     Scalar type (default: float).
 * @tparam Store Where Φ, Γ, and L are stored: members by default. `Law<kRes, T>` names the type that holds them as constants.
 */
template<size_t NX, typename T = float, typename Store = detail::HeldESO<NX, T>>
class ESO {
    static_assert(NX == 1 || NX == 2, "ESO supports 1st- and 2nd-order plants only");

    template<size_t, typename, typename>
    friend class ESO;

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store::Phi    Phi_{};                         ///< ZOH state map
    [[no_unique_address]] Store::Gamma  Gamma_{};                       ///< ZOH input map
    [[no_unique_address]] Store::L      L_{};                           ///< Current-estimator gain
    ColVec<NX + 1, T>                   z_{};                           ///< ESO state: [ŷ, ŷ̇, …, f̂]
    ColVec<1, T>                        innov_{};                       ///< The last innovation y − ŷ the update took
    T                                   u_prev_{T{0}};                  ///< Last applied command (post-saturation)
    [[no_unique_address]] Store::Period period_{};                      ///< [s] The design's sample time
    UpdateStatus                        last_status_{UpdateStatus::ok}; ///< What the last measurement update did

    /** @brief A successful discrete (Ts > 0) design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::checked> valid_{Store::constant};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an observer with no design, which is not `valid()` until it is assigned one; a `Law<kRes, T>` is valid. */
    constexpr ESO() = default;

    /** @brief Constructs the observer from a design in another scalar. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ESO(const design::ESOResult<NX, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ESO(damp::as<T>(result)) {}

    /**
     * @brief Constructs the observer from its design, at an estimate of 0.
     *
     * A failed design does not compile when constant-evaluated, and the error names its status. At run time
     * `valid()` is false and the estimate is held.
     */
    constexpr ESO(const design::ESOResult<NX, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(result.success && damp::finite_positive(result.Ts)) {
        if ((!result.success || !damp::finite_positive(result.Ts)) && damp::is_constant_evaluated()) {
            // constant-evaluated (constinit / constexpr): a failed design does not compile
            detail::refuse_failed_design(result.success ? design::DesignStatus::invalid_sample_time : result.status);
        }
        if constexpr (!Store::constant) {
            if (valid_ && detail::design_runs(admits(result), design::DesignStatus::invalid_parameter)) { // every map finite, with a place in the store
                install(result);
            } else {
                valid_ = false;
            }
        }
    }

    /** @brief Constructs the same observer, with its state, in another scalar, or from a Law<kRes, T> onto members. */
    template<typename U, typename S>
        requires(damp::is_same_v<Store, detail::HeldESO<NX, T>>)
    constexpr ESO(const ESO<NX, U, S>& other)
        : Phi_(damp::as<T>(detail::dense_of(other.Phi_))),
          Gamma_(damp::as<T>(detail::dense_of(other.Gamma_))),
          L_(damp::as<T>(detail::dense_of(other.L_))),
          z_(damp::as<T>(other.z_)),
          innov_(damp::as<T>(other.innov_)),
          u_prev_(static_cast<T>(other.u_prev_)),
          period_(static_cast<T>(other.sample_time())),
          last_status_(other.last_status_),
          valid_(other.valid_) {}

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Advances the estimate by one period, with the input `u` that the plant receives over it.
     *
     * The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is
     * refused until a `reset()`. Check it first, with damp::isfinite, where it can be.
     */
    constexpr void predict(const ColVec<1, T>& u) {
        if (valid_) {
            u_prev_ = u[0];
            predict();
        }
    }

    /** @brief Advances the estimate by one period, with the last input: that of `back_calculate`, or of the last `predict`. */
    constexpr void predict() {
        if (valid_) {
            z_ = ColVec<NX + 1, T>((Phi_ * z_) + (Gamma_ * ColVec<1, T>{u_prev_}));
        }
    }

    /**
     * @brief Corrects the estimate with the reading `y`, without advancing time.
     *
     * A reading that is not finite, or any reading on an observer that is not valid(), is refused: the
     * estimate stays as it was, and `last_status()` says so.
     */
    constexpr void update(const ColVec<1, T>& y) {
        if (!valid_) {
            last_status_ = UpdateStatus::refused; // the state stays where predict left it
            return;
        }
        detail::correct_estimate(z_, [this, y](ColVec<NX + 1, T>& z) {
            const T innovation = y[0] - z[0];
            if (!damp::isfinite(innovation)) {
                last_status_ = UpdateStatus::refused; // the state stays where predict left it
                return;
            }
            z = ColVec<NX + 1, T>(z + (L_ * ColVec<1, T>{innovation}));
            innov_[0] = innovation;
            last_status_ = UpdateStatus::ok;
        });
    }

    /**
     * @brief Runs one tick, given the reading first and then the last input: predicts with the input, then corrects with the reading.
     *
     * With one input and one output, the two swapped compile too, so mind the order.
     *
     * @param y The reading taken now.
     * @param u The input applied over the period before it.
     * @return The estimate, as `state()` gives it.
     */
    constexpr const ColVec<NX + 1, T>& step(const ColVec<1, T>& y, const ColVec<1, T>& u) {
        predict(u);
        update(y);
        return z_;
    }

    /** @brief Runs one tick with the last input: that of `back_calculate`, or of the last `step(y, u)`. */
    constexpr const ColVec<NX + 1, T>& step(T y) {
        predict();
        update(y);
        return z_;
    }

    /**
     * @brief Records the input the plant received, for the next `predict()` or `step(y)`.
     *
     * @param u_sat The input applied, with any feedforward added after the law in it.
     * @param u_ff  Not used: it is here so that the signature is that of the laws.
     */
    constexpr void back_calculate(T u_sat, [[maybe_unused]] T u_ff = T{0}) { u_prev_ = u_sat; }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns whether the last update took its reading (`ok`) or refused it (`refused`). */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Returns the innovation y − ŷ of the last reading that was taken, 0 before the first. */
    [[nodiscard]] constexpr const ColVec<1, T>& innovation() const { return innov_; }

    /** @brief Returns true when the observer was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the sample time its design was made for [s], the period of a `predict`. */
    [[nodiscard]] constexpr T sample_time() const { return period_.value(); }

    /** @brief Returns the estimate, [ŷ, f̂] on a plant of order 1 and [ŷ, ẏ, f̂] on one of order 2. */
    [[nodiscard]] constexpr const ColVec<NX + 1, T>& state() const { return z_; }

    /** @brief Returns the estimate of the output, ŷ. */
    [[nodiscard]] constexpr T output() const { return z_[0]; }

    /**
     * @brief Returns the estimate of the lumped disturbance in the units of u, f̂/b₀: what adds to u, so that `u − d̂` cancels it.
     *
     * The last entry of `state()` is f̂ itself, in the units of the output's highest derivative. With b₀ = 0,
     * a plain differentiator, no input cancels it, and this returns 0.
     */
    [[nodiscard]] constexpr T disturbance_estimate() const {
        const T b0_Ts = Gamma_(NX - 1, 0); // the chain's ZOH: b₀Ts into the highest derivative, whose f̂ enters by Φ's Ts
        return (b0_Ts != T{0}) ? ((z_[NX] * Phi_(NX - 1, NX)) / b0_Ts) : T{0};
    }

    /** @brief Returns the input that the next `predict()` uses: that of `back_calculate`, or of the last tick. */
    [[nodiscard]] constexpr T last_command() const { return u_prev_; }

    /** @brief Sets the estimate, the innovation, and the last input to 0, and forgets the last status. */
    constexpr void reset() { static_cast<void>(reset(ColVec<NX + 1, T>{})); } // zeros are finite

    /**
     * @brief Restarts the observer from the estimate `z0`, with the innovation and the last input at 0.
     *
     * A start from the first reading, [y₀, 0, 0], avoids the transient of a start from 0.
     *
     * @param z0 The estimate, as `state()` reports it.
     * @return True when the observer restarted. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NX + 1, T>& z0) {
        if (!detail::entries_finite(z0)) {
            return false;
        }
        z_ = z0;
        innov_ = ColVec<1, T>{};
        u_prev_ = T{0};
        last_status_ = UpdateStatus::ok;
        return true;
    }

    // ---- gains --------------------------------------------------------------------------

    /**
     * @brief Installs another design of the same order, in any scalar, such as one with another bandwidth.
     *
     * The estimate and the last input stay. An observer that was not valid() starts on the design, as the
     * constructor does. `Law<kRes, T>` has no `set_gains`, since its maps are constants of the type.
     *
     * @param result The design, from `design::eso`.
     * @return True when it is in force. False, with nothing changed, for a failed design, one for another
     *         `sample_time()` than a running observer's, an entry that is not finite, and, on a `constexpr`
     *         design's `::Tunable`, for a nonzero where its design has an exact 0: a b₀ other than 0 where that
     *         design's is 0.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires(!Store::constant)
    [[nodiscard]] constexpr bool set_gains(const design::ESOResult<NX, U>& result) {
        const auto r = damp::as<T>(result);
        if (!r.success || !damp::finite_positive(r.Ts) || !admits(r)) {
            return false;
        }
        const detail::Redesign redesign = detail::redesign_on(*this, r);
        if (redesign == detail::Redesign::retunes) {
            install(r);
        }
        return redesign != detail::Redesign::refused;
    }

private:
    // ---- construction -------------------------------------------------------------------

    /** @brief Whether every map of @p result has a place in the stores: finite, and on a masked store zero off its mask. */
    [[nodiscard]] static constexpr bool admits(const design::ESOResult<NX, T>& result) {
        return detail::store_admits<typename Store::Phi>(result.Phi) && detail::store_admits<typename Store::Gamma>(Matrix<NX + 1, 1, T>(result.Gamma))
            && detail::store_admits<typename Store::L>(Matrix<NX + 1, 1, T>(result.L));
    }

    /** @brief @p result's maps into the stores, which admits() has checked they fit. */
    constexpr void install(const design::ESOResult<NX, T>& result)
        requires(!Store::constant)
    {
        Phi_ = typename Store::Phi(result.Phi);
        Gamma_ = typename Store::Gamma(Matrix<NX + 1, 1, T>(result.Gamma));
        L_ = typename Store::L(Matrix<NX + 1, 1, T>(result.L));
        if constexpr (!Store::Period::constant) {
            period_.set(result.Ts);
        }
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<size_t NX, typename T>
ESO(const design::ESOResult<NX, T>&) -> ESO<NX, T>;

namespace detail {

/** @brief An ESO design deploys as ESO, on the nonzeros of its Φ, Γ, and L; ::Tunable's set_gains(res) installs a redesign within them. */
template<size_t NX, typename U>
struct law_family<design::ESOResult<NX, U>> {
    template<const auto& Res, typename T>
    using dense = ESO<NX, T>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = ESO<NX, T, ESOStore<Res, T, Storage::members>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = ESO<NX, T, ESOStore<Res, T, Storage::constants>>; ///< On the design's nonzeros, as constants of the type
};

} // namespace detail

} // namespace damp
