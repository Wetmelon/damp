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
 * this observer plus a PD law that cancels f̂; the observer is the part people run on its
 * own (a robust differentiator / disturbance estimate without a plant A, B, C).
 *
 * The runtime is the discrete current estimator of Miklosovic, Radke and Gao: the ESO's
 * linear dynamics discretized by ZOH, poles at e^{−ω_o T_s}. predict advances the state,
 * update corrects it with the measurement; step does both.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto res = design::eso<2>({.wo = 40.0, .b0 = 20.0}, kTs); // ω_o, b₀, then T_s
 * static constinit ESO obs{res.as<float>()};
 * // ISR: z = [ŷ, ẏ, f̂]
 * const auto z = obs.step(y, u_applied);
 * const float fhat = obs.disturbance();
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/**
 * @struct ESOGains
 * @brief Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀.
 *
 * It is the input of `design::eso`, as in `design::eso<2>({.wo = 40.0, .b0 = 20.0}, Ts)`, and the
 * observer half of the gains `design::adrc` takes (ADRCGains).
 *
 * @tparam T Scalar type (deduced from wo when the type is named)
 */
template<typename T = double>
struct ESOGains {
    T                        wo{}; ///< Observer bandwidth ωo [rad/s], > 0: every observer pole is at −ωo
    damp::type_identity_t<T> b0{}; ///< Plant high-frequency gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite (< 0 for a reverse-acting plant; 0 for a plain differentiator)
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

    T wo{}; ///< Observer bandwidth ωo [rad/s], placing all continuous poles at −ωo
    T b0{}; ///< Plant high-frequency gain b₀ in y⁽ⁿ⁾ = f + b₀u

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
 * @brief Fill the discrete ESO of @p r (Φ, Γ, L) from its b0, wo, and Ts > 0: the ZOH model of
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
    const T wo_h = r.wo * h;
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

} // namespace detail

/**
 * @brief Designs an extended-state observer of a first- or second-order chain, every pole at −ωo,
 *        deployed at Ts.
 *
 * Designs an extended-state observer (ESO), which estimates a plant's output, its derivatives, and the lumped
 * disturbance on it (model error, load, unknown input). It is the Han–Gao observer for the SISO chain
 * y⁽ⁿ⁾ = f + b₀u, with f the disturbance, and needs no plant matrices A, B, C. ADRC is this observer plus a PD law that cancels f̂ (see `design::adrc`). The
 * observer also serves on its own, as a differentiator or a disturbance estimate. The result runs on ESO,
 * `ESO obs{res.as<float>()}` or `Law<kRes, T>`. Its `predict` advances the state, `update` corrects it
 * with the measurement, and `step` does both.
 *
 * The estimate is [ŷ, f̂] for NX = 1 and [ŷ, ẏ, f̂] for NX = 2, with every observer pole at
 * @f$-\omega_o@f$. The continuous design's gains β (binomial) are in the result for analysis. Only plant
 * orders NX = 1 and NX = 2 are supported, as in linear ADRC. The observer never divides by b₀. A negative
 * b₀ is a reverse-acting plant, which `design::adrc` takes too, and b₀ = 0 with u = 0 is a plain
 * differentiator of y.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto res = design::eso<2>({.wo = 40.0, .b0 = 20.0}, kTs); // the gains, then Ts
 * static constinit ESO obs{res.as<float>()};
 * // ISR: z = [ŷ, ẏ, f̂]
 * const auto z = obs.step(y, u_applied);
 * const float fhat = obs.disturbance();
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
 * - `invalid_parameter`: the bandwidth `wo` is not finite and positive; `b0` is not finite; the product
 *   `wo * Ts` is below the machine epsilon of T, where the observer would never correct; or a gain does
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
 * @see design::adrc — this observer plus a PD law that cancels f̂
 */
template<size_t NX, typename T, typename... Opts>
constexpr ESOResult<NX, T> eso(const ESOGains<T>& gains, T Ts, const Opts&... opts) {
    static_assert(NX == 1 || NX == 2, "ESO supports 1st- and 2nd-order plants only");
    detail::eso_options::check<Opts...>();
    (static_cast<void>(opts), ...);

    if (!damp::finite_positive(Ts)) {
        return detail::refused<ESOResult<NX, T>>(DesignStatus::invalid_sample_time);
    }
    const T    wo = gains.wo;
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
        .wo = wo,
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

} // namespace design

namespace detail {

/** @brief Where an ESO keeps its maps: in the object, dense, any value at run time (Law<kRes, T>::Dense's). */
template<size_t NX, typename T>
struct HeldESO {
    static constexpr bool constant = false; ///< The matrices are members
    static constexpr bool checked = false;  ///< The design is checked at run time: valid() reports it
    using Phi = Matrix<NX + 1, NX + 1, T>;  ///< Φ
    using Gamma = ColVec<NX + 1, T>;        ///< Γ
    using L = ColVec<NX + 1, T>;            ///< L
};

/**
 * @brief A `constexpr` ESO design's maps on its nonzeros, in the runtime's scalar: the store of its
 *        Law<kRes, T>, constants of the type, or of its ::Tunable, members, which set_gains replaces
 *        within that structure. The chain of integrators' zeros are no code and no storage, and on
 *        constants its ones no multiply.
 *
 * @tparam Res design::eso's result, `constexpr`
 */
template<const auto& Res, typename T, bool Constant>
struct ESOStore {
    static constexpr bool constant = Constant; ///< The maps are constants of the type
    static constexpr bool checked = true;      ///< The design was checked where the Law is declared

    static constexpr auto            design = Res.template as<T>();    ///< The design, in the runtime's scalar
    static constexpr size_t          N = decltype(design.Phi)::rows(); ///< The observer's states
    static constexpr auto            kPhi = design.Phi;                ///< Φ
    static constexpr Matrix<N, 1, T> kGamma = design.Gamma;            ///< Γ
    static constexpr Matrix<N, 1, T> kL = design.L;                    ///< L

    using Phi = OnDesign<kPhi, Constant>;     ///< Φ
    using Gamma = OnDesign<kGamma, Constant>; ///< Γ
    using L = OnDesign<kL, Constant>;         ///< L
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
 * constexpr auto kRes = design::eso<2>({.wo = 40.0, .b0 = 20.0}, kTs);
 * static constinit ESO obs{kRes.as<float>()}; // a failed design does not compile
 * // each tick:
 * const auto& z = obs.step(y, u_previous);    // [ŷ, ẏ, f̂]
 * const float load = obs.disturbance();       // f̂
 * @endcode
 *
 * The estimate is [ŷ, f̂] on a plant of order 1 and [ŷ, ẏ, f̂] on one of order 2, with the disturbance f in
 * the units of the output's highest derivative, y⁽ⁿ⁾ = f + b₀u.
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

    [[no_unique_address]] Store::Phi                       Phi_{};                         ///< ZOH state map
    [[no_unique_address]] Store::Gamma                     Gamma_{};                       ///< ZOH input map
    [[no_unique_address]] Store::L                         L_{};                           ///< Current-estimator gain
    ColVec<NX + 1, T>                                      z_{};                           ///< ESO state: [ŷ, ŷ̇, …, f̂]
    ColVec<1, T>                                           innov_{};                       ///< The last innovation y − ŷ the update took
    T                                                      u_prev_{T{0}};                  ///< Last applied command (post-saturation)
    UpdateStatus                                           last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    [[no_unique_address]] detail::Validity<Store::checked> valid_{Store::constant};        ///< A successful discrete (Ts > 0) design; always true, in no storage, on a `constexpr` design's Law and ::Tunable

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
    }

public:
    /** @brief Constructs an observer with no design, which is not `valid()` until it is assigned one; a `Law<kRes, T>` is valid. */
    constexpr ESO() = default;

    /** @brief Constructs the observer from a design in another scalar. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr ESO(const design::ESOResult<NX, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ESO(result.template as<T>()) {}

    /**
     * @brief Constructs the observer from its design, at an estimate of 0.
     *
     * A failed design does not compile when constant-evaluated, and the error names its status. At run time
     * `valid()` is false and the estimate is held.
     */
    constexpr ESO(const design::ESOResult<NX, T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(result.success && damp::finite_positive(result.Ts)) {
        if ((!result.success || !damp::finite_positive(result.Ts)) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.success ? design::DesignStatus::invalid_sample_time : result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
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
        : Phi_(detail::dense_of(other.Phi_).template as<T>()),
          Gamma_(detail::dense_of(other.Gamma_).template as<T>()),
          L_(detail::dense_of(other.L_).template as<T>()),
          z_(other.z_.template as<T>()),
          innov_(other.innov_.template as<T>()),
          u_prev_(static_cast<T>(other.u_prev_)),
          last_status_(other.last_status_),
          valid_(other.valid_) {}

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

    /** @brief Returns whether the last update took its reading (`ok`) or refused it (`refused`). */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Returns the innovation y − ŷ of the last reading that was taken, 0 before the first. */
    [[nodiscard]] constexpr const ColVec<1, T>& innovation() const { return innov_; }

    /**
     * @brief Installs another design of the same order, in any scalar, such as one with another bandwidth.
     *
     * The estimate and the last input stay. The design's maps are over its own sample time, so from then on the
     * observer runs at that one. `Law<kRes, T>` has no `set_gains`, since its maps are constants of the type.
     *
     * @param result The design, from `design::eso`.
     * @return True when it is in force. False, with nothing changed, for a failed design, an entry that is not
     *         finite, and, on a `constexpr` design's `::Tunable`, for a nonzero where its design has an exact 0:
     *         a b₀ other than 0 where that design's is 0.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires(!Store::constant)
    [[nodiscard]] constexpr bool set_gains(const design::ESOResult<NX, U>& result) {
        const auto r = result.template as<T>();
        if (!r.success || !damp::finite_positive(r.Ts) || !admits(r)) {
            return false;
        }
        install(r);
        valid_ = true;
        return true;
    }

    /**
     * @brief Runs one tick: predicts with the input `u`, then corrects with the reading `y`.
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

    /** @brief Returns true when the observer was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the estimate, [ŷ, f̂] on a plant of order 1 and [ŷ, ẏ, f̂] on one of order 2. */
    [[nodiscard]] constexpr const ColVec<NX + 1, T>& state() const { return z_; }

    /** @brief Returns the estimate of the output, ŷ. */
    [[nodiscard]] constexpr T output() const { return z_[0]; }

    /** @brief Returns the estimate of the lumped disturbance, f̂. */
    [[nodiscard]] constexpr T disturbance() const { return z_[NX]; }

    /** @brief Returns the input that the next `predict()` uses: that of `back_calculate`, or of the last tick. */
    [[nodiscard]] constexpr T last_command() const { return u_prev_; }

    /** @brief Sets the estimate, the innovation, and the last input to 0, and forgets the last status. */
    constexpr void reset() { reset(ColVec<NX + 1, T>{}); }

    /**
     * @brief Restarts the observer from the estimate `z0`, with the innovation and the last input at 0.
     *
     * A start from the first reading, [y₀, 0, 0], avoids the transient of a start from 0.
     */
    constexpr void reset(const ColVec<NX + 1, T>& z0) {
        z_ = z0;
        innov_ = ColVec<1, T>{};
        u_prev_ = T{0};
        last_status_ = UpdateStatus::ok;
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
    using tunable = ESO<NX, T, ESOStore<Res, T, false>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = ESO<NX, T, ESOStore<Res, T, true>>; ///< On the design's nonzeros, as constants of the type
};

} // namespace detail

} // namespace damp
