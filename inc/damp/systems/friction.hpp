// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file friction.hpp
 * @brief Friction: the static Stribeck curve and the LuGre dynamic model.
 *
 * Unit-agnostic: force and speed (N, m/s) for a linear axis, torque and speed (N·m,
 * rad/s or turns/s) for a rotary one; keep the parameters in the same units.
 *
 * - stribeck_force: the steady sliding friction as a function of speed. A static map, so
 *   it jumps by 2·Fc through zero speed; an optional smoothing band (smooth_sign) removes
 *   the jump when it is used as feedforward.
 * - LuGre: friction with one internal state, the average bristle deflection z. Before
 *   breakaway the contact behaves as a stiff spring (presliding, a few µm), at steady
 *   sliding it is exactly the Stribeck curve, and the force is continuous through zero
 *   speed with no smoothing. The same object serves as a plant model (simulation) and as
 *   a compensator (run it on the reference speed and add its force as feedforward). It is also a
 *   Dynamics model ż = f(z, v), for design::linearize, the EKF and the simulators.
 *
 * design::fit_friction (estimation/friction_identification.hpp) finds the static part of the parameters from measurements.
 *
 * @see "A New Model for Control of Systems with Friction" (Canudas de Wit, Olsson, Åström,
 *      Lischinsky, 1995), IEEE TAC 40(3), doi:10.1109/9.376053
 * @see "Friction Models and Friction Compensation" (Olsson, Åström, Canudas de Wit,
 *      Gäfvert, Lischinsky, 1998), Eur. J. Control 4(3), §3.6 (velocity-dependent σ₁ for passivity)
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

/**
 * @brief Friction parameters shared by stribeck_force and LuGre.
 * @tparam T Scalar type.
 */
template<typename T = double>
struct FrictionParams {
    T Fc{T{0}};     ///< Coulomb level (sliding friction at speed)
    T Fs{T{0}};     ///< static level (breakaway), ≥ Fc
    T vs{T{1}};     ///< Stribeck speed: how fast the level falls from Fs to Fc
    T Fv{T{0}};     ///< viscous coefficient (σ₂): force per unit speed
    T sigma0{T{0}}; ///< bristle stiffness: presliding force per unit displacement
    T sigma1{T{0}}; ///< bristle damping
    T vd{T{0}};     ///< speed over which σ₁ fades for passivity (σ₁·e^{−(v/vd)²}); ≤ 0 keeps σ₁ constant

    /**
     * @brief True for parameters a contact can have: finite, none negative, vs above 0, the
     *        breakaway level no lower than the sliding one, and a sliding level above 0 where
     *        there is a breakaway level
     */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_non_negative(Fc) && damp::isfinite(Fs) && Fs >= Fc && (Fc > T{0} || !(Fs > T{0}))
            && damp::finite_positive(vs) && damp::finite_non_negative(Fv) && damp::finite_non_negative(sigma0)
            && damp::finite_non_negative(sigma1) && damp::isfinite(vd);
    }

    /** @brief The same parameters in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr FrictionParams<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief e^{−r²}, the fall of the Stribeck level and of the bristle damping at @p r times their speed
 *
 * Past r² = 50 it stays at e⁻⁵⁰, below any ulp of 1, so an r² past the scalar's range is no case of its own.
 */
template<typename T>
[[nodiscard]] constexpr T stribeck_shape(T r) {
    return damp::exp(-damp::min(r * r, T{50}));
}

} // namespace detail

/** @brief Stribeck level g(v) = Fc + (Fs − Fc)·e^{−(v/vs)²}: the sliding friction magnitude at speed @p v. */
template<typename T>
[[nodiscard]] constexpr T stribeck_level(const FrictionParams<T>& p, T v) {
    if (!damp::finite_positive(p.vs)) {
        return p.Fc;
    }
    return p.Fc + ((p.Fs - p.Fc) * detail::stribeck_shape(v / p.vs));
}

/**
 * @brief Steady sliding friction at speed @p v: g(v)·sign(v) + Fv·v.
 *
 * With @p v_smooth > 0 the sign is smooth_sign(v, v_smooth): exact outside ±v_smooth, C²
 * through zero. Use the smoothing only when the curve itself drives an actuator; LuGre
 * needs none.
 */
template<typename T>
[[nodiscard]] constexpr T stribeck_force(const FrictionParams<T>& p, T v, T v_smooth = T{0}) {
    return (stribeck_level(p, v) * damp::smooth_sign(v, v_smooth)) + (p.Fv * v);
}

/**
 * @brief LuGre dynamic friction model.
 *
 * @f[
 *   \dot z = v - \frac{\sigma_0 |v|}{g(v)} z, \qquad
 *   F = \sigma_0 z + \sigma_1(v)\,\dot z + F_v v, \qquad
 *   \sigma_1(v) = \sigma_1 e^{-(v/v_d)^2}.
 * @f]
 * For a speed held over the step, @f$ \dot z @f$ is linear in @f$ z @f$, so the update is
 * the exact exponential: stable at any dt however stiff σ₀ is (an explicit Euler step of
 * a 10⁶ N/m bristle at 1 ms would ring or diverge). It is written as
 * @f$ z \leftarrow z + (z_{ss} - z)(1 - e^{-a\,dt}) @f$, with
 * @f$ z_{ss} = \operatorname{sign}(v)\,g(v)/\sigma_0 @f$ and the factor formed without
 * cancellation, so the per-step increment at creep speeds (a·dt near eps) keeps its digits in
 * float.
 *
 * The velocity-dependent σ₁ (@ref FrictionParams::vd) keeps the model passive, which
 * matters when it sits in a feedback loop; vd ≤ 0 is the original constant-σ₁ model.
 *
 * A call with a state and an input, `friction(z, v)`, is the model itself, ż of the first equation,
 * and `friction.force(z, v)` its output F: the Dynamics and the Measurement that design::linearize,
 * an ExtendedKalmanFilter or a simulation take, alone or inside the model of an axis. They read and
 * change nothing of the runtime's own state. The bristles relax at @f$ \sigma_0|v|/g @f$, so an
 * explicit integrator needs a step well below @f$ g/(\sigma_0|v|) @f$, which step(v, dt) does not.
 *
 * @code
 * const LuGre friction{FrictionParams{.Fc = 0.5, .Fs = 0.7, .vs = 0.005, .sigma0 = 1e5, .sigma1 = 300.0}};
 * // a mass on the contact: x = [v, z], u = [push]
 * const auto axis = [friction](const ColVec<2>& x, const ColVec<1>& u) {
 *     return ColVec{(u[0] - friction.force(x[1], x[0])) / kMass, friction(ColVec{x[1]}, ColVec{x[0]})[0]};
 * };
 * @endcode
 *
 * Parameters that are not valid() do not compile where the model is constant-evaluated; at run
 * time the model is not valid() and its force is 0. A speed that is not finite is refused: the
 * force and the bristles stay as they were.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
class LuGre {
public:
    /** @brief No friction: every parameter 0. */
    constexpr LuGre() = default;

    /** @brief From its parameters, at rest with the bristles relaxed. */
    constexpr explicit LuGre(const FrictionParams<T>& params)
        : p_(params),
          per_vs_(reciprocal(params.vs)),
          per_sigma0_(reciprocal(params.sigma0)),
          per_vd_(reciprocal(params.vd)),
          valid_(detail::design_runs(params.valid(), params.valid() ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter)) {}

    /** @brief True when the parameters are ones a contact can have (FrictionParams::valid). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Advance by @p dt at speed @p v; returns the friction force (it opposes motion)
     * @param v  Relative sliding speed; one that is not finite returns the current force without advancing
     * @param dt Step [s]; one that is not finite and positive returns the current force without advancing
     */
    constexpr T step(T v, T dt) {
        if (!valid_ || !damp::finite_positive(dt) || !damp::isfinite(v)) {
            return force_;
        }
        if (!bristles()) {
            force_ = p_.Fv * v; // only the viscous part
            return force_;
        }
        const T g = level(v);
        const T a = p_.sigma0 * damp::abs(v) / g; // [1/s] bristle relaxation rate at this speed
        const T z_ss = static_cast<T>(sgn(v)) * g * per_sigma0_;
        const T x = damp::min(a * dt, T{50}); // e⁻⁵⁰ is below any ulp of 1: settled
        const T z = z_ + ((z_ss - z_) * (x * detail::one_minus_exp_neg_over_x(x)));
        // Settled, z is z_ss and ż is 0 as they are: a may be past T's range, and ∞·0 is NaN.
        const bool settled = x >= T{50};
        z_ = settled ? z_ss : z;
        const T zdot = settled ? T{0} : a * (z_ss - z); // ż = v − a z = a (z_ss − z)
        force_ = (p_.sigma0 * z_) + (damping(v) * zdot) + (p_.Fv * v);
        return force_;
    }

    /**
     * @brief The model as a Dynamics, ż = f(z, v): the bristles' rate at deflection @p z and sliding speed @p v, 0 without bristles
     *
     * It neither reads nor changes the runtime's own state.
     */
    [[nodiscard]] constexpr ColVec<1, T> operator()(const ColVec<1, T>& z, const ColVec<1, T>& v) const {
        return ColVec<1, T>{bristle_rate(z[0], v[0])};
    }

    /** @brief The model's output F = h(z, v): the friction force at deflection @p z and sliding speed @p v, whatever the runtime's own state is. */
    [[nodiscard]] constexpr T force(T z, T v) const {
        return valid_ ? (p_.sigma0 * z) + (damping(v) * bristle_rate(z, v)) + (p_.Fv * v) : T{0};
    }

    /** @brief Force from the last step. */
    [[nodiscard]] constexpr T force() const { return force_; }
    /** @brief Bristle deflection z. */
    [[nodiscard]] constexpr T deflection() const { return z_; }
    /** @brief The parameters it runs. */
    [[nodiscard]] constexpr const FrictionParams<T>& params() const { return p_; }

    /** @brief Restart with bristle deflection @p z0 (0: relaxed); false with nothing changed for one that is not finite. */
    constexpr bool reset(T z0 = T{0}) {
        if (!damp::isfinite(z0)) {
            return false;
        }
        z_ = z0;
        force_ = valid_ ? (p_.sigma0 * z0) : T{0};
        return true;
    }

private:
    /** @brief 1/x; 0 for an x that is not positive, and finite for one whose reciprocal would not be. */
    [[nodiscard]] static constexpr T reciprocal(T x) {
        return (x > T{0}) ? T{1} / damp::max(x, damp::numeric_limits<T>::min()) : T{0};
    }

    /** @brief The contact has bristles: a stiffness and a sliding level. */
    [[nodiscard]] constexpr bool bristles() const { return valid_ && p_.sigma0 > T{0} && p_.Fc > T{0}; }

    /** @brief g(v), as stribeck_level. */
    [[nodiscard]] constexpr T level(T v) const { return p_.Fc + ((p_.Fs - p_.Fc) * detail::stribeck_shape(v * per_vs_)); }

    /** @brief σ₁ at speed @p v: constant without a vd, whose reciprocal is then 0. */
    [[nodiscard]] constexpr T damping(T v) const { return p_.sigma1 * detail::stribeck_shape(v * per_vd_); }

    /** @brief ż = v − σ₀|v|/g(v)·z; 0 without bristles. */
    [[nodiscard]] constexpr T bristle_rate(T z, T v) const {
        return bristles() ? v - ((p_.sigma0 * damp::abs(v) / level(v)) * z) : T{0};
    }

    FrictionParams<T> p_{};
    T                 per_vs_{T{1}}; ///< 1/vs
    T                 per_sigma0_{}; ///< 1/σ₀, 0 without bristles
    T                 per_vd_{};     ///< 1/vd, 0 for a constant σ₁
    T                 z_{};          ///< Bristle deflection
    T                 force_{};      ///< Friction force from the last step
    bool              valid_{true};  ///< The parameters are valid()
};

static_assert(Dynamics<LuGre<double>, 1, 1, double>);

namespace design::detail {

using ::damp::detail::stribeck_shape;

} // namespace design::detail

} // namespace damp
