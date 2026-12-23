// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file friction.hpp
 * @brief Models friction: the static Stribeck curve and the dynamic LuGre model.
 *
 * Unit-agnostic: force and speed (N, m/s) for a linear axis, torque and speed (N·m,
 * rad/s, or turns/s) for a rotary one; keep the parameters in the same units.
 *
 * - stribeck_force: the steady sliding friction as a function of speed. A static map, so
 *   it jumps by 2·Fc through zero speed; an optional smoothing band (smooth_sign) removes
 *   the jump when it is used as feedforward.
 * - LuGre: friction with one internal state, the average bristle deflection z. Before
 *   breakaway the contact behaves as a stiff spring (presliding, a few µm), at steady
 *   sliding it is exactly the Stribeck curve, and the force is continuous through zero
 *   speed with no smoothing. The same object serves as a plant model (simulation) and as
 *   a compensator (run it on the reference speed and add its force as feedforward). It is also a
 *   Dynamics model ż = f(z, v), for design::linearize, the EKF, and the simulators.
 *
 * design::fit_friction (identification/friction.hpp) finds the static part of the parameters from measurements.
 *
 * @see "A New Model for Control of Systems with Friction" (Canudas de Wit, Olsson, Åström,
 *      Lischinsky, 1995), IEEE TAC 40(3), doi:10.1109/9.376053
 * @see "Friction Models and Friction Compensation" (Olsson, Åström, Canudas de Wit,
 *      Gäfvert, Lischinsky, 1998), Eur. J. Control 4(3), §3.6 (velocity-dependent σ₁ for passivity)
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/systems/model_concepts.hpp"

namespace damp {

/**
 * @brief Sets the parameters of a friction model, shared by stribeck_force and LuGre.
 *
 * Use one set of units throughout: force and speed (N, m/s) for a linear axis, torque and speed (N·m and
 * rad/s or turns/s) for a rotary one. `design::fit_friction` finds the first four from measurements.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct FrictionParams {
    T Fc{T{0}};     ///< Coulomb level: the sliding friction away from zero speed, ≥ 0 (default 0)
    T Fs{T{0}};     ///< Breakaway level: the friction at which sliding starts, ≥ Fc (default 0)
    T vs{T{1}};     ///< Stribeck speed: the speed over which the level falls from Fs to Fc, > 0 (default 1)
    T Fv{T{0}};     ///< Viscous coefficient σ₂: force per unit of speed, ≥ 0 (default 0)
    T sigma0{T{0}}; ///< Bristle stiffness σ₀: presliding force per unit of displacement, ≥ 0 (default 0)
    T sigma1{T{0}}; ///< Bristle damping σ₁: force per unit of the bristles' speed, ≥ 0 (default 0)
    T vd{T{0}};     ///< Speed over which σ₁ fades, as σ₁·e^{−(v/vd)²}, which keeps the model passive; ≤ 0 (default 0) keeps σ₁ constant

    /**
     * @brief Returns true for parameters a contact can have: finite, none negative, vs above 0, the
     *        breakaway level no lower than the sliding one, and a sliding level above 0 where there
     *        is a breakaway level.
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

/** @brief Returns the Stribeck level g(v) = Fc + (Fs − Fc)·exp(−(v/vs)²), the sliding friction's magnitude at speed @p v. */
template<typename T>
[[nodiscard]] constexpr T stribeck_level(const FrictionParams<T>& p, T v) {
    if (!damp::finite_positive(p.vs)) {
        return p.Fc;
    }
    return p.Fc + ((p.Fs - p.Fc) * detail::stribeck_shape(v / p.vs));
}

/**
 * @brief Returns the steady sliding friction at speed @p v: g(v)·sign(v) + Fv·v.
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
 * @brief Runs a dynamic friction model, with presliding and breakaway as well as steady sliding.
 *
 * Its one state is the average deflection z of the contact's bristles. Before breakaway the contact acts
 * as a stiff spring. At a steady speed the friction is the Stribeck curve, `stribeck_force`. The force is
 * continuous through zero speed, with no smoothing. Its parameters are a `FrictionParams`, whose first
 * four `design::fit_friction` finds from steady speeds. Call `step(v, dt)` once per tick with the sliding
 * speed: it returns the friction force, which opposes the motion. Use it as a plant model in a
 * simulation, or run it on the reference speed and add its force to the command as feedforward.
 *
 * @code
 * constexpr float kTs = 1e-3f;
 * static constinit LuGre friction{FrictionParams{.Fc = 0.5f, .Fs = 0.7f, .vs = 0.005f, .sigma0 = 1e5f, .sigma1 = 300.0f}};
 * // each tick, as feedforward: u += friction.step(v_ref, kTs);
 * @endcode
 *
 * A call with a state and an input, `friction(z, v)`, is the model itself, @f$\dot z@f$, and
 * `friction.force(z, v)` is its output F. They are the `Dynamics` and the `Measurement` that
 * `design::linearize`, an `ExtendedKalmanFilter`, or a simulation take, alone or inside the model of an
 * axis. They do not read or change the state `step()` runs on. The bristles relax at the rate
 * @f$\sigma_0 |v| / g(v)@f$, so an explicit integrator needs a step well below its inverse. `step()` does
 * not.
 *
 * @code
 * constexpr double kMass = 2.0; // [kg]
 * const LuGre friction{FrictionParams{.Fc = 0.5, .Fs = 0.7, .vs = 0.005, .sigma0 = 1e5, .sigma1 = 300.0}};
 * // a mass on the contact: x = [v, z], u = [push]
 * const auto axis = [friction](const ColVec<2>& x, const ColVec<1>& u) {
 *     return ColVec{(u[0] - friction.force(x[1], x[0])) / kMass, friction(ColVec{x[1]}, ColVec{x[0]})[0]};
 * };
 * @endcode
 *
 * Parameters that are not valid() do not compile where the model is constant-evaluated. At run time the
 * model is then not valid() and its force is 0. With σ₀ = 0 or Fc = 0 there are no bristles, and `step()`
 * returns @f$F_v v@f$ alone.
 *
 * @tparam T Scalar type (float for embedded deployment)
 *
 * @par Algorithm
 * With the sliding level @f$g(v) = F_c + (F_s - F_c)\,e^{-(v/v_s)^2}@f$ (`stribeck_level`), the model is
 * @f[
 *   \dot z = v - \frac{\sigma_0 |v|}{g(v)}\, z, \qquad
 *   F = \sigma_0 z + \sigma_1(v)\,\dot z + F_v v, \qquad
 *   \sigma_1(v) = \sigma_1 e^{-(v/v_d)^2}.
 * @f]
 * The fading @f$\sigma_1(v)@f$ keeps the model passive, which matters inside a feedback loop.
 * `vd` at 0 or below is the original model, with a constant @f$\sigma_1@f$.
 *
 * At a speed held over the step, @f$\dot z@f$ is linear in @f$z@f$, and `step()` takes the exact
 * exponential @f$z \leftarrow z + (z_{ss} - z)(1 - e^{-a\,dt})@f$, with
 * @f$a = \sigma_0 |v| / g(v)@f$ and @f$z_{ss} = \operatorname{sign}(v)\, g(v)/\sigma_0@f$. It is stable at
 * any dt, however stiff the bristles are.
 *
 * @see "A New Model for Control of Systems with Friction" (Canudas de Wit, Olsson, Åström,
 *      Lischinsky, 1995), IEEE TAC 40(3), https://doi.org/10.1109/9.376053
 * @see "Friction Models and Friction Compensation" (Olsson, Åström, Canudas de Wit,
 *      Gäfvert, Lischinsky, 1998), Eur. J. Control 4(3), §3.6: the velocity-dependent σ₁
 */
template<typename T = float>
class LuGre {
public:
    /** @brief Constructs a model without friction: its force is 0. */
    constexpr LuGre() = default;

    /** @brief From its parameters, at rest with the bristles relaxed. Parameters that are not valid() do not compile when constant-evaluated. */
    constexpr explicit LuGre(const FrictionParams<T>& params)
        : p_(params),
          per_vs_(reciprocal(params.vs)),
          per_sigma0_(reciprocal(params.sigma0)),
          per_vd_(reciprocal(params.vd)),
          valid_(detail::design_runs(params.valid(), params.valid() ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter)) {}

    /** @brief True when the parameters are ones a contact can have (FrictionParams::valid). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Advances the model over @p dt at the speed @p v, and returns the friction force, which opposes the motion.
     * @param v  Sliding speed; one that is not finite returns the current force without advancing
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
        // The factor 1 − e^{−a·dt} is formed without cancellation, so the increment at creep speeds
        // (a·dt near eps) keeps its digits in float.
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
     * @brief Evaluates the model as a Dynamics, ż = f(z, v): the bristles' rate at the deflection
     *        @p z and the sliding speed @p v.
     *
     * It neither reads nor changes the state step() runs on. It is 0 without bristles.
     */
    constexpr ColVec<1, T> operator()(const ColVec<1, T>& z, const ColVec<1, T>& v) const {
        return ColVec<1, T>{bristle_rate(z[0], v[0])};
    }

    /**
     * @brief Returns the model's output F = h(z, v): the friction force at the deflection @p z and
     *        the sliding speed @p v, whatever state step() runs on.
     */
    [[nodiscard]] constexpr T force(T z, T v) const {
        return valid_ ? (p_.sigma0 * z) + (damping(v) * bristle_rate(z, v)) + (p_.Fv * v) : T{0};
    }

    /** @brief The friction force the last step() returned. */
    [[nodiscard]] constexpr T force() const { return force_; }
    /** @brief The bristles' deflection z [units of v times s]. */
    [[nodiscard]] constexpr T deflection() const { return z_; }
    /** @brief The parameters it runs. */
    [[nodiscard]] constexpr const FrictionParams<T>& params() const { return p_; }

    /**
     * @brief Restarts from a deflection of the bristles, 0 (relaxed) when left out.
     * @param z0 Deflection to start from
     * @return False, nothing changed, for one that is not finite
     */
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
