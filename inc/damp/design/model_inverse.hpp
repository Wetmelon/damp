// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file model_inverse.hpp
 * @brief Feedforward from the model's inverse: design::state_feedforward → StateFeedforward (u* from a
 *        state reference) and design::output_inverse → OutputInverse (x* and u* from an output reference)
 *
 * Both run on a discrete model x⁺ = A·x + B·u. StateFeedforward takes a state reference and returns
 * the input that moves the model along it, u*ₖ = B⁺(x*ₖ₊₁ − A·x*ₖ). OutputInverse takes the
 * controlled outputs' reference y* over a fixed preview and returns the state and input of the
 * model's trajectory through it: the reference point (x*, u*) that the LQ laws and MPC take.
 *
 * Both designs take the shape of every design: a discrete model, `fn(sys, opts...)`, or a
 * continuous plant sampled at Ts (ZOH), `fn(plant, Ts, opts...)`, then their options. An
 * InputDelay<N>{θ} on the sampled form designs on the plant whose input arrives θ late, its N
 * delay states per input after the plant's, as design::state_feedback does: the inverse then
 * commands an input the delay will deliver, and its x* carries the inputs still on their way.
 *
 * The plant is a StateSpace or a linearization, which carries its operating point (an
 * OperatingPoint option names one for a StateSpace). About a point the maps are the deviation
 * model's and x*, u*, and y* are absolute, as a regulator about the same point takes x_ref and u_ref
 * (beside y_ref a law takes them as a difference from its target): each result holds the point, and
 * the runtime takes it off what it reads, runs the maps on the deviations, and adds it to what it
 * returns.
 *
 * @code
 * inline constexpr double kTs = 0.01;
 * inline constexpr auto kInverse = design::output_inverse<14>(plant, kTs, design::TrackedOutputs{{0, 1}});
 * static_assert(kInverse.success);
 *
 * Law<kInverse, float> reference;      // OutputInverse
 * const auto p = reference.step(preview); // preview[j] = y* j samples ahead, preview[0] = now
 * const auto u = law.control({}, p.x, p.u);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/tick_forms.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp" // IWYU pragma: export
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace detail {

/** @brief Which of the model inverses' optional members an Off stands in for (Off, maybe). */
enum class InverseSlot : uint8_t {
    inverse_offset,  ///< A model inverse's offset about an operating point (an inverse about no point): StateFeedforward's u*, OutputInverse's x*
    inverse_tracked, ///< OutputInverseResult::tracked_outputs (an inverse about no point)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::InverseSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

namespace detail {

/**
 * @brief The plant behind a model inverse about an operating point: what places the plant's point
 *        on the inverse's model (set_operating_point), the last parameter of
 *        design::StateFeedforwardResult and design::OutputInverseResult about a point (`false`
 *        about none)
 */
struct InversePlant {
    size_t states{0};       ///< The plant's states
    size_t inputs{0};       ///< The plant's inputs
    size_t input_delays{0}; ///< Input delay states per input
    size_t outputs{0};      ///< The plant's outputs

    /** @brief Whether two points are of the same plant. */
    [[nodiscard]] friend constexpr bool operator==(const InversePlant&, const InversePlant&) = default;
};

/** @brief Whether @p About, the point parameter of a model inverse's design or store, names a plant: an InversePlant about a point, `false` about none. */
template<auto About>
inline constexpr bool inverse_about_point = damp::is_same_v<damp::remove_cvref_t<decltype(About)>, InversePlant>;

/** @brief Whether the point parameters @p A and @p B agree: both about no point, or about a point of the same plant. */
template<auto A, auto B>
[[nodiscard]] consteval bool same_inverse_about() {
    if constexpr (inverse_about_point<A> && inverse_about_point<B>) {
        return A == B;
    } else {
        return !inverse_about_point<A> && !inverse_about_point<B>;
    }
}

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::inverse_about_point;
using ::damp::detail::InversePlant;

} // namespace detail

// ---- State reference → input ------------------------------------------------------------

/**
 * @struct StateFeedforwardResult
 * @brief Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that
 *        give the input u* from a state reference.
 *
 * The input is
 * @f$ u^\star_k = B^+ (x^\star_{k+1} - x^\star_k) - B^+ (A - I)\, x^\star_k @f$. The two maps give
 * @f$ B^+ (x^\star_{k+1} - A x^\star_k) @f$ without forming @f$ A x^\star_k @f$: a state reference
 * in metres at 0.1 m steps by micrometres per sample, and @f$ x^\star_{k+1} - x^\star_k @f$ keeps
 * those digits where @f$ x^\star_{k+1} - A x^\star_k @f$ would cancel them.
 *
 * About an operating point (a linearization as the plant, or an OperatingPoint option) the maps are
 * the deviation model's and x* and u* are absolute: @c operating_point holds the point on the
 * model, and the runtime forms
 * @f$ u^\star_k = u_{op} + B^+ (x^\star_{k+1} - x^\star_k) - B^+ (A - I)\, (x^\star_k - x_{op}) @f$,
 * @f$ u_{op} @f$ plus the deviation's input. The reference less the point is formed before
 * B⁺(A − I) multiplies it: B⁺(A − I)·x* and B⁺(A − I)·x_op taken apart each round at x_op's size,
 * and their difference keeps that rounding.
 *
 * @tparam OP The plant the feedforward's operating point is of (a detail::InversePlant, which places
 *            a point on its model at run time), or `false`: about none
 */
template<size_t NX, size_t NU, typename T = double, auto OP = false>
struct [[nodiscard]] StateFeedforwardResult {
    static constexpr bool kPoint = detail::inverse_about_point<OP>; ///< The feedforward runs about an operating point
    static constexpr auto kAbout = OP;                              ///< The point parameter itself
    using Point = detail::maybe<kPoint, OperatingPoint<NX, NU, 0, T>, detail::InverseSlot::inverse_offset>;

    Matrix<NU, NX, T> B_pinv{};                            ///< B⁺ = (BᵀB)⁻¹Bᵀ (NU × NX): feedforward input per unit step of the state reference, from one sample to the next
    Matrix<NU, NX, T> drift{};                             ///< B⁺(A − I) (NU × NX): the input per unit state reference that the model's own motion (A − I)·x* supplies
    bool              success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus      status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /**
     * @brief The operating point on the feedforward's model, present only about a point: x_op, each
     *        delay state at u_op, and u_op (no y: it reads none), so x* and u* are absolute.
     */
    [[no_unique_address]] Point operating_point{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same feedforward in the scalar @p U. */
    template<typename U>
    constexpr StateFeedforwardResult<NX, NU, U, OP> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The options design::state_feedforward takes: an InputDelay, on its sampled form, and an OperatingPoint. */
using state_feedforward_options = option_set<kind::InputDelay, kind::OperatingPoint>;

/**
 * @brief The options design::output_inverse takes: the controlled outputs, a TrackedOutputs (left
 *        out: every output), an InputDelay on its sampled form, and an OperatingPoint.
 */
using output_inverse_options = option_set<kind::TrackedOutputs, kind::InputDelay, kind::OperatingPoint>;

/**
 * @brief True when the columns of @p M can be inverted with digits to spare: κ = σ_max/σ_min at most
 *        1/√ε (2900 in float, 6.7·10⁷ in double), each column scaled to unit length first
 *
 * An inverse amplifies the relative rounding of what it multiplies by κ, so at 1/√ε half the
 * digits of u* are noise; past it, two inputs act so nearly alike that u* is mostly their
 * difference. The scaling takes the inputs' units out: a torque in mN·m beside a force in kN is
 * not ill-conditioned for that.
 *
 * The singular values do not depend on the order of the inputs, and the diagonal of an unpivoted
 * QR does. For `B = [b₀, b₀ + 10⁻⁴·b₂, b₂]` with `σ₃/σ₁ = 10⁻¹⁷`, every `|R(j, j)|` clears its
 * threshold and `B⁺` has entries of `2·10¹⁶`. With the same columns ordered as
 * `[b₀, b₂, b₀ + 10⁻⁴·b₂]`, the last one shows the rank loss.
 */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool well_conditioned_columns(const Matrix<R, C, T>& M) {
    Matrix<R, C, T> unit{};
    for (size_t c = 0; c < C; ++c) {
        const T norm = mat::detail::scaled_norm2<T>(R, [&](size_t i) { return damp::abs(M(i, c)); });
        for (size_t i = 0; i < R && norm > T{0}; ++i) {
            unit(i, c) = M(i, c) / norm;
        }
    }
    return mat::rank(unit, damp::sqrt(eps<T>())) == C;
}

/**
 * @brief state_feedforward on the discrete model @p model (the plant's states, then any delay
 *        states): B⁺ = R⁻¹Qᵀ from the QR of B, and B⁺(A − I)
 * @return refused with DesignStatus::singular when B loses rank or nearly does (well_conditioned_columns)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr StateFeedforwardResult<NX, NU, T> feedforward_on(const StateSpace<NX, NU, NY, T, NW, NV>& model) {
    using Result = StateFeedforwardResult<NX, NU, T>;
    if (!well_conditioned_columns(model.B)) {
        return refused<Result>(DesignStatus::singular); // an input does nothing, or almost nothing, the others cannot
    }
    const auto qr = mat::qr_decompose(model.B);
    const auto B_pinv = mat::solve(qr.R.upper_triangle(), Matrix<NU, NX, T>(qr.Q.transpose()));
    if (!B_pinv) {
        return refused<Result>(DesignStatus::singular);
    }
    Result out{};
    out.B_pinv = B_pinv.value();
    out.drift = out.B_pinv * (model.A - Matrix<NX, NX, T>::identity());
    return set_status(out, DesignStatus::ok);
}

/**
 * @brief design::state_feedforward once its call compiles: the options checked, the model
 *        sampled_model builds (@p sys in its own domain, or sampled at @p Ts with @p delay), then
 *        the feedforward on it
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay, typename... Opts>
[[nodiscard]] constexpr auto feedforward_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Delay& delay, const Opts&... opts) {
    state_feedforward_options::check<Opts...>();
    constexpr size_t NXM = NX + delay_states<Delay, NU, NY>; // the model's states
    static_assert(NU <= NXM, "state_feedforward: more inputs than states cannot have a full-column-rank B.");
    constexpr bool kFits = check_delays<D, Opts...>();
    using Result = StateFeedforwardResult<NXM, NU, T>;
    (static_cast<void>(opts), ...);
    if constexpr (!kFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        return Result{}; // the message says why: nothing further
    } else {
        const auto m = sampled_model(sys, Ts, D, delay);
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status);
        }
        return feedforward_on(m.law);
    }
}

/**
 * @brief The feedforward @p res about the point @p plant carries or an OperatingPoint among @p opts
 *        gives (point_of): the point on its model (each delay state at u_op, filter_point), which
 *        its runtime works about, so x* and u* are absolute; refused with a linearization's status
 *        (model_status), and with invalid_parameter for a point that is not finite. Itself without
 *        a point.
 */
template<typename... Opts, PlantModel P, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr auto feedforward_about(const P& plant, const StateFeedforwardResult<NX, NU, T>& res, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    if constexpr (has_point<decltype(point)>) {
        using Given = damp::remove_cvref_t<decltype(point)>;
        using Out = StateFeedforwardResult<
            NX, NU, T, InversePlant{.states = Given::states, .inputs = NU, .input_delays = input_delay_states<decltype(delays_of(opts...))>, .outputs = Given::outputs}>;
        Out out{res.B_pinv, res.drift, res.success, res.status};
        out.operating_point.x = filter_point<NX, NU, input_delay_states<decltype(delays_of(opts...))>>(point).x;
        out.operating_point.u = point.u;
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<Out>(model);
        }
        return (out.success && !point_finite(point)) ? refused<Out>(DesignStatus::invalid_parameter) : out;
    } else if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<StateFeedforwardResult<NX, NU, T>>(model);
    } else {
        return res;
    }
}

} // namespace detail

/**
 * @brief Designs plant-inversion feedforward for a discrete model, computing the input that drives
 *        x⁺ = A·x + B·u along a state trajectory.
 *
 * Computes the feedforward input for a state reference by inverting the model. From the reference
 * now and one sample ahead, the input is the least-squares solution @f$ u^\star_k @f$ of
 * @f$ B u = x^\star_{k+1} - A x^\star_k @f$. Deploy it as a `StateFeedforward`
 * (`StateFeedforward ff{res}` or `Law<kRes, T>`), which runs two matrix–vector products per tick
 * and holds no state.
 *
 * This overload takes a discrete model. When @f$ x^\star_{k+1} - A x^\star_k @f$ lies in the
 * column space of `B` (a reference the model can follow), the input is exact. Otherwise it is the
 * input whose step comes nearest in the 2-norm of the state, in the model's units. A model with
 * more inputs than states does not compile, because its `B` cannot have full column rank.
 *
 * The plant is a `StateSpace` or a linearization, which carries its operating point. About a point,
 * the maps are the deviation model's while `x*` and `u*` are absolute: the runtime subtracts `x_op`
 * from `x*` and adds `u_op` to the input, so a reference held at `x_op` returns `u_op`. A failed
 * linearization is refused with its own status, and one whose point is not at rest with
 * `not_at_rest`.
 *
 * @code
 * // A cart: x = [position, speed], u = force [N], its mass 2 kg
 * constexpr double kTs = 0.01; // [s]
 * constexpr StateSpace cart{
 *     .A = Matrix{{0.0, 1.0}, {0.0, 0.0}},
 *     .B = Matrix{{0.0}, {0.5}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * static constexpr auto kFf = design::state_feedforward(cart, kTs);
 * static constexpr auto kLqr = design::state_feedback(cart, kTs, design::LQRCost{.Q = diag(100.0, 1.0), .R = 0.01});
 * static constinit Law<kFf, float> ff;
 * static constinit Law<kLqr, float> law;
 *
 * // Each tick, along a planned trajectory: the feedforward's u* is the regulator's u_ref
 * float cart_tick(const ColVec<2, float>& x_ref, const ColVec<2, float>& x_ref_next, const ColVec<2, float>& x) {
 *     return law.step(x_ref, ff.control(x_ref, x_ref_next), x);
 * }
 * @endcode
 *
 * @param sys Discrete model (`StateSpace` or a linearization carrying its operating point).
 * @param opts Trailing options, in any order, at most one of each kind (`OperatingPoint`).
 * @return A @ref StateFeedforwardResult containing the feedforward maps; deploy with `StateFeedforward ff{res}` or `Law<kRes, T>`.
 *
 * @par Options
 * - `OperatingPoint`: its `y` is not read. `x*` and `u*` are then absolute
 *   (`StateFeedforwardResult::operating_point`).
 *
 * @par Errors
 * - `invalid_sample_time`: the model is continuous (`Ts == 0`).
 * - `non_finite_model`: an entry of the model is not finite.
 * - `singular`: `B` does not have full column rank, or is too close to losing it (two inputs that
 *   act alike). The limit on its condition number, with columns scaled to unit length, is `1/√ε`:
 *   2900 in `float` and `6.7·10⁷` in `double`. Past it, more than half the digits of `u*` are
 *   rounding error.
 * - `invalid_parameter`: an entry of the operating point is not finite.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). The feedforward would hold `u_op` at `x_op`, where the model
 *   moves.
 * - `output_offset`: the plant is a linearization without an `OperatingPoint` whose output at the
 *   origin, `h(0, 0)`, is not 0. A law about no point would take that offset for a deviation.
 *
 * @par Algorithm
 * Computes `B⁺` from the Householder QR of `B` (`B = Q R`) as `R⁻¹ Qᵀ` by back substitution, with
 * no normal equations and no matrix inverse. Rank and condition are read from the singular values
 * of `B` with its columns scaled to unit length (`mat::rank`), which do not depend on the order of
 * the inputs, as the diagonal of an unpivoted QR would.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §5.3 (the full-rank least-squares problem)
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): feedforward from the inverse of the process model
 */
template<PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto state_feedforward(const P& sys, const Opts&... opts) {
    return detail::feedforward_about<Opts...>(
        sys, detail::feedforward_with<detail::Domain::plant>(detail::plant_of(sys), detail::plant_scalar_t<P>{0}, detail::NoDelay{}, opts...), opts...
    );
}

/**
 * @brief Designs plant-inversion feedforward for a continuous plant discretized by ZOH at Ts
 *        (matching `state_feedforward(discretize(plant, Ts))`).
 *
 * Discretizes the continuous plant with ZOH at `Ts`, then designs as `state_feedforward(sys)` does.
 * It returns the errors of that overload and the ones below.
 *
 * @param plant Continuous model (`StateSpace` or a linearization carrying its operating point).
 * @param Ts Sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind (`OperatingPoint`, `InputDelay`).
 * @return A @ref StateFeedforwardResult for the sampled model (state dimension NX + N·NU with InputDelay).
 *
 * @par Options
 * - `InputDelay`: the model's state becomes `[x; v(k−1); …; v(k−N)]`, the plant's state and then
 *   the inputs already sent. The reference `x*` therefore includes the inputs still on their way,
 *   and the feedforward moves that whole state along it. The `B` of this model has full column rank
 *   whatever the plant's `B` is, because each input loads its own delay state. About an operating
 *   point, the reference for each delay state at rest is `u_op`.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or `Ts` is not finite and positive.
 * - `invalid_parameter`: the `InputDelay` is outside `0 ≤ θ ≤ N·Ts`.
 * - `not_converged`: the sampled model overflows within one period.
 */
template<PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto state_feedforward(const P& plant, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Opts&... opts) {
    return detail::feedforward_about<Opts...>(
        plant, detail::feedforward_with<detail::Domain::sampled>(detail::plant_of(plant), Ts, detail::option<kind::InputDelay>(detail::NoDelay{}, opts...), opts...), opts...
    );
}

// ---- Output reference → state and input -------------------------------------------------

/**
 * @struct OutputInverseResult
 * @brief Holds the stable inverse of a discrete model over a preview of NP output samples.
 *
 * With d the preview steps stacked, @f$ d_l = y^\star_{k+l} - y^\star_k @f$ for l = 1 … NP − 1,
 * and s the state of the stable zero dynamics in the model's coordinates (zero at rest),
 * @f[
 *   x^\star_k = X_h y^\star_k + X_p d + s_k,\qquad
 *   u^\star_k = U_h y^\star_k + U_p d + U_s s_k,\qquad
 *   s_{k+1} = S s_k + S_p d .
 * @f]
 * At rest d = 0 and s = 0, so x* = X_h·y* is the steady state a law's target holds at y_ref = y*.
 *
 * About an operating point (a linearization as the plant, or an OperatingPoint option) the maps are
 * the deviation model's and y*, x*, and u* are absolute: @c operating_point holds the point on the
 * model, and the runtime runs the maps on @f$ y^\star_k - y_{op} @f$, formed first, and adds
 * @f$ x_{op} @f$ and @f$ u_{op} @f$ to what they give. X_h·y* and X_h·y_op taken apart each round
 * at the point's size, and their difference keeps that rounding.
 *
 * @tparam NX States of the model
 * @tparam NU Inputs, and as many controlled outputs
 * @tparam NP Preview samples: the reference now and NP − 1 samples ahead
 * @tparam OP The plant the inverse's operating point is of (a detail::InversePlant, which places a
 *            point on its model at run time), or `false`: about none
 */
template<size_t NX, size_t NU, size_t NP, typename T = double, auto OP = false>
struct [[nodiscard]] OutputInverseResult {
    static_assert(NP >= 2, "output_inverse: the preview holds the reference now and at least one sample ahead.");
    static constexpr size_t ND = NU * (NP - 1);                       ///< Preview steps, the reference l samples ahead less the reference now, l = 1 … NP − 1, stacked
    static constexpr bool   kPoint = detail::inverse_about_point<OP>; ///< The inverse runs about an operating point
    static constexpr auto   kAbout = OP;                              ///< The point parameter itself
    using Point = detail::maybe<kPoint, OperatingPoint<NX, NU, NU, T>, detail::InverseSlot::inverse_offset>;
    using Tracked = detail::maybe<kPoint, damp::array<size_t, NU>, detail::InverseSlot::inverse_tracked>;

    Matrix<NX, NU, T>       x_hold{};          ///< X_h: the steady state x* per unit reference now, which holds the outputs there
    Matrix<NU, NU, T>       u_hold{};          ///< U_h: the steady-state input u* per unit reference now, which holds X_h
    Matrix<NX, ND, T>       x_preview{};       ///< X_p: the state x* per unit preview step
    Matrix<NU, ND, T>       u_preview{};       ///< U_p: the input u* per unit preview step
    Matrix<NX, NX, T>       zero_dynamics{};   ///< S: the transition matrix of the stable zero dynamics, in the model's coordinates
    Matrix<NX, ND, T>       zero_preview{};    ///< S_p: the zero dynamics' input per unit preview step
    Matrix<NU, NX, T>       u_zero{};          ///< U_s: the input u* per unit zero-dynamics state (x* takes that state as it is)
    damp::array<size_t, NU> relative_degree{}; ///< Relative degree rᵢ: samples from an input to controlled output i
    size_t                  unstable_zeros{0}; ///< Number of zeros outside the unit circle, solved over the preview

    /**
     * @brief Largest error of an output of C·x* + D·u* when a unit step in the reference enters at the
     *        end of the preview: 0 without unstable zeros, above 1 an error larger than the step.
     */
    T output_miss{0};

    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /**
     * @brief The operating point on the inverse's model, present only about a point: x_op, each delay
     *        state at u_op, u_op, and y_op on the controlled outputs, so y*, x*, and u* are absolute.
     */
    [[no_unique_address]] Point operating_point{};

    /**
     * @brief The controlled outputs' indices among the plant's, in order, present only about a point:
     *        where set_operating_point reads y_op in a plant's point.
     */
    [[no_unique_address]] Tracked tracked_outputs{};

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same inverse in the scalar @p U. */
    template<typename U>
    constexpr OutputInverseResult<NX, NU, NP, U, OP> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief |M| entry by entry: the size of each term a product of absolute values bounds. */
template<size_t R, size_t C, typename T>
constexpr Matrix<R, C, T> entrywise_abs(const Matrix<R, C, T>& M) {
    Matrix<R, C, T> out{};
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            out(i, j) = damp::abs(M(i, j));
        }
    }
    return out;
}

/** @brief A·M summed over the inner indices [@p j0, @p j1) only, for an M whose other rows are zero. */
template<size_t R, size_t K, size_t C, typename T>
constexpr Matrix<R, C, T> partial_product(const Matrix<R, K, T>& A, const Matrix<K, C, T>& M, size_t j0, size_t j1) {
    Matrix<R, C, T> out{};
    for (size_t i = 0; i < R; ++i) {
        for (size_t c = 0; c < C; ++c) {
            T sum = T{0};
            for (size_t j = j0; j < j1; ++j) {
                sum += A(i, j) * M(j, c);
            }
            out(i, c) = sum;
        }
    }
    return out;
}

/** @brief The relative degree of each controlled output and the decoupling matrix: output i at sample k + rᵢ is C*ᵢ·xₖ + D*ᵢ·uₖ. */
template<size_t NX, size_t NU, typename T>
struct Decoupling {
    damp::array<size_t, NU> r{};                            ///< rᵢ per controlled output
    Matrix<NU, NU, T>       D{};                            ///< D*: row i is Cᵢ·A^(rᵢ−1)·B (Dᵢ when rᵢ = 0)
    Matrix<NU, NX, T>       C{};                            ///< C*: row i is Cᵢ·A^rᵢ
    DesignStatus            status{DesignStatus::singular}; ///< ok, or singular
};

/**
 * @brief Whether the decoupling matrix @p D keeps its rank, or nearly does (well_conditioned_columns),
 *        once each row is scaled to a unit peak, so that no output's units decide it
 */
template<size_t NU, typename T>
[[nodiscard]] constexpr bool unit_rows_full_rank(const Matrix<NU, NU, T>& D) {
    Matrix<NU, NU, T> unit_rows = D;
    for (size_t i = 0; i < NU; ++i) {
        T peak = T{0};
        for (size_t c = 0; c < NU; ++c) {
            peak = damp::max(peak, damp::abs(D(i, c)));
        }
        for (size_t c = 0; c < NU; ++c) {
            unit_rows(i, c) = D(i, c) / peak;
        }
    }
    return well_conditioned_columns(unit_rows); // singular values: an unpivoted QR's verdict depends on the column order
}

/**
 * @brief The first nonzero Markov parameter of each controlled output, and the decoupling matrix
 *
 * A Markov row m = Cᵢ·A^(j−1)·B counts as zero when every entry is within 16(j + 1)·n·ε of the
 * same product taken in absolute values, |Cᵢ|·|A|^(j−1)·|B|. That bound does not change when
 * the states are rescaled, so the relative degree does not depend on their units. An output no
 * input reaches within n samples is refused, and so is a decoupling matrix that loses rank, or
 * nearly does (well_conditioned_columns), once its rows are scaled to unit size.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr Decoupling<NX, NU, T> decoupling(
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const Matrix<NU, NX, T>& Cz,
    const Matrix<NU, NU, T>& Dz
) {
    Decoupling<NX, NU, T>   out{};
    const Matrix<NX, NX, T> A_abs = entrywise_abs(A);
    const Matrix<NX, NU, T> B_abs = entrywise_abs(B);
    for (size_t i = 0; i < NU; ++i) {
        bool direct = false;
        for (size_t c = 0; c < NU; ++c) {
            direct = direct || (Dz(i, c) != T{0});
        }
        if (direct) {
            out.r[i] = 0;
            mat::block<1, NU>(out.D, i, 0) = mat::block<1, NU>(Dz, i, 0);
            mat::block<1, NX>(out.C, i, 0) = mat::block<1, NX>(Cz, i, 0);
            continue;
        }
        Matrix<1, NX, T> row = mat::block<1, NX>(Cz, i, 0);
        Matrix<1, NX, T> row_abs = entrywise_abs(row);
        bool             found = false;
        for (size_t j = 1; j <= NX && !found; ++j) {
            const Matrix<1, NU, T> m = row * B;
            const Matrix<1, NU, T> bound = row_abs * B_abs;
            const T                tol = T{16} * static_cast<T>((j + 1) * NX) * eps<T>();
            for (size_t c = 0; c < NU; ++c) {
                found = found || (damp::abs(m(0, c)) > tol * bound(0, c));
            }
            if (found) {
                out.r[i] = j;
                mat::block<1, NU>(out.D, i, 0) = m;
                mat::block<1, NX>(out.C, i, 0) = row * A;
            } else {
                row = row * A;
                row_abs = row_abs * A_abs;
            }
        }
        if (!found) {
            return out; // no input reaches this output: singular
        }
    }
    if (unit_rows_full_rank(out.D)) {
        out.status = DesignStatus::ok;
    }
    return out;
}

/** @brief A real Schur form of the balanced matrix, eigenvalues inside the unit circle first: A = V·T·V⁻¹, V = D·Z. */
template<size_t NX, typename T>
struct DiskSchur {
    Matrix<NX, NX, T>    T_form{};                            ///< Quasi-triangular T: |λ| < 1 in the leading `stable` rows
    Matrix<NX, NX, T>    Z{};                                 ///< Orthogonal Schur vectors of the balanced matrix
    damp::array<int, NX> e{};                                 ///< Balancing exponents: D = diag(2^e)
    size_t               stable{0};                           ///< Eigenvalues with |λ| < 1, counting a pair as two
    damp::array<T, NX>   wr{};                                ///< Real parts of the eigenvalues, in no order
    damp::array<T, NX>   wi{};                                ///< Their imaginary parts
    DesignStatus         status{DesignStatus::not_converged}; ///< ok, singular (an eigenvalue on the unit circle), or not_converged

    /** @brief V = D·Z: Schur coordinates to the model's, column j the model-coordinate image of ζⱼ. */
    constexpr Matrix<NX, NX, T> basis() const { return mat::detail::scaled_rows(Z, e); }

    /** @brief −e: D⁻¹ = diag(2^−e). */
    constexpr damp::array<int, NX> down() const {
        damp::array<int, NX> out{};
        for (size_t i = 0; i < NX; ++i) {
            out[i] = -e[i];
        }
        return out;
    }

    /** @brief V⁻¹·M = Zᵀ·D⁻¹·M: from the model's coordinates to Schur coordinates. */
    template<size_t NC>
    constexpr Matrix<NX, NC, T> to_schur(const Matrix<NX, NC, T>& M) const {
        return Z.transpose() * mat::detail::scaled_rows(M, down());
    }

    /** @brief P = V·diag(0, I)·V⁻¹, the projection on the trailing Schur vectors: exactly 0 where every eigenvalue is stable. */
    constexpr Matrix<NX, NX, T> unstable_projection() const { return partial_product(basis(), to_schur(Matrix<NX, NX, T>::identity()), stable, NX); }
};

/** @brief An orthonormal basis of the state space that opens with the states no output shows (hidden_first). */
template<size_t NX, typename T>
struct HiddenFirst {
    Matrix<NX, NX, T> Q{};       ///< The basis, in balanced units
    size_t            hidden{0}; ///< Its leading columns on which Cᵢ·A^s = 0 for every s < rᵢ
};

/**
 * @brief The states with Cᵢ·A^s·x = 0 for every s < rᵢ, then the rest of the space
 *
 * They are invariant under the inverse dynamics A_z, which holds the zeros on them and only
 * eigenvalues at 0 on the rest. The rows Cᵢ·(A − I)^s, @p step = A − I, span what the rows Cᵢ·A^s
 * do, and at a fast sample time are not nearly parallel. @p e holds the exponents of the states' units.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr HiddenFirst<NX, T> hidden_first(
    const Matrix<NX, NX, T>&       step,
    const Matrix<NU, NX, T>&       Cz,
    const damp::array<size_t, NU>& r,
    const damp::array<int, NX>&    e
) {
    HiddenFirst<NX, T> out{.hidden = NX};
    Matrix<NX, NX, T>  shown{}; // the rows, as columns
    for (size_t i = 0; i < NU; ++i) {
        Matrix<1, NX, T> row = mat::block<1, NX>(Cz, i, 0);
        for (size_t s = 0; s < r[i]; ++s) {
            for (size_t j = 0; j < NX; ++j) {
                shown(j, NX - out.hidden) = mat::detail::scale_by_pow2(row(0, j), e[j]);
            }
            --out.hidden;
            row = row * step;
        }
    }
    const auto qr = mat::full_qr(shown); // Q's leading columns span the rows, the others what they do not show
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            out.Q(i, j) = qr.Q(i, NX - 1 - j);
        }
    }
    return out;
}

/**
 * @brief The real Schur form of the inverse dynamics @p Az = A − B·K, K = D*⁻¹·C* = @p K_dec, with
 *        the eigenvalues inside the unit circle leading
 *
 * A Schur form is right to the roundoff of the norm it is taken at. At a fast sample time the zeros
 * lie at a distance of h·A's size from 1, and A_z holds eigenvalues at 0 beside them, one per sample
 * of relative degree, so roundoff at A_z's own size hides what tells the zeros apart. The form is
 * therefore taken of A_z − I, with A − I formed first, which is exact near I, and in a basis where
 * the zeros' block stands apart from the eigenvalues at 0 (hidden_first), which the reduction
 * does not mix.
 *
 * The states are balanced first (mat::detail::balance_exponents: powers of two, exact), so the
 * split does not depend on their units. The balance reads |A| + |A_z|, as A_z alone leaves a state
 * that the feedback cuts off without a scale. An eigenvalue within √ε of the unit circle has
 * neither a causal nor an anticausal bounded solution and is refused as DesignStatus::singular.
 *
 * @see "Matrix Computations" (Golub & Van Loan, 2013), §7.6 (ordered Schur form)
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr DiskSchur<NX, T> disk_ordered_schur(
    const Matrix<NX, NX, T>&       A,
    const Matrix<NX, NU, T>&       B,
    const Matrix<NU, NX, T>&       Cz,
    const damp::array<size_t, NU>& r,
    const Matrix<NU, NX, T>&       K_dec,
    const Matrix<NX, NX, T>&       Az
) {
    DiskSchur<NX, T> out{};
    out.e = mat::detail::balance_exponents(Matrix<NX, NX, T>(entrywise_abs(A) + entrywise_abs(Az)), mat::detail::BalanceFor::balanced_units);
    const Matrix<NX, NX, T>  step = A - Matrix<NX, NX, T>::identity();
    const HiddenFirst<NX, T> basis = hidden_first(step, Cz, r, out.e);
    const Matrix<NU, NX, T>  K_basis = K_dec * mat::detail::scaled_rows(basis.Q, out.e);
    out.T_form = basis.Q.transpose() * ((mat::detail::balanced(step, out.e) * basis.Q) - (mat::detail::scaled_rows(B, out.down()) * K_basis));
    for (size_t i = basis.hidden; i < NX; ++i) {
        for (size_t j = 0; j < basis.hidden; ++j) {
            out.T_form(i, j) = T{0};
        }
    }
    Matrix<NX, NX, T> Z{};
    if (!mat::all_of(out.T_form, [](T v) { return damp::isfinite(v); }) || !mat::detail::schur_reduce(out.T_form, Z, out.wr, out.wi)) {
        return out; // not_converged
    }
    out.Z = basis.Q * Z;
    const T band = damp::sqrt(eps<T>());
    size_t  inside = 0;
    for (size_t i = 0; i < NX; ++i) {
        out.T_form(i, i) += T{1};
        out.wr[i] += T{1};
        const T modulus = damp::hypot(out.wr[i], out.wi[i]);
        if (damp::abs(modulus - T{1}) <= band) {
            out.status = DesignStatus::singular; // a zero on the unit circle: no bounded inverse
            return out;
        }
        if (modulus < T{1}) {
            ++inside;
        }
    }
    out.stable = mat::detail::reorder_schur(out.T_form, out.Z, [](const damp::complex<T>& lambda) { return lambda.abs() < T{1}; });
    if (out.stable == inside) {
        out.status = DesignStatus::ok;
    }
    return out;
}

/**
 * @brief Solve (T₂₂ − σI)·X₂ = X₂ in place on the rows from @p first on of a real Schur form, by
 *        back substitution over its 1×1 and 2×2 diagonal blocks
 *
 * The rows above @p first are not read or written. A 2×2 block is solved by Cramer's rule; the
 * form is standardized, so its determinant |λ − σ|² is that of a complex pair. False when a
 * diagonal block is singular.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool trailing_solve(const Matrix<NX, NX, T>& Tf, size_t first, T shift, Matrix<NX, NU, T>& X) {
    size_t end = NX; // rows [end, NX) are solved
    while (end > first) {
        const bool   pair = (end - first >= 2) && mat::detail::schur_subdiagonal(Tf, end - 2);
        const size_t top = pair ? end - 2 : end - 1;
        for (size_t c = 0; c < NU; ++c) {
            for (size_t i = top; i < end; ++i) {
                for (size_t j = end; j < NX; ++j) {
                    X(i, c) -= Tf(i, j) * X(j, c);
                }
            }
        }
        if (pair) {
            const T a = Tf(top, top) - shift;
            const T b = Tf(top, top + 1);
            const T c2 = Tf(top + 1, top);
            const T d = Tf(top + 1, top + 1) - shift;
            const T det = (a * d) - (b * c2);
            if (!(damp::abs(det) > T{0})) {
                return false;
            }
            for (size_t c = 0; c < NU; ++c) {
                const T r0 = X(top, c);
                const T r1 = X(top + 1, c);
                X(top, c) = ((d * r0) - (b * r1)) / det;
                X(top + 1, c) = ((a * r1) - (c2 * r0)) / det;
            }
        } else {
            const T a = Tf(top, top) - shift;
            if (!(damp::abs(a) > T{0})) {
                return false;
            }
            for (size_t c = 0; c < NU; ++c) {
                X(top, c) = X(top, c) / a;
            }
        }
        end = top;
    }
    return true;
}

/**
 * @brief The anticausal part of the inverse in Schur coordinates: ζ₂ per unit y*ₖ₊ₗ, one NX × NU
 *        block per preview sample (rows below `stable` only)
 *
 * The unstable block T₂₂ runs backwards: ζ₂,ₖ = −Σⱼ T₂₂^−(j+1)·B₂·ŷₖ₊ⱼ with ŷᵢ,ₖ₊ⱼ = y*ᵢ,ₖ₊ⱼ₊rᵢ.
 * The terms the preview holds are exact; past it the reference is held at its last sample,
 * whose geometric tail is −T₂₂^−j₀·(T₂₂ − I)⁻¹·B₂ with j₀ = NP − 1 − rᵢ. Each power is a back
 * substitution on T₂₂ alone (trailing_solve), so no inverse is formed and the stable rows cost
 * nothing. nullopt if a diagonal block is singular.
 */
template<size_t NP, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<damp::array<Matrix<NX, NU, T>, NP>> anticausal_preview(
    const DiskSchur<NX, T>&        sch,
    const Matrix<NX, NU, T>&       B_schur,
    const damp::array<size_t, NU>& r
) {
    Matrix<NX, NU, T> power{}; // T₂₂^−(j+1)·B₂
    for (size_t row = sch.stable; row < NX; ++row) {
        for (size_t c = 0; c < NU; ++c) {
            power(row, c) = B_schur(row, c);
        }
    }
    Matrix<NX, NU, T> tail = power; // T₂₂^−j·(T₂₂ − I)⁻¹·B₂
    if (!trailing_solve(sch.T_form, sch.stable, T{0}, power) || !trailing_solve(sch.T_form, sch.stable, T{1}, tail)) {
        return damp::nullopt;
    }
    damp::array<Matrix<NX, NU, T>, NP> coeff{};
    for (size_t j = 0; j < NP; ++j) {
        for (size_t i = 0; i < NU; ++i) {
            const size_t j0 = NP - 1 - r[i];
            for (size_t row = sch.stable; row < NX; ++row) {
                if (j < j0) {
                    coeff[j + r[i]](row, i) -= power(row, i);
                } else if (j == j0) {
                    coeff[NP - 1](row, i) -= tail(row, i);
                }
            }
        }
        if (!trailing_solve(sch.T_form, sch.stable, T{0}, power) || !trailing_solve(sch.T_form, sch.stable, T{0}, tail)) {
            return damp::nullopt;
        }
    }
    return coeff;
}

/**
 * @brief The steady state's system M = [A − I, B; C_z, D_z] with the states in units of
 *        D = diag(2^@p e), so no state in small units hides behind a large one
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr Matrix<NX + NU, NX + NU, T> rest_system(
    const Matrix<NX, NX, T>&    A,
    const Matrix<NX, NU, T>&    B,
    const Matrix<NU, NX, T>&    Cz,
    const Matrix<NU, NU, T>&    Dz,
    const damp::array<int, NX>& e
) {
    Matrix<NX + NU, NX + NU, T> M{};
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            M(i, j) = mat::detail::scale_by_pow2((i == j) ? A(i, j) - T{1} : A(i, j), e[j] - e[i]);
        }
        for (size_t c = 0; c < NU; ++c) {
            M(i, NX + c) = mat::detail::scale_by_pow2(B(i, c), -e[i]);
            M(NX + c, i) = mat::detail::scale_by_pow2(Cz(c, i), e[i]);
        }
    }
    mat::block<NU, NU>(M, NX, NX) = Dz;
    return M;
}

/**
 * @brief The steady state z = [D⁻¹·X_h; U_h] per unit reference, from @p M·z = [0; I] (rest_system),
 *        or nullopt where M is singular
 *
 * Solved on the model and not on the inverse dynamics, as (I − A_z)·X_h = B·D*⁻¹: that one is as
 * ill conditioned as the decoupling matrix D*, which the steady state does not depend on. The
 * outputs' rows are of the size of 1 and the states' of h·A's, so the pivoting may choose badly,
 * and two refinements on the same factors bring each row to its own roundoff.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX + NU, NU, T>> rest_solution(const Matrix<NX + NU, NX + NU, T>& M) {
    const auto lu = mat::lu_decomposition(M);
    if (!lu) {
        return damp::nullopt;
    }
    damp::optional<Matrix<NX + NU, NU, T>> z{Matrix<NX + NU, NU, T>{}};
    for (size_t pass = 0; pass < 3; ++pass) { // the solve, and two refinements
        Matrix<NX + NU, NU, T> miss = -(M * *z);
        for (size_t i = 0; i < NU; ++i) {
            miss(NX + i, i) += T{1};
        }
        const auto step = mat::detail::lu_solved(*lu, miss);
        if (!step) {
            return damp::nullopt;
        }
        *z += *step;
    }
    return z;
}

/**
 * @brief The steady-state certificate: @p z = [D⁻¹·X_h; U_h] solves M·z = [0; I], @p M the
 *        rest_system, with a normwise backward error below √ε
 *
 * Per unit output, the residual r of column c is checked against ‖M‖·‖z_c‖ + 1 (∞-norms, z_c the
 * column). An entrywise test of the state rows would compare roundoff with
 * roundoff on a plant with an integrator, whose steady state leaves whole terms exactly zero. The
 * output rows C_z·X_h + D_z·U_h = I are also checked entry by entry, against √ε·(sᵢ + 1) with sᵢ
 * the largest entry of its row in |M||z|: a large ‖A‖ in the normwise bound would
 * otherwise pass an output that misses its reference at rest by percents.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr bool holds_steady_state(const Matrix<NX + NU, NX + NU, T>& M, const Matrix<NX + NU, NU, T>& z) {
    Matrix<NX + NU, NU, T> residual = M * z;
    for (size_t i = 0; i < NU; ++i) {
        residual(NX + i, i) -= T{1};
    }
    T M_norm = T{0};
    for (size_t i = 0; i < NX + NU; ++i) {
        T row = T{0};
        for (size_t j = 0; j < NX + NU; ++j) {
            row += damp::abs(M(i, j));
        }
        M_norm = damp::max(M_norm, row);
    }
    const T tol = damp::sqrt(eps<T>());
    for (size_t c = 0; c < NU; ++c) {
        T z_norm = T{0};
        T r_norm = T{0};
        for (size_t i = 0; i < NX + NU; ++i) {
            z_norm = damp::max(z_norm, damp::abs(z(i, c)));
            r_norm = damp::max(r_norm, damp::abs(residual(i, c)));
        }
        if (!(r_norm <= tol * ((M_norm * z_norm) + T{1}))) {
            return false;
        }
    }
    const Matrix<NX + NU, NU, T> terms = entrywise_abs(M) * entrywise_abs(z);
    for (size_t i = 0; i < NU; ++i) {
        T row_scale = T{0};
        for (size_t c = 0; c < NU; ++c) {
            row_scale = damp::max(row_scale, terms(NX + i, c));
        }
        for (size_t c = 0; c < NU; ++c) {
            if (!(damp::abs(residual(NX + i, c)) <= tol * (row_scale + T{1}))) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief OutputInverseResult::output_miss: what the outputs miss a unit step by that the preview
 *        does not show until it enters at its end
 *
 * Until then x* holds the old steady state, and then it moves by @p entry, the last columns of
 * X_p, a jump the model does not make. The error the jump leaves runs on A_z, and
 * Cᵢ·A_z^rᵢ = 0, so output i misses by Cᵢ·A^s·entry at the rᵢ samples s = 0 … rᵢ − 1 after the
 * step enters and by nothing at any other: the miss of C·x* itself, not a bound on it. The sum
 * along the row is for every reference stepping at once, by at most 1 each.
 *
 * That miss depends on the units of the states, and is nearly 0 where the jump runs along the
 * zeros' own direction, which no output shows: the plant then misses, since it cannot follow x*.
 * So the result is at least what a plant of one output misses by under any input that starts when
 * the step enters. Its output error e must cancel the share of the zero z past the preview,
 * Σⱼ z^−(j+1)·eⱼ = −z^−m/(z − 1) with m = @p ahead, and |eⱼ| ≤ E keeps the left side within
 * E/(|z| − 1), so E ≥ |z|^−m·(|z| − 1)/|z − 1|, which is |z|^−m for a real zero above 1.
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr T preview_miss(
    const Matrix<NX, NX, T>&       A,
    const Matrix<NU, NX, T>&       Cz,
    const damp::array<size_t, NU>& r,
    const DiskSchur<NX, T>&        sch,
    const Matrix<NX, NU, T>&       entry,
    size_t                         ahead
) {
    T miss = T{0};
    for (size_t i = 0; i < NX; ++i) {
        const T modulus = damp::hypot(sch.wr[i], sch.wi[i]);
        if (modulus > T{1}) {
            miss = damp::max(miss, damp::pow(T{1} / modulus, ahead) * (modulus - T{1}) / damp::hypot(sch.wr[i] - T{1}, sch.wi[i]));
        }
    }
    for (size_t i = 0; i < NU; ++i) {
        Matrix<1, NX, T> row = mat::block<1, NX>(Cz, i, 0); // Cᵢ·A^s
        for (size_t s = 0; s < r[i]; ++s) {
            const Matrix<1, NU, T> per_input = entrywise_abs(Matrix<1, NU, T>(row * entry));
            T                      sum = T{0};
            for (size_t c = 0; c < NU; ++c) {
                sum += per_input(0, c);
            }
            miss = damp::max(miss, sum);
            row = row * A;
        }
    }
    return miss;
}

/** @brief True when every entry of the maps the runtime of @p res multiplies by is finite. */
template<size_t NX, size_t NU, size_t NP, typename T>
[[nodiscard]] constexpr bool maps_finite(const OutputInverseResult<NX, NU, NP, T>& res) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return mat::all_of(res.x_hold, finite) && mat::all_of(res.u_hold, finite) && mat::all_of(res.x_preview, finite) && mat::all_of(res.u_preview, finite)
        && mat::all_of(res.zero_dynamics, finite) && mat::all_of(res.zero_preview, finite) && mat::all_of(res.u_zero, finite);
}

/** @brief The inverse's maps on one preview step l, per unit y*ₖ₊ₗ (assemble_inverse). */
template<size_t NX, size_t NU, typename T>
struct PreviewStep {
    Matrix<NX, NU, T> Gs{};                           ///< The causal part's state s, in the model's coordinates
    Matrix<NX, NU, T> Gx{};                           ///< The state x*
    Matrix<NU, NU, T> Gu{};                           ///< The input u*
    DesignStatus      status{DesignStatus::singular}; ///< ok, or singular: D* gives no input for the outputs whose relative degree is l
};

/**
 * @brief The inverse's maps on preview step @p l, per unit y*ₖ₊ₗ, from ζ₂'s @p anti, with only
 *        unstable rows: x* = V·ζ₂, and s's input, A_z·x* + B_z·ŷ less its unstable part (@p P)
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr PreviewStep<NX, NU, T> preview_step(
    size_t                       l,
    const Decoupling<NX, NU, T>& dec,
    const Matrix<NU, NX, T>&     K_dec,
    const Matrix<NX, NX, T>&     Az,
    const Matrix<NX, NU, T>&     Bz,
    const DiskSchur<NX, T>&      sch,
    const Matrix<NX, NX, T>&     V,
    const Matrix<NX, NX, T>&     P,
    const Matrix<NX, NU, T>&     anti
) {
    PreviewStep<NX, NU, T> out{};
    Matrix<NU, NU, T>      lead{}; // ŷ per unit y*ₖ₊ₗ: the outputs whose relative degree is l
    bool                   leads = false;
    for (size_t i = 0; i < NU; ++i) {
        if (dec.r[i] == l) {
            lead(i, i) = T{1};
            leads = true;
        }
    }
    out.Gs = Bz * lead;
    if (sch.stable < NX) {
        out.Gx = partial_product(V, anti, sch.stable, NX);
        out.Gs += Az * out.Gx;
        out.Gs = out.Gs - (P * out.Gs);
        out.Gu = -(K_dec * out.Gx);
    }
    if (leads) {
        const auto lead_u = mat::lu_solve(dec.D, lead);
        if (!lead_u) {
            return out;
        }
        out.Gu += lead_u.value();
    }
    out.status = DesignStatus::ok;
    return out;
}

/**
 * @brief S = V·blkdiag(T₁₁, 0)·V⁻¹, the inverse dynamics on the stable part alone
 *
 * Where every zero is stable S is A_z itself, to its last digit: the product would carry its own
 * roundoff, relative to the 1 that the zeros of a fast sampled model lie close to. With zeros
 * outside the unit circle, S is I − P, @p P the unstable_projection, plus V·blkdiag(T₁₁ − I, 0)·V⁻¹,
 * whose terms are of h·A's size. A_z less its unstable part would cancel a large zero's digits.
 */
template<size_t NX, typename T>
[[nodiscard]] constexpr Matrix<NX, NX, T> stable_dynamics(const Matrix<NX, NX, T>& Az, const DiskSchur<NX, T>& sch, const Matrix<NX, NX, T>& P) {
    if (sch.stable == NX) {
        return Az;
    }
    const auto        identity = Matrix<NX, NX, T>::identity();
    Matrix<NX, NX, T> step{}; // blkdiag(T₁₁ − I, 0)
    for (size_t i = 0; i < sch.stable; ++i) {
        for (size_t j = 0; j < sch.stable; ++j) {
            step(i, j) = sch.T_form(i, j) - identity(i, j);
        }
    }
    return (identity - P) + (sch.basis() * (step * sch.to_schur(identity)));
}

/**
 * @brief The runtime maps of the inverse from its parts, in the model's coordinates and on the
 *        preview's steps, certified on the steady state
 *
 * The causal part's state s, the stable part of x*, runs s ← S·s + Σₗ Sₗ·y*ₖ₊ₗ (stable_dynamics,
 * preview_step). Taking s about its value at rest, Σ·y*ₖ with Σ = X_h less the unstable part's
 * share, leaves a state driven by the steps y*ₖ₊ₗ − y*ₖ alone.
 */
template<size_t NP, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr OutputInverseResult<NX, NU, NP, T> assemble_inverse(
    const StateSpace<NX, NU, NY, T, NW, NV>&  sys,
    const Matrix<NU, NX, T>&                  Cz,
    const Matrix<NU, NU, T>&                  Dz,
    const Decoupling<NX, NU, T>&              dec,
    const Matrix<NU, NX, T>&                  K_dec,
    const Matrix<NX, NX, T>&                  Az,
    const Matrix<NX, NU, T>&                  Bz,
    const DiskSchur<NX, T>&                   sch,
    const damp::array<Matrix<NX, NU, T>, NP>& anti
) {
    using Result = OutputInverseResult<NX, NU, NP, T>;
    Result     out{};
    const auto M = rest_system(sys.A, sys.B, Cz, Dz, sch.e);
    const auto rest = rest_solution<NX, NU>(M);
    if (!rest) {
        return refused<Result>(DesignStatus::singular);
    }
    out.x_hold = mat::detail::scaled_rows(Matrix<NX, NU, T>(mat::block<NX, NU>(*rest, 0, 0)), sch.e);
    out.u_hold = mat::block<NU, NU>(*rest, NX, 0);
    const Matrix<NX, NX, T> V = sch.basis();
    const Matrix<NX, NX, T> P = sch.unstable_projection();
    out.zero_dynamics = stable_dynamics(Az, sch, P);
    Matrix<NX, NU, T> s_rest = out.x_hold; // Σ
    for (size_t l = 0; l < NP; ++l) {
        const PreviewStep<NX, NU, T> step = preview_step(l, dec, K_dec, Az, Bz, sch, V, P, anti[l]);
        if (step.status != DesignStatus::ok) {
            return refused<Result>(DesignStatus::singular);
        }
        s_rest -= step.Gx;
        if (l > 0) {
            mat::block<NX, NU>(out.x_preview, 0, NU * (l - 1)) = step.Gx;
            mat::block<NU, NU>(out.u_preview, 0, NU * (l - 1)) = step.Gu;
            mat::block<NX, NU>(out.zero_preview, 0, NU * (l - 1)) = step.Gs;
        }
    }
    out.u_zero = -K_dec;
    const Matrix<NX, NU, T> first = mat::block<NX, NU>(out.zero_preview, 0, 0);
    mat::block<NX, NU>(out.zero_preview, 0, 0) = first - s_rest; // s about rest: −Σ·(y*ₖ₊₁ − y*ₖ)
    size_t r_max = 0;
    for (size_t i = 0; i < NU; ++i) {
        out.relative_degree[i] = dec.r[i];
        r_max = damp::max(r_max, dec.r[i]);
    }
    out.unstable_zeros = NX - sch.stable;
    if (out.unstable_zeros > 0) {
        out.output_miss = preview_miss(sys.A, Cz, dec.r, sch, Matrix<NX, NU, T>(mat::block<NX, NU>(out.x_preview, 0, NU * (NP - 2))), NP - 1 - r_max);
    }
    if (!maps_finite(out)) {
        return refused<Result>(DesignStatus::not_converged); // a map past the largest number
    }
    if (!holds_steady_state<NX, NU>(M, *rest)) {
        return refused<Result>(DesignStatus::not_converged);
    }
    return set_status(out, DesignStatus::ok);
}

/**
 * @brief output_inverse on the discrete model @p model (the plant's states, then any delay states)
 *        for the controlled outputs @p rows (checked: in range, each once)
 */
template<size_t NP, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr OutputInverseResult<NX, NU, NP, T> inverse_on(const StateSpace<NX, NU, NY, T, NW, NV>& model, const damp::array<size_t, NU>& rows) {
    using Result = OutputInverseResult<NX, NU, NP, T>;
    Matrix<NU, NX, T> Cz{};
    Matrix<NU, NU, T> Dz{};
    for (size_t i = 0; i < NU; ++i) {
        mat::block<1, NX>(Cz, i, 0) = mat::block<1, NX>(model.C, rows[i], 0);
        mat::block<1, NU>(Dz, i, 0) = mat::block<1, NU>(model.D, rows[i], 0);
    }

    //! The decoupling structure, then the inverse dynamics A_z and its input B·D*⁻¹.
    const auto dec = decoupling(model.A, model.B, Cz, Dz);
    if (dec.status != DesignStatus::ok) {
        return refused<Result>(dec.status);
    }
    size_t r_max = 0;
    for (size_t i = 0; i < NU; ++i) {
        r_max = damp::max(r_max, dec.r[i]);
    }
    if (r_max + 1 > NP) {
        return refused<Result>(DesignStatus::invalid_parameter); // the preview does not reach the inputs' effect
    }
    const auto K_dec = mat::lu_solve(dec.D, dec.C);                          // D*⁻¹·C*
    const auto Bz_t = mat::lu_solve(dec.D.transpose(), model.B.transpose()); // (B·D*⁻¹)ᵀ
    if (!K_dec || !Bz_t) {
        return refused<Result>(DesignStatus::singular);
    }
    //! A − B·D*⁻¹C* cancels whole entries to roundoff; balancing would scale that noise up to the
    //! size of the real entries and spread the exponents over decades, so it is zeroed first, by
    //! the entrywise bound of the product (as decoupling() bounds C*·B).
    Matrix<NX, NX, T>       Az = model.A - (model.B * K_dec.value());
    const Matrix<NX, NX, T> Az_bound = entrywise_abs(model.A) + (entrywise_abs(model.B) * entrywise_abs(K_dec.value()));
    const T                 cancel_tol = T{16} * static_cast<T>(NX) * eps<T>();
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            if (damp::abs(Az(i, j)) <= cancel_tol * Az_bound(i, j)) {
                Az(i, j) = T{0};
            }
        }
    }
    const auto sch = disk_ordered_schur(model.A, model.B, Cz, dec.r, K_dec.value(), Az);
    if (sch.status != DesignStatus::ok) {
        return refused<Result>(sch.status);
    }
    const Matrix<NX, NU, T> Bz = Bz_t->transpose();
    const auto              anti = anticausal_preview<NP>(sch, sch.to_schur(Bz), dec.r);
    if (!anti) {
        return refused<Result>(DesignStatus::singular);
    }
    return assemble_inverse<NP>(model, Cz, Dz, dec, K_dec.value(), Az, Bz, sch, anti.value());
}

/**
 * @brief design::output_inverse once its call compiles: the options checked, the model
 *        sampled_model builds (@p sys in its own domain, or sampled at @p Ts with @p delay), the
 *        controlled outputs a TrackedOutputs lists (every output without one), then the inverse
 */
template<size_t NP, Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay, typename... Opts>
[[nodiscard]] constexpr auto inverse_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Delay& delay, const Opts&... opts) {
    output_inverse_options::check<Opts...>();
    constexpr size_t NZ = outputs_listed<option_t<kind::TrackedOutputs, TrackedOutputs<0>, Opts...>>; // 0: every output
    constexpr bool   kSquare = ((NZ == 0) ? NY : NZ) == NU;
    static_assert(
        kSquare,
        "output_inverse inverts as many controlled outputs as the model has inputs: TrackedOutputs{{i, ...}}, one per input, or none on a model with as many outputs as inputs."
    );
    constexpr bool kFits = check_delays<D, Opts...>() && kSquare;
    using Result = OutputInverseResult<NX + delay_states<Delay, NU, NY>, NU, NP, T>;
    if constexpr (!kFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        (static_cast<void>(opts), ...);
        return Result{}; // the message says why: nothing further
    } else {
        const auto m = sampled_model(sys, Ts, D, delay);
        if (m.status != DesignStatus::ok) {
            return refused<Result>(m.status);
        }
        const auto rows = selected_outputs<NY>(listed_outputs(option<kind::TrackedOutputs>(TrackedOutputs<0>{}, opts...)));
        if (!rows) {
            return refused<Result>(DesignStatus::bad_index_lists);
        }
        return inverse_on<NP>(m.law, *rows);
    }
}

/**
 * @brief The inverse @p res about the point @p plant carries or an OperatingPoint among @p opts gives
 *        (point_of): the point on its model (filter_point) with y_op on the controlled outputs,
 *        which its runtime works about, so y*, x*, and u* are absolute; refused with a
 *        linearization's status (model_status), and with invalid_parameter for a point that is
 *        not finite. Itself without a point.
 */
template<typename... Opts, PlantModel P, size_t NX, size_t NU, size_t NP, typename T>
[[nodiscard]] constexpr auto inverse_about(const P& plant, const OutputInverseResult<NX, NU, NP, T>& res, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    if constexpr (has_point<decltype(point)>) {
        using Given = damp::remove_cvref_t<decltype(point)>;
        using Out = OutputInverseResult<
            NX, NU, NP, T, InversePlant{.states = Given::states, .inputs = NU, .input_delays = input_delay_states<decltype(delays_of(opts...))>, .outputs = Given::outputs}>;
        Out out{
            res.x_hold, res.u_hold, res.x_preview, res.u_preview, res.zero_dynamics, res.zero_preview,
            res.u_zero, res.relative_degree, res.unstable_zeros, res.output_miss, res.success, res.status
        };
        const auto held = held_selector<plant_outputs<P>, T>(option<kind::TrackedOutputs>(TrackedOutputs<0>{}, opts...)); // the controlled outputs, as a map of y
        if constexpr (damp::remove_cvref_t<decltype(held)>::rows() == NU) {
            out.operating_point.x = filter_point<NX, NU, input_delay_states<decltype(delays_of(opts...))>>(point).x;
            out.operating_point.u = point.u;
            out.operating_point.y = ColVec<NU, T>(held * point.y);
            if (const auto rows = selected_outputs<plant_outputs<P>>(listed_outputs(option<kind::TrackedOutputs>(TrackedOutputs<0>{}, opts...)))) {
                for (size_t i = 0; i < NU; ++i) {
                    out.tracked_outputs[i] = (*rows)[i]; // the plant's output held in row i
                }
            }
        }
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<Out>(model);
        }
        return (out.success && !point_finite(point)) ? refused<Out>(DesignStatus::invalid_parameter) : out;
    } else if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<OutputInverseResult<NX, NU, NP, T>>(model);
    } else {
        return res;
    }
}

} // namespace detail

/**
 * @brief Designs a stable preview-based inverse of a discrete model, computing the state and input
 *        trajectory that tracks output reference y* over a preview of NP samples.
 *
 * Computes a stable inverse of a model, which gives the state and the input that make its outputs
 * follow a reference. From a reference `y*` on the controlled outputs, given now and at `NP − 1`
 * samples ahead (`design::output_inverse<NP>`), it gives the state `x*` and input `u*` of the
 * model's trajectory through it: the reference point that the LQ laws and MPC take as
 * `x_ref` and `u_ref`. Zeros inside the unit circle run forward as the runtime's state, and zeros
 * outside it are solved over the preview, so a non-minimum-phase model has an inverse too. Deploy
 * it as an `OutputInverse` (`OutputInverse inverse{res}` or `Law<kRes, T>`).
 *
 * This overload takes a discrete model. A minimum-phase model needs `NP = max rᵢ + 1`, where `rᵢ`
 * is the relative degree of controlled output `i`. At rest the inverse is exact for any `NP` the
 * design accepts. The runtime works on the preview's steps, `y*[k + l] − y*[k]`, so in `float` its
 * digits go to the motion and not to the absolute position.
 *
 * A model with a zero `z` outside the unit circle also needs a preview long enough for that zero.
 * `output_miss` reports the largest error of an output of the trajectory, `C·x* + D·u*`, when a
 * unit step in the reference enters at the end of the preview. Each extra sample of preview divides
 * it by about `|z|`: at `z = 1.1`, 24 more samples leave a tenth of it. Any other reference is
 * missed by at most `output_miss` times its change over `max rᵢ` samples, so a slow motion needs a
 * shorter preview than a step.
 *
 * The plant is a `StateSpace` or a linearization, which carries its operating point. About a point,
 * the maps are the deviation model's while `y*`, `x*`, and `u*` are absolute: the runtime subtracts
 * the controlled outputs' `y_op` from the reference and adds `x_op` and `u_op` to what the maps
 * give, so a reference held at `y_op` returns `x_op` and `u_op`. A failed linearization is refused
 * with its own status, and one whose point is not at rest with `not_at_rest`.
 *
 * @code
 * // Two lags in series: x = [first, second], u = drive, y = the second lag's output
 * constexpr double kTs = 0.01; // [s]
 * constexpr StateSpace lags{
 *     .A = Matrix{{-1.0, 0.0}, {1.0, -1.0}},
 *     .B = Matrix{{1.0}, {0.0}},
 *     .C = Matrix{{0.0, 1.0}},
 * };
 * static constexpr auto kInverse = design::output_inverse<8>(lags, kTs);
 * static_assert(kInverse.output_miss < 0.01); // a step past the preview is missed by less than 1%
 * static constexpr auto kLqr = design::state_feedback(lags, kTs, design::LQRCost{.Q = diag(1.0, 10.0), .R = 0.1});
 * static constinit Law<kInverse, float> reference; // an OutputInverse
 * static constinit Law<kLqr, float> law;
 *
 * // Each tick: the preview of y*, preview[j] at j samples ahead and preview[0] now, gives the
 * // trajectory's x* and u*, which a regulator takes as its x_ref and u_ref
 * float lag_tick(const Law<kInverse, float>::Preview& preview, const ColVec<2, float>& x) {
 *     const auto p = reference.step(preview);
 *     return law.step(p.x, p.u, x);
 * }
 * @endcode
 *
 * @tparam NP Preview length in samples, the reference now and NP − 1 ahead: at least max rᵢ + 1. Below 2 it does not compile
 * @param sys Discrete model (`StateSpace` or a linearization carrying its operating point).
 * @param opts Trailing options, in any order, at most one of each kind (`TrackedOutputs`, `OperatingPoint`).
 * @return An @ref OutputInverseResult containing the inverse maps; deploy with `OutputInverse inverse{res}` or `Law<kRes, float>`.
 *
 * @par Options
 * - `TrackedOutputs`: selects the controlled outputs, the rows of `C` and `D` whose reference the
 *   inverse follows, one per input and each once. Left out, they are every output, on a model with
 *   as many outputs as inputs. Any other count does not compile.
 * - `OperatingPoint`: `y*` is then in y's units, and `x*` and `u*` are absolute
 *   (`OutputInverseResult::operating_point`).
 *
 * @par Errors
 * - `invalid_sample_time`: the model is continuous (`Ts == 0`).
 * - `non_finite_model`: an entry of the model is not finite.
 * - `bad_index_lists`: a controlled output is out of range or listed twice.
 * - `singular`: one of three cases. (1) No input reaches a controlled output. (2) The decoupling
 *   matrix is singular (the model has no vector relative degree for these outputs, or is not
 *   invertible), or its condition number, with rows then columns scaled to unit size, is above
 *   `1/√ε`, the limit `state_feedforward` sets on `B`. (3) A zero lies within `√ε` of the unit
 *   circle, such as the zero at −1 of a sampled double integrator, or a zero at 1.
 * - `invalid_parameter`: `NP ≤ max rᵢ`, a preview that does not reach the inputs' effect, or an
 *   entry of the operating point that is not finite. A preview that is longer but still too short
 *   for a zero outside the unit circle is not refused: the design succeeds at any `output_miss`.
 *   Above 1, the trajectory misses a step by more than the step itself, so check it beside
 *   `success`.
 * - `not_converged`: the Schur form does not converge, a map overflows, or the inverse fails its
 *   steady-state certificate.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). A reference held at `y_op` would return the point, where the
 *   model moves.
 * - `output_offset`: the plant is a linearization without an `OperatingPoint` whose output at the
 *   origin, `h(0, 0)`, is not 0. A law about no point would take that offset for a deviation.
 *
 * @par Algorithm
 * Decouples the controlled outputs, then splits the zero dynamics at the unit circle.
 *
 * For each controlled output `i`, the relative degree `rᵢ` is the first sample at which an input
 * reaches it, and the decoupling matrix @f$ D^\star @f$ (rows @f$ C_i A^{r_i - 1} B @f$) must be
 * nonsingular. Then @f$ z_{i,k+r_i} = C^\star_i x_k + D^\star_i u_k @f$ gives
 * @f$ u_k = D^{\star-1} (\hat y_k - C^\star x_k) @f$, and every trajectory through `y*` obeys
 * @f[
 *   x_{k+1} = A_z x_k + B D^{\star-1} \hat y_k,\qquad A_z = A - B D^{\star-1} C^\star ,
 * @f]
 * whose eigenvalues are the model's zeros plus @f$ \sum r_i @f$ eigenvalues at 0. An ordered Schur
 * form separates the zeros inside and outside the unit circle. The zeros inside run forward as the
 * runtime's state. The zeros outside come from a non-minimum-phase plant, or from sampling a plant
 * of relative degree three or more fast. They have one bounded solution, which runs backward from
 * the future: the preview supplies `NP − rᵢ` of its terms exactly, and the reference held at its
 * last sample supplies the rest.
 *
 * At a fast sample time the zeros lie close to 1, and what tells them apart is far smaller than 1.
 * The Schur form is therefore taken of @f$ A_z - I @f$ with the eigenvalues at 0 set apart, the
 * steady state is solved on the model, and with every zero inside the unit circle the runtime's
 * transition matrix is @f$ A_z @f$ itself. The result is then as accurate as the model's own
 * entries allow. A zero outside the unit circle that is many times faster than the other zeros
 * costs digits: at 20 times, up to 4 % in `float`.
 *
 * A step that enters at the end of the preview therefore moves `x*` at once, which the model does
 * not do. Output `i` of the trajectory misses the reference at the `rᵢ` samples from there, then
 * follows it again. `output_miss` is the largest of these errors or, where it is larger,
 * @f$ |z|^{-m} (|z| - 1) / |z - 1| @f$ over the zeros outside, with
 * @f$ m = NP - 1 - \max r_i @f$. That second term is the least error a plant with one output can
 * have under any input that starts when the step enters. The plant's own error under a law depends
 * on the law.
 *
 * The inverse is certified at steady state: `X_h` and `U_h` must solve the steady-state target
 * system of the LQ laws and MPC with a normwise backward error below `√ε`, and each output row is
 * checked against its own scale.
 *
 * @see "Decoupling in the design and synthesis of multivariable control systems" (Falb &
 *      Wolovich, 1967), IEEE TAC 12(6): the relative degrees and the decoupling matrix
 * @see "Inversion of multivariable linear systems" (Silverman, 1969), IEEE TAC 14(3)
 * @see "Nonlinear inversion-based output tracking" (Devasia, Chen & Paden, 1996), IEEE TAC 41(7):
 *      the stable inverse, causal on the stable zeros and anticausal on the unstable ones
 * @see "Preview-based stable-inversion for output tracking of linear systems" (Zou & Devasia,
 *      1999), ASME J. Dyn. Sys., Meas., Control 121(4): the finite preview
 * @see "Zeros of sampled systems" (Åström, Hagander & Sternby, 1984), Automatica 20(1): the
 *      sampling zeros outside the unit circle
 */
template<size_t NP, PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto output_inverse(const P& sys, const Opts&... opts) {
    return detail::inverse_about<Opts...>(
        sys, detail::inverse_with<NP, detail::Domain::plant>(detail::plant_of(sys), detail::plant_scalar_t<P>{0}, detail::NoDelay{}, opts...), opts...
    );
}

/**
 * @brief Designs a stable preview-based inverse for a continuous plant discretized by ZOH at Ts
 *        (matching `output_inverse<NP>(discretize(plant, Ts))`).
 *
 * Discretizes the continuous plant with ZOH at `Ts`, then designs as
 * `output_inverse<NP>(sys, opts…)` does. It returns the errors of that overload and the ones below.
 *
 * @tparam NP Preview length in samples, the reference now and NP − 1 ahead: at least max rᵢ + 1, the delay's samples included. Below 2 it does not compile
 * @param plant Continuous model (`StateSpace` or a linearization carrying its operating point).
 * @param Ts Sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind (`TrackedOutputs`, `OperatingPoint`, `InputDelay`).
 * @return An @ref OutputInverseResult for the sampled model (state dimension NX + N·NU with InputDelay).
 *
 * @par Options
 * - `InputDelay`: the model's state becomes `[x; v(k−1); …; v(k−N)]`, and `x*` includes the inputs
 *   still on their way. Each relative degree grows by the whole samples of the delay,
 *   `⌊θ / Ts⌋`, and `NP` must cover them. A fraction of a sample splits each input over two
 *   periods, which moves the zeros and can put one outside the unit circle:
 *   `1 / ((s + 1)(s + 2))` delayed half a sample at `Ts = 0.125` has one. The preview solves it as
 *   any other.
 *
 * @par Errors
 * - `invalid_sample_time`: the plant is already discrete, or `Ts` is not finite and positive.
 * - `invalid_parameter`: the `InputDelay` is outside `0 ≤ θ ≤ N·Ts`.
 */
template<size_t NP, PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto output_inverse(const P& plant, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Opts&... opts) {
    return detail::inverse_about<Opts...>(
        plant, detail::inverse_with<NP, detail::Domain::sampled>(detail::plant_of(plant), Ts, detail::option<kind::InputDelay>(detail::NoDelay{}, opts...), opts...), opts...
    );
}

} // namespace design

namespace detail {

/** @brief Where a StateFeedforward keeps its maps: in the object, any value at run time; with @p OP (the InversePlant its point is of) the operating point, members. */
template<size_t NX, size_t NU, typename T, auto OP = false>
struct HeldFeedforward {
    static constexpr bool constant = false;                ///< The matrices are members
    static constexpr bool point = inverse_about_point<OP>; ///< The feedforward runs about an operating point
    static constexpr auto about = OP;                      ///< The point parameter itself
    using B_pinv = Matrix<NU, NX, T>;                      ///< B⁺
    using drift = Matrix<NU, NX, T>;                       ///< B⁺(A − I)
    using PointX = ColVec<NX, T>;                          ///< x_op on the model
    using PointU = ColVec<NU, T>;                          ///< u_op
};

/** @brief A `constexpr` StateFeedforward design's maps in the runtime's scalar: what the stores of its Law and its ::Tunable take their structure from. */
template<const auto& Res, typename T>
struct FeedforwardMatrices {
    // the design and its point
    static constexpr auto design = damp::as<T>(Res);                            ///< The design, in the runtime's scalar
    static constexpr bool kPoint = damp::remove_cvref_t<decltype(Res)>::kPoint; ///< The design runs about an operating point
    static constexpr auto kAbout = damp::remove_cvref_t<decltype(Res)>::kAbout; ///< The design's point parameter

    // the maps
    static constexpr auto kB_pinv = design.B_pinv; ///< B⁺
    static constexpr auto kDrift = design.drift;   ///< B⁺(A − I)

    // the operating point
    static constexpr auto kPointX = [] {
        if constexpr (kPoint) {
            return Matrix<decltype(kDrift)::cols(), 1, T>(design.operating_point.x);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< x_op on the model (empty without a point)
    static constexpr auto kPointU = [] {
        if constexpr (kPoint) {
            return Matrix<decltype(kDrift)::rows(), 1, T>(design.operating_point.u);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< u_op (empty without a point)
};

/** @brief A StateFeedforward's maps on a `constexpr` design's nonzeros: its Law<kRes, T>'s store, constants of the type, or its ::Tunable's, members. */
template<const auto& Res, typename T, Storage Where>
struct FeedforwardStore : FeedforwardMatrices<Res, T> {
    using Matrices = FeedforwardMatrices<Res, T>; ///< The design's maps

    static constexpr bool constant = Where == Storage::constants; ///< The maps are constants of the type
    static constexpr bool point = Matrices::kPoint;               ///< The feedforward runs about an operating point
    static constexpr auto about = Matrices::kAbout;               ///< The design's point parameter

    using B_pinv = OnDesign<Matrices::kB_pinv, Where>; ///< B⁺
    using drift = OnDesign<Matrices::kDrift, Where>;   ///< B⁺(A − I)

    /** @brief x_op on the model: a constant, its zeros no code, or a member, which set_gains moves. */
    using PointX = damp::conditional_t<constant, ConstMatrix<Matrices::kPointX>, ColVec<Matrices::kPointX.rows(), T>>;

    /** @brief u_op: a constant, its zeros no code, or a member, which set_gains moves. */
    using PointU = damp::conditional_t<constant, ConstMatrix<Matrices::kPointU>, ColVec<Matrices::kPointU.rows(), T>>;
};

/** @brief Where an OutputInverse keeps its maps: in the object, any value at run time; with @p OP (the InversePlant its point is of) the operating point, members. */
template<size_t NX, size_t NU, size_t NP, typename T, auto OP = false>
struct HeldOutputInverse {
    static constexpr bool   constant = false;                ///< The matrices are members
    static constexpr bool   point = inverse_about_point<OP>; ///< The inverse runs about an operating point
    static constexpr auto   about = OP;                      ///< The point parameter itself
    static constexpr size_t ND = NU * (NP - 1);              ///< Preview steps, stacked
    using x_hold = Matrix<NX, NU, T>;                        ///< x* per unit y*ₖ
    using u_hold = Matrix<NU, NU, T>;                        ///< u* per unit y*ₖ
    using x_preview = Matrix<NX, ND, T>;                     ///< x* per unit preview step
    using u_preview = Matrix<NU, ND, T>;                     ///< u* per unit preview step
    using zero_dynamics = Matrix<NX, NX, T>;                 ///< The stable zero dynamics
    using zero_preview = Matrix<NX, ND, T>;                  ///< Their input per unit preview step
    using u_zero = Matrix<NU, NX, T>;                        ///< u* per unit zero-dynamics state
    using PointX = ColVec<NX, T>;                            ///< x_op on the model
    using PointU = ColVec<NU, T>;                            ///< u_op
    using PointY = ColVec<NU, T>;                            ///< y_op on the controlled outputs
};

/** @brief A `constexpr` OutputInverse design's maps in the runtime's scalar: what the stores of its Law and its ::Tunable take their structure from. */
template<const auto& Res, typename T>
struct OutputInverseMatrices {
    // the design and its point
    static constexpr auto design = damp::as<T>(Res);                            ///< The design, in the runtime's scalar
    static constexpr bool kPoint = damp::remove_cvref_t<decltype(Res)>::kPoint; ///< The design runs about an operating point
    static constexpr auto kAbout = damp::remove_cvref_t<decltype(Res)>::kAbout; ///< The design's point parameter

    // the maps
    static constexpr auto kx_hold = design.x_hold;               ///< x* per unit y*ₖ
    static constexpr auto ku_hold = design.u_hold;               ///< u* per unit y*ₖ
    static constexpr auto kx_preview = design.x_preview;         ///< x* per unit preview step
    static constexpr auto ku_preview = design.u_preview;         ///< u* per unit preview step
    static constexpr auto kzero_dynamics = design.zero_dynamics; ///< The stable zero dynamics
    static constexpr auto kzero_preview = design.zero_preview;   ///< Their input per unit preview step
    static constexpr auto ku_zero = design.u_zero;               ///< u* per unit zero-dynamics state

    // the sizes
    static constexpr size_t NX = decltype(kx_hold)::rows(); ///< States of the model
    static constexpr size_t NU = decltype(ku_hold)::rows(); ///< Inputs

    // the operating point
    static constexpr auto kPointX = [] {
        if constexpr (kPoint) {
            return Matrix<NX, 1, T>(design.operating_point.x);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< x_op on the model (empty without a point)
    static constexpr auto kPointU = [] {
        if constexpr (kPoint) {
            return Matrix<NU, 1, T>(design.operating_point.u);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< u_op (empty without a point)
    static constexpr auto kPointY = [] {
        if constexpr (kPoint) {
            return Matrix<NU, 1, T>(design.operating_point.y);
        } else {
            return Matrix<0, 1, T>{};
        }
    }(); ///< y_op on the controlled outputs (empty without a point)
};

/** @brief An OutputInverse's maps on a `constexpr` design's nonzeros: its Law<kRes, T>'s store, constants of the type, or its ::Tunable's, members. */
template<const auto& Res, typename T, Storage Where>
struct OutputInverseStore : OutputInverseMatrices<Res, T> {
    using Matrices = OutputInverseMatrices<Res, T>; ///< The design's maps

    static constexpr bool constant = Where == Storage::constants; ///< The maps are constants of the type
    static constexpr bool point = Matrices::kPoint;               ///< The inverse runs about an operating point
    static constexpr auto about = Matrices::kAbout;               ///< The design's point parameter

    using x_hold = OnDesign<Matrices::kx_hold, Where>;               ///< x* per unit y*ₖ
    using u_hold = OnDesign<Matrices::ku_hold, Where>;               ///< u* per unit y*ₖ
    using x_preview = OnDesign<Matrices::kx_preview, Where>;         ///< x* per unit preview step
    using u_preview = OnDesign<Matrices::ku_preview, Where>;         ///< u* per unit preview step
    using zero_dynamics = OnDesign<Matrices::kzero_dynamics, Where>; ///< The stable zero dynamics
    using zero_preview = OnDesign<Matrices::kzero_preview, Where>;   ///< Their input per unit preview step
    using u_zero = OnDesign<Matrices::ku_zero, Where>;               ///< u* per unit zero-dynamics state

    /** @brief x_op on the model: a constant, its zeros no code, or a member, which set_gains moves. */
    using PointX = damp::conditional_t<constant, ConstMatrix<Matrices::kPointX>, ColVec<Matrices::kPointX.rows(), T>>;

    /** @brief u_op: a constant, its zeros no code, or a member, which set_gains moves. */
    using PointU = damp::conditional_t<constant, ConstMatrix<Matrices::kPointU>, ColVec<Matrices::kPointU.rows(), T>>;

    /** @brief y_op on the controlled outputs: a constant, its zeros no code, or a member, which set_gains moves. */
    using PointY = damp::conditional_t<constant, ConstMatrix<Matrices::kPointY>, ColVec<Matrices::kPointY.rows(), T>>;
};

} // namespace detail

/**
 * @brief Runs a plant-inversion feedforward: the input that moves the model from one state
 *        reference to the next.
 *
 * Runs a design of `design::state_feedforward`. Each tick takes the state reference now and one
 * sample ahead, and costs two matrix–vector products. It holds no state.
 * `StateFeedforward ff{res.as<float>()}` deduces the type from the result, and `Law<kRes, float>`
 * names it for a struct member.
 *
 * @code
 * // cart, kTs, kFf, and kLqr as on design::state_feedforward's page
 * static constinit StateFeedforward ff{kFf.as<float>()};
 * static constinit Law<kLqr, float> law;
 *
 * // Each tick, along a planned trajectory: u* is the regulator's u_ref
 * float cart_tick(const ColVec<2, float>& x_ref, const ColVec<2, float>& x_ref_next, const ColVec<2, float>& x) {
 *     const auto u_ref = ff.control(x_ref, x_ref_next); // x_ref_next is one sample ahead
 *     return law.step(x_ref, u_ref, x);
 * }
 * @endcode
 *
 * With an `InputDelay`, `x*` is the model's state: the plant's, then the delay states. An LQ law or
 * an MPC designed with the same `InputDelay` takes the whole of it as its `x_ref`.
 *
 * About an operating point (a design on a linearization, or with an `OperatingPoint` option), `x*`
 * and `u*` are absolute.
 *
 * A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()`
 * false, and `control()` returns 0.
 *
 * @par Algorithm
 * @f[
 *   u^\star_k = B^+ (x^\star_{k+1} - x^\star_k) - B^+ (A - I)\, x^\star_k .
 * @f]
 * About an operating point, the second product takes @f$ x^\star_k - x_{op} @f$, and @f$ u_{op} @f$
 * is added to the result.
 *
 * @tparam NX    States of the model: the plant's, then NU per period of an InputDelay
 * @tparam NU    Inputs
 * @tparam T     Scalar type
 * @tparam Store Where the maps live: in the object, dense (the default), or on a `constexpr`
 *               design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it
 */
template<size_t NX, size_t NU, typename T = float, typename Store = detail::HeldFeedforward<NX, NU, T>>
struct StateFeedforward {
    using Command = detail::command_t<NU, T>; ///< What control returns: a number on a plant with one input, else a ColVec<NU, T>

    /** @brief The operating point as the store holds it: columns that are members, or constants of the type whose zeros are no code. */
    struct HeldPoint {
        [[no_unique_address]] Store::PointX x{}; ///< x_op on the model
        [[no_unique_address]] Store::PointU u{}; ///< u_op
    };
    using Point = detail::maybe<Store::point, HeldPoint, detail::InverseSlot::inverse_offset>; ///< The operating point, where the design took one

    // ---- members ------------------------------------------------------------------------

    // The differences from the point are formed before a map multiplies them (detail::formed), so no
    // term is rounded at the point's size but the input returned.

    [[no_unique_address]] Store::B_pinv B_pinv{}; ///< B⁺: u* per unit state step
    [[no_unique_address]] Store::drift  drift{};  ///< B⁺(A − I): u* per unit state
    [[no_unique_address]] Point         point{};  ///< The operating point x* and u* are absolute about (a design that took one)

private:
    /** @brief A design it runs; always true, in no storage, on a `constexpr` design's Law. */
    [[no_unique_address]] detail::Validity<Store::constant ? detail::Checked::where_declared : detail::Checked::at_run_time> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a feedforward with no design: `valid()` is false and `control()` returns 0, until a design is assigned or `set_gains` installs one. */
    constexpr StateFeedforward() = default;

    /**
     * @brief Runs a design of `design::state_feedforward`, in any scalar.
     *
     * A failed design does not compile when it is constant-evaluated. At run time it leaves
     * `valid()` false. A `Law<kRes, T>` reads the maps from its type instead.
     */
    template<typename U, auto OP>
    constexpr StateFeedforward(const design::StateFeedforwardResult<NX, NU, U, OP>& result) { // NOLINT
        static_assert(
            detail::same_inverse_about<OP, Store::about>(),
            "This feedforward runs about a point exactly when its design took one, of the same plant: let it deduce, StateFeedforward ff{res}, or name "
            "Law<kRes, T>."
        );
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if constexpr (!Store::constant && detail::same_inverse_about<OP, Store::about>()) {
            if (damp::is_constant_evaluated() || admits(result)) { // a map the store has no place for does not compile when constant-evaluated
                install(result);
                valid_ = admits(result);
            }
        }
    }

    /**
     * @brief Returns whether it has a design it runs.
     *
     * False when default-constructed, until a design is assigned or `set_gains` installs one, and
     * when built from a design it refuses: one that failed, or with an entry that is not finite. It
     * then returns 0.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Returns the input that moves the model from @p x_ref to @p x_ref_next in one sample.
     *
     * Where no input does so exactly, it is the least-squares one.
     *
     * @param x_ref      State reference now, x*ₖ (absolute about an operating point)
     * @param x_ref_next State reference one sample ahead, x*ₖ₊₁
     * @return The input u*, for a law's `u_ref`: a number on a plant with one input, else a ColVec;
     *         absolute about an operating point
     */
    [[nodiscard]] constexpr Command control(const ColVec<NX, T>& x_ref, const ColVec<NX, T>& x_ref_next) const {
        ColVec<NU, T> u((B_pinv * ColVec<NX, T>(x_ref_next - x_ref)) - (drift * about_point(x_ref)));
        if constexpr (Store::point) {
            u = detail::plus_column(detail::formed(u), point.u); // the deviation's input, then u_op: u* absolute, rounded once
        }
        if constexpr (NU == 1) {
            return u(0);
        } else {
            return u;
        }
    }

    // ---- gains --------------------------------------------------------------------------

    /**
     * @brief Installs a redesign of the same shape, with its operating point.
     *
     * For a plant re-identified at run time. Refused (false, nothing changed) for a failed design,
     * an entry that is not finite, and on a `Law<kRes, T>::Tunable` for a nonzero where its design
     * has an exact 0. A `Law<kRes, T>` has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     *
     * @param result The redesign, in any scalar.
     * @return Whether it was installed.
     */
    template<typename U>
        requires(!Store::constant)
    [[nodiscard]] constexpr bool set_gains(const design::StateFeedforwardResult<NX, NU, U, Store::about>& result) {
        if (!admits(result)) {
            return false;
        }
        install(result);
        valid_ = true;
        return true;
    }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief Returns the operating point the maps run about, the plant's `.x` and `.u`.
     *
     * Present on a design that took a point. The point's y is not read, and is left empty.
     */
    [[nodiscard]] constexpr auto operating_point() const
        requires(Store::point)
    {
        constexpr detail::InversePlant plant = Store::about;
        return design::OperatingPoint<plant.states, NU, 0, T>{detail::leading<plant.states>(ColVec<NX, T>(detail::dense_of(point.x))), detail::dense_of(point.u), {}};
    }

    /**
     * @brief Moves the operating point to the plant's point @p op and keeps the maps.
     *
     * A field left out is 0, and the point's y is not read. Each input delay state goes to the
     * point's u. Refused (false, nothing changed) for an entry that is not finite, and on a
     * feedforward that is not `valid()`. Absent on a `Law<kRes, T>`, whose point is a constant of
     * the type, and on a design that took no point.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     *
     * @param op The plant's operating point, in any scalar.
     * @return Whether the point was moved.
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(Store::point && !Store::constant)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        constexpr detail::InversePlant plant = Store::about;
        static_assert(
            (GX == 0 || GX == plant.states) && (GU == 0 || GU == NU) && (GY == 0 || GY == plant.outputs),
            "The point is the plant's: .x one entry per state, .u one per input, .y one per output."
        );
        const auto on_model = detail::filter_point<NX, NU>(damp::as<T>(op), detail::PointPlant{.states = plant.states, .inputs = plant.inputs, .input_delays = plant.input_delays});
        if (!valid_ || !detail::point_finite(design::OperatingPoint<NX, NU, 0, T>{on_model.x, on_model.u, {}})) { // y is not read
            return false;
        }
        point.x = on_model.x;
        point.u = on_model.u;
        return true;
    }

private:
    // ---- installing a design ------------------------------------------------------------

    /** @brief Whether @p result is a design the stores can hold: it succeeded, every entry is finite, and each map fits its store. */
    template<typename U, auto OP>
    [[nodiscard]] static constexpr bool admits(const design::StateFeedforwardResult<NX, NU, U, OP>& result) {
        bool fits = detail::store_admits<typename Store::B_pinv>(damp::as<T>(result.B_pinv)) && detail::store_admits<typename Store::drift>(damp::as<T>(result.drift));
        if constexpr (Store::point) {
            fits = fits && detail::point_finite(damp::as<T>(result.operating_point));
        }
        return result.success && fits;
    }

    /** @brief @p result's maps into the stores. */
    template<typename U, auto OP>
    constexpr void install(const design::StateFeedforwardResult<NX, NU, U, OP>& result)
        requires(!Store::constant)
    {
        B_pinv = typename Store::B_pinv(damp::as<T>(result.B_pinv));
        drift = typename Store::drift(damp::as<T>(result.drift));
        if constexpr (Store::point) {
            point.x = damp::as<T>(result.operating_point.x);
            point.u = damp::as<T>(result.operating_point.u);
        }
    }

    // ---- the tick: the point ------------------------------------------------------------

    /** @brief @p x_ref about the operating point: less x_op, formed before B⁺(A − I) multiplies it (detail::formed); @p x_ref itself (no copy) without a point. */
    [[nodiscard]] constexpr decltype(auto) about_point(const ColVec<NX, T>& x_ref) const {
        if constexpr (Store::point) {
            return detail::formed(detail::minus_column(x_ref, point.x));
        } else {
            return (x_ref);
        }
    }
};

/** @brief Deduce the feedforward from its design, keeping the result's scalar and its point: StateFeedforward ff{res.as<float>()}. */
template<size_t NX, size_t NU, typename T, auto OP>
StateFeedforward(const design::StateFeedforwardResult<NX, NU, T, OP>&) -> StateFeedforward<NX, NU, T, detail::HeldFeedforward<NX, NU, T, OP>>;

/** @brief Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it. */
template<size_t NX, size_t NU, typename T>
struct TargetPoint {
    ColVec<NX, T> x{}; ///< x*
    ColVec<NU, T> u{}; ///< u*
};

/**
 * @brief Runs a stable inverse of a model: the state and the input that make its outputs follow a
 *        reference over a preview.
 *
 * Runs a design of `design::output_inverse`. Each tick takes the reference `y*` of the controlled
 * outputs, now and at `NP − 1` samples ahead, and returns `x*` and `u*`: the state and the input
 * now of the model's trajectory through it. A law takes them as its `x_ref` and `u_ref`. A tick
 * costs seven matrix–vector products.
 *
 * @code
 * // lags, kTs, kInverse, and kLqr as on design::output_inverse's page
 * static constinit OutputInverse inverse{kInverse.as<float>()};
 * static constinit Law<kLqr, float> law;
 *
 * // Each tick: x* and u* of the trajectory through the preview, a regulator's x_ref and u_ref
 * float lag_tick(const decltype(inverse)::Preview& preview, const ColVec<2, float>& x) {
 *     const auto p = inverse.step(preview); // preview[j] is y* j samples ahead, preview[0] now
 *     return law.step(p.x, p.u, x);
 * }
 * @endcode
 *
 * Give `x*` and `u*` to a regulator, whose `x_ref` and `u_ref` are the trajectory itself. A law
 * that takes `y_ref` reads them as a difference from its own target instead.
 *
 * @par Preview
 * Move the preview on by one sample each tick. The zero dynamics of the model are a state of the
 * runtime. They start at rest, and `reset()` returns them there, so start with a reference that is
 * constant over the whole first preview. With a zero outside the unit circle, a step that is
 * already `n` samples ahead in the first preview is missed as by a preview of `n + 1` samples
 * (`OutputInverseResult::output_miss`).
 *
 * @par Input delay
 * With an `InputDelay`, `x*` is the model's state: the plant's, then the delay states. An LQ law or
 * an MPC designed with the same `InputDelay` takes the whole `p.x` as its `x_ref`, so it follows the
 * trajectory exactly in a transient too.
 *
 * @par Operating point
 * About an operating point (a design on a linearization, or with an `OperatingPoint` option), `y*`,
 * `x*`, and `u*` are absolute, as a regulator about that point takes `x_ref` and `u_ref`. Beside
 * `y_ref`, a law takes them as a difference from its target.
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()`
 * false, and `step()` returns 0.
 *
 * @par Algorithm
 * With @f$ d_l = y^\star_{k+l} - y^\star_k @f$ the preview's steps, stacked for
 * @f$ l = 1 \ldots NP - 1 @f$, and @f$ s @f$ the state of the zero dynamics,
 * @f[
 *   x^\star_k = X_h y^\star_k + X_p d + s_k,\qquad
 *   u^\star_k = U_h y^\star_k + U_p d + U_s s_k,\qquad
 *   s_{k+1} = S s_k + S_p d .
 * @f]
 * About an operating point, the maps take @f$ y^\star_k - y_{op} @f$, and @f$ x_{op} @f$ and
 * @f$ u_{op} @f$ are added to the results.
 *
 * @tparam NX    States of the model: the plant's, then NU per period of an InputDelay
 * @tparam NU    Inputs, and as many controlled outputs
 * @tparam NP    Samples in the preview: the reference now and NP − 1 ahead
 * @tparam T     Scalar type
 * @tparam Store Where the maps live: in the object, dense (the default), or on a `constexpr`
 *               design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it
 */
template<size_t NX, size_t NU, size_t NP, typename T = float, typename Store = detail::HeldOutputInverse<NX, NU, NP, T>>
struct OutputInverse {
    static constexpr size_t ND = NU * (NP - 1);     ///< Preview steps, stacked
    using Preview = damp::array<ColVec<NU, T>, NP>; ///< y*ₖ … y*ₖ₊NP₋₁: preview[0] is now

    /** @brief No controlled outputs kept: a `constexpr` design's Law has no set_operating_point. */
    struct NoTracked {};
    /** @brief The operating point as the store holds it: columns that are members, or constants of the type whose zeros are no code. */
    struct HeldPoint {
        [[no_unique_address]] Store::PointX x{}; ///< x_op on the model
        [[no_unique_address]] Store::PointU u{}; ///< u_op
        [[no_unique_address]] Store::PointY y{}; ///< y_op on the controlled outputs

        /** @brief The controlled outputs among the plant's, for set_operating_point (none on a `constexpr` design's Law). */
        [[no_unique_address]] damp::conditional_t<Store::constant, NoTracked, damp::array<size_t, NU>> tracked_outputs{};
    };
    using Point = detail::maybe<Store::point, HeldPoint, detail::InverseSlot::inverse_offset>; ///< The operating point, where the design took one

    // ---- members ------------------------------------------------------------------------

    [[no_unique_address]] Store::x_hold        x_hold{};              ///< x* per unit y*ₖ
    [[no_unique_address]] Store::u_hold        u_hold{};              ///< u* per unit y*ₖ
    [[no_unique_address]] Store::x_preview     x_preview{};           ///< x* per unit preview step
    [[no_unique_address]] Store::u_preview     u_preview{};           ///< u* per unit preview step
    [[no_unique_address]] Store::zero_dynamics zero_dynamics{};       ///< The stable zero dynamics
    [[no_unique_address]] Store::zero_preview  zero_preview{};        ///< Their input per unit preview step
    [[no_unique_address]] Store::u_zero        u_zero{};              ///< u* per unit zero-dynamics state
    [[no_unique_address]] Point                point{};               ///< The operating point y*, x*, and u* are absolute about (a design that took one)
    ColVec<NX, T>                              zero_dynamics_state{}; ///< The stable zero dynamics' state (0 at rest)

private:
    /** @brief A design it runs; always true, in no storage, on a `constexpr` design's Law. */
    [[no_unique_address]] detail::Validity<Store::constant ? detail::Checked::where_declared : detail::Checked::at_run_time> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an inverse with no design: `valid()` is false and `step()` returns 0, until a design is assigned or `set_gains` installs one. */
    constexpr OutputInverse() = default;

    /**
     * @brief Runs a design of `design::output_inverse`, in any scalar.
     *
     * A failed design does not compile when it is constant-evaluated. At run time it leaves
     * `valid()` false. A `Law<kRes, T>` reads the maps from its type instead.
     */
    template<typename U, auto OP>
    constexpr OutputInverse(const design::OutputInverseResult<NX, NU, NP, U, OP>& result) { // NOLINT
        static_assert(
            detail::same_inverse_about<OP, Store::about>(),
            "This inverse runs about a point exactly when its design took one, of the same plant: let it deduce, OutputInverse inverse{res}, or name "
            "Law<kRes, T>."
        );
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if constexpr (!Store::constant && detail::same_inverse_about<OP, Store::about>()) {
            if (damp::is_constant_evaluated() || admits(result)) { // a map the store has no place for does not compile when constant-evaluated
                install(result);
                valid_ = admits(result);
            }
        }
    }

    /**
     * @brief Returns whether it has a design it runs.
     *
     * False when default-constructed, until a design is assigned or `set_gains` installs one, and
     * when built from a design it refuses: one that failed, or with an entry that is not finite. It
     * then returns 0.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Returns the state and the input of the trajectory now, then moves the zero dynamics on
     *        by one sample.
     *
     * @param y_ref Preview of the controlled outputs' reference, a `Preview` of NP `ColVec`s: entry j
     *              at j samples ahead and entry 0 now (absolute about an operating point)
     * @return x* and u* now, as the `.x` and `.u` of a `TargetPoint`, absolute about an operating
     *         point
     */
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> step(const Preview& y_ref) {
        ColVec<ND, T> steps{};
        for (size_t l = 1; l < NP; ++l) {
            for (size_t i = 0; i < NU; ++i) {
                steps((NU * (l - 1)) + i) = y_ref[l](i) - y_ref[0](i);
            }
        }
        TargetPoint<NX, NU, T> p{};
        if constexpr (Store::point) {
            // the reference now less the controlled outputs' y_op, formed before the maps multiply it
            const ColVec<NU, T> now = detail::formed(detail::minus_column(y_ref[0], point.y));
            p.x = ColVec<NX, T>((x_hold * now) + (x_preview * steps) + zero_dynamics_state);
            p.u = ColVec<NU, T>((u_hold * now) + (u_preview * steps) + (u_zero * zero_dynamics_state));
            p.x = detail::plus_column(detail::formed(p.x), point.x); // the deviation's trajectory, then the point: x* and u* absolute, rounded once
            p.u = detail::plus_column(detail::formed(p.u), point.u);
        } else {
            p.x = ColVec<NX, T>((x_hold * y_ref[0]) + (x_preview * steps) + zero_dynamics_state);
            p.u = ColVec<NU, T>((u_hold * y_ref[0]) + (u_preview * steps) + (u_zero * zero_dynamics_state));
        }
        zero_dynamics_state = ColVec<NX, T>((zero_dynamics * zero_dynamics_state) + (zero_preview * steps));
        return p;
    }

    /** @brief Returns the zero dynamics to rest. */
    constexpr void reset() { zero_dynamics_state = ColVec<NX, T>{}; }

    // ---- gains --------------------------------------------------------------------------

    /**
     * @brief Installs a redesign of the same shape, with its operating point, and keeps the state
     *        of the zero dynamics.
     *
     * For a plant re-identified at run time. Refused (false, nothing changed) for a failed design,
     * an entry that is not finite, and on a `Law<kRes, T>::Tunable` for a nonzero where its design
     * has an exact 0. A `Law<kRes, T>` has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     *
     * @param result The redesign, in any scalar.
     * @return Whether it was installed.
     */
    template<typename U>
        requires(!Store::constant)
    [[nodiscard]] constexpr bool set_gains(const design::OutputInverseResult<NX, NU, NP, U, Store::about>& result) {
        if (!admits(result)) {
            return false;
        }
        install(result);
        valid_ = true;
        return true;
    }

    // ---- operating point ----------------------------------------------------------------

    /**
     * @brief Returns the operating point the maps run about, the plant's `.x` and `.u`.
     *
     * Present on a design that took a point. The y of the controlled outputs there is `point.y`.
     */
    [[nodiscard]] constexpr auto operating_point() const
        requires(Store::point)
    {
        constexpr detail::InversePlant plant = Store::about;
        return design::OperatingPoint<plant.states, NU, 0, T>{detail::leading<plant.states>(ColVec<NX, T>(detail::dense_of(point.x))), detail::dense_of(point.u), {}};
    }

    /**
     * @brief Moves the operating point to the plant's point @p op and keeps the maps and the state
     *        of the zero dynamics.
     *
     * `.x` and `.u` left out are 0. The inverse reads the point's y, so a point without `.y` does
     * not compile. Each input delay state goes to the point's u. Refused (false, nothing changed)
     * for an entry that is not finite, and on an inverse that is not `valid()`. Absent on a
     * `Law<kRes, T>`, whose point is a constant of the type, and on a design that took no point.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     *
     * @param op The plant's operating point, in any scalar.
     * @return Whether the point was moved.
     */
    template<size_t GX, size_t GU, size_t GY, typename U>
        requires(Store::point && !Store::constant)
    [[nodiscard]] constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op) {
        constexpr detail::InversePlant plant = Store::about;
        static_assert(
            (GX == 0 || GX == plant.states) && (GU == 0 || GU == NU) && (GY == 0 || GY == plant.outputs),
            "The point is the plant's: .x one entry per state, .u one per input, .y one per output."
        );
        static_assert(GY == plant.outputs, "An output inverse reads the point's y, its reference's offset: give .y, as linearize's point holds it.");
        const auto on_model = detail::filter_point<NX, NU>(damp::as<T>(op), detail::PointPlant{.states = plant.states, .inputs = plant.inputs, .input_delays = plant.input_delays});
        if (!valid_ || !detail::point_finite(on_model)) {
            return false;
        }
        point.x = on_model.x;
        point.u = on_model.u;
        for (size_t i = 0; i < NU; ++i) {
            point.y(i) = on_model.y(point.tracked_outputs[i]); // the controlled outputs' y_op
        }
        return true;
    }

private:
    // ---- installing a design ------------------------------------------------------------

    /** @brief Whether @p result is a design the stores can hold: it succeeded, every entry is finite, and each map fits its store. */
    template<typename U, auto OP>
    [[nodiscard]] static constexpr bool admits(const design::OutputInverseResult<NX, NU, NP, U, OP>& result) {
        bool fits = detail::store_admits<typename Store::x_hold>(damp::as<T>(result.x_hold)) && detail::store_admits<typename Store::u_hold>(damp::as<T>(result.u_hold))
                 && detail::store_admits<typename Store::x_preview>(damp::as<T>(result.x_preview)) && detail::store_admits<typename Store::u_preview>(damp::as<T>(result.u_preview))
                 && detail::store_admits<typename Store::zero_dynamics>(damp::as<T>(result.zero_dynamics))
                 && detail::store_admits<typename Store::zero_preview>(damp::as<T>(result.zero_preview))
                 && detail::store_admits<typename Store::u_zero>(damp::as<T>(result.u_zero));
        if constexpr (Store::point) {
            fits = fits && detail::point_finite(damp::as<T>(result.operating_point));
        }
        return result.success && fits;
    }

    /** @brief @p result's maps into the stores. */
    template<typename U, auto OP>
    constexpr void install(const design::OutputInverseResult<NX, NU, NP, U, OP>& result)
        requires(!Store::constant)
    {
        x_hold = typename Store::x_hold(damp::as<T>(result.x_hold));
        u_hold = typename Store::u_hold(damp::as<T>(result.u_hold));
        x_preview = typename Store::x_preview(damp::as<T>(result.x_preview));
        u_preview = typename Store::u_preview(damp::as<T>(result.u_preview));
        zero_dynamics = typename Store::zero_dynamics(damp::as<T>(result.zero_dynamics));
        zero_preview = typename Store::zero_preview(damp::as<T>(result.zero_preview));
        u_zero = typename Store::u_zero(damp::as<T>(result.u_zero));
        if constexpr (Store::point) {
            point.x = damp::as<T>(result.operating_point.x);
            point.u = damp::as<T>(result.operating_point.u);
            point.y = damp::as<T>(result.operating_point.y);
            point.tracked_outputs = result.tracked_outputs;
        }
    }
};

/** @brief Deduce the inverse from its design, keeping the result's scalar and its point: OutputInverse inverse{res.as<float>()}. */
template<size_t NX, size_t NU, size_t NP, typename T, auto OP>
OutputInverse(const design::OutputInverseResult<NX, NU, NP, T, OP>&) -> OutputInverse<NX, NU, NP, T, detail::HeldOutputInverse<NX, NU, NP, T, OP>>;

namespace detail {

/** @brief design::state_feedforward deploys as StateFeedforward, about the design's point where it took one, on the nonzeros of its maps; ::Tunable's set_gains(res) replaces them within that structure. */
template<size_t NX, size_t NU, typename U, auto OP>
struct law_family<design::StateFeedforwardResult<NX, NU, U, OP>> {
    template<const auto& Res, typename T>
    using dense = StateFeedforward<NX, NU, T, HeldFeedforward<NX, NU, T, OP>>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = StateFeedforward<NX, NU, T, FeedforwardStore<Res, T, Storage::members>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = StateFeedforward<NX, NU, T, FeedforwardStore<Res, T, Storage::constants>>; ///< On the design's nonzeros, as constants of the type
};

/** @brief design::output_inverse deploys as OutputInverse, as design::state_feedforward as its runtime. */
template<size_t NX, size_t NU, size_t NP, typename U, auto OP>
struct law_family<design::OutputInverseResult<NX, NU, NP, U, OP>> {
    template<const auto& Res, typename T>
    using dense = OutputInverse<NX, NU, NP, T, HeldOutputInverse<NX, NU, NP, T, OP>>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = OutputInverse<NX, NU, NP, T, OutputInverseStore<Res, T, Storage::members>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = OutputInverse<NX, NU, NP, T, OutputInverseStore<Res, T, Storage::constants>>; ///< On the design's nonzeros, as constants of the type
};

} // namespace detail

} // namespace damp
