// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file linearization.hpp
 * @brief Nonlinear model linearization (design-time)
 *
 * @defgroup linearization Nonlinear Model Linearization
 * @brief Jacobian linearization of a Dynamics / Measurement model to continuous A/B/C/D at an operating point
 *
 * Linearizes the continuous model of concepts.hpp,
 *
 *   ẋ = f(x, u)   (Dynamics)
 *   y = h(x, u)   (Measurement)
 *
 * around an operating point (x_op, u_op), an OperatingPoint option, the origin without one,
 * returning the Jacobians
 *
 *   A = ∂f/∂x,  B = ∂f/∂u,  C = ∂h/∂x,  D = ∂h/∂u
 *
 * from the model's own jacobian(x, u) when it has one (AnalyticDynamics, AnalyticMeasurement),
 * else by central differences. The same f and h are the model of ExtendedKalmanFilter and
 * UnscentedKalmanFilter and the plant of the continuous sim::simulate* functions; design::trim
 * (trim.hpp) finds the point.
 *
 * The Jacobians are valid at any point, and the result keeps what they leave out: its drift,
 * ẋ = f(x_op, u_op), which is 0 at an equilibrium. A design that builds a law or a filter about the
 * point reads it, and refuses a point that is not at rest (DesignStatus::not_at_rest), to the
 * rounding of ẋ's terms or a RestTolerance the linearization was given. Without an
 * OperatingPoint the result is about no point, and a design on it is the plain design on its
 * Jacobians, whose law holds no point and pays for none.
 *
 * Primary API: @c damp::design::linearize (same pattern as @c design::pid, @c design::state_feedback).
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

/**
 * @struct JacobianStep
 * @brief Sets the relative step of the central-difference Jacobians of a linearization or a trim,
 *        hᵢ = ε·max(|pᵢ|, 1).
 *
 * `JacobianStep{1e-6}`. Left out, ∛eps of the design's scalar, which balances the O(h²)
 * truncation error of a central difference against round-off. A Jacobian the model supplies
 * (its jacobian(x, u)) takes no step. The design refuses an ε that is not finite and positive with
 * invalid_parameter.
 */
template<typename T = double>
struct JacobianStep {
    using option_kind = kind::JacobianStep;         ///< Its kind of design option
    T epsilon = detail::default_jacobian_step<T>(); ///< ε, the step relative to max(|pᵢ|, 1) (finite, > 0)
};

/**
 * @struct RestTolerance
 * @brief Accepts a drift ẋ within the tolerance given as rest, per state, and an output within its
 *        tolerance of 0 or of a trim's target, per output.
 *
 * Without one, a point is at rest where each |ẋᵢ| is within the rounding of the terms that form
 * it, a bound relative to their size at the point (LinearizationResult::at_rest), and a trim
 * certifies its point against half that bound. Terms of f that cancel at the point and depend on
 * neither x nor u (two large constants, a function saturated there, a table's step) are not in
 * that bound, and round by more: a true equilibrium of such a model is refused with not_at_rest,
 * and its trim is not_converged. A RestTolerance states how much drift is rest: the point passes
 * where |ẋᵢ| ≤ max(the bound, `drift[i]`), and so with each output against `output[i]`. It only
 * widens the bound: an entry below it, or 0, changes nothing.
 *
 * The entries are absolute, in ẋ's units (x's per second) and in y's, written flat with the count
 * from the braces as an OperatingPoint's fields are: `RestTolerance{.drift = {1e-6, 1e-6}}` for two
 * states, `RestTolerance{.drift = {}, .output = {1e-3}}` for one output alone, or ColVecs in hand.
 * A field left out is 0: the bound alone. A .drift of another count than the model's states, or an
 * .output of another count than its outputs (none on a trim without a measurement), does not
 * compile. The design refuses an entry that is negative or not finite with invalid_parameter.
 *
 * A tolerance is a statement about the model, as an OperatingPoint beside a StateSpace is: a law or
 * a filter about the point holds what it lets through as rest. Size it to what the model's own
 * evaluation rounds by, not to what the loop can bear.
 *
 * @code
 * // ẋ = (c + p) − c − x with c = 1e8: x = p rests, but c + p rounds at c's resolution, 1.5e-8 in double
 * const auto lin = design::linearize(f, design::OperatingPoint{.x = {0.3}, .u = {0.0}}, design::RestTolerance{.drift = {1e-7}});
 * @endcode
 *
 * @note Compare with MATLAB®'s findop and python-control's find_operating_point, which take only
 *       their solvers' stopping tolerances (optimset's, scipy.optimize.root's), and with Drake's
 *       Linearize, whose equilibrium_check_tolerance is one absolute bound on every entry of ẋ
 *       (1e-6 by default) and its only test. Here the bound relative to ẋ's terms stays, and the
 *       tolerance widens it, per state.
 *
 * @tparam NX States given a tolerance (0: none)
 * @tparam NY Outputs given a tolerance (0: none)
 * @tparam T  Scalar type (float or double)
 */
template<size_t NX = 0, size_t NY = 0, typename T = double>
    requires damp::is_floating_point_v<T>
struct RestTolerance {
    using option_kind = kind::RestTolerance; ///< Its kind of design option
    using scalar = T;                        ///< The scalar of its entries

    static constexpr size_t states = NX;  ///< States given a tolerance (0: none)
    static constexpr size_t outputs = NY; ///< Outputs given a tolerance (0: none)

    ColVec<NX, T> drift{};  ///< The largest |ẋᵢ| taken for rest, per state, in x's units per second (finite, ≥ 0); left out, 0: the rounding bound alone
    ColVec<NY, T> output{}; ///< The largest |yᵢ| taken for 0 at the origin, and |yᵢ − targetᵢ| for a trim's target met, per output, in y's units (finite, ≥ 0); left out, 0: the rounding bound alone

    /** @brief The same tolerances in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr RestTolerance<NX, NY, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

// From braces, `RestTolerance{.drift = {…}, .output = {…}}`, and from ColVecs in hand, as an
// OperatingPoint's guides take its fields: by position, one guide per list of fields in use, a
// field left out ahead of a given one written `{}`. The first field given gives the scalar.

/** @brief Sizes and scalar from the braces: the drift's. */
template<size_t NX, typename SX>
RestTolerance(const SX (&)[NX]) -> RestTolerance<NX, 0, detail::literal_scalar_t<SX>>;

/** @brief Sizes and scalar from the braces: the drift's and the outputs'. */
template<size_t NX, size_t NY, typename SX, typename SY>
RestTolerance(const SX (&)[NX], const SY (&)[NY]) -> RestTolerance<NX, NY, detail::literal_scalar_t<SX>>;

/** @brief Sizes and scalar from the braces: the outputs', with `.drift = {}`. */
template<size_t NY, typename SY>
RestTolerance(detail::NotGiven, const SY (&)[NY]) -> RestTolerance<0, NY, detail::literal_scalar_t<SY>>;

/** @brief Sizes and scalar from ColVecs: the drift's. */
template<size_t NX, typename T>
RestTolerance(Matrix<NX, 1, T>) -> RestTolerance<NX, 0, T>;

/** @brief Sizes and scalar from ColVecs: the drift's and the outputs'. */
template<size_t NX, size_t NY, typename T>
RestTolerance(Matrix<NX, 1, T>, Matrix<NY, 1, T>) -> RestTolerance<NX, NY, T>;

/** @brief Sizes and scalar from ColVecs: the outputs', with `.drift = {}`. */
template<size_t NY, typename T>
RestTolerance(detail::NotGiven, Matrix<NY, 1, T>) -> RestTolerance<0, NY, T>;

namespace detail {

/** @brief The options design::linearize takes: the point, the central-difference step and the tolerance on rest. */
using linearize_options = option_set<kind::OperatingPoint, kind::JacobianStep, kind::RestTolerance>;

/** @brief The outputs y = h(x, u) a Measurement returns at x ∈ ℝᴺˣ, u ∈ ℝᴺᵘ in T: the rows of its column, 1 for a scalar. */
template<typename H, size_t NX, size_t NU, typename T>
consteval size_t measurement_outputs() {
    using Y = damp::remove_cvref_t<decltype(damp::declval<const H&>()(damp::declval<const ColVec<NX, T>&>(), damp::declval<const ColVec<NU, T>&>()))>;
    if constexpr (MatrixLike<Y>) {
        return Y::rows();
    } else {
        return 1;
    }
}

/** @brief The states (Count = 0) or the inputs (Count = 1) of a model's call, 0 when its type does not give them (model_shape). */
template<typename F, size_t Count>
consteval size_t model_count() {
    if constexpr (!shaped_model<F>) {
        return 0;
    } else if constexpr (Count == 0) {
        return model_shape<F>::states;
    } else {
        return model_shape<F>::inputs;
    }
}

/** @brief The scalar a nonlinear design works in: the model's when its type gives it, else the point's entries' (double when it gives none). */
template<typename F, typename P>
struct ModelScalar {
    using type = P::scalar; ///< The point's
};

/** @brief A model whose call gives its scalar. */
template<typename F, typename P>
    requires shaped_model<F>
struct ModelScalar<F, P> {
    using type = model_shape<F>::scalar; ///< The model's
};

/**
 * @brief The sizes a nonlinear design on the model @p F at the point @p P works in: x's and u's,
 *        each the point's where it gives it, else the model's call's
 *
 * A plain function, or a struct or lambda with one non-template operator()(x, u) const, gives
 * them in its parameter types (model_shape); a generic lambda does not, and its point gives them.
 */
template<typename F, typename P>
struct ModelSizes {
    static constexpr size_t states = (P::states > 0) ? P::states : model_count<F, 0>(); ///< NX (0: unknown)
    static constexpr size_t inputs = (P::inputs > 0) ? P::inputs : model_count<F, 1>(); ///< NU (0: unknown)
    using scalar = ModelScalar<F, P>::type;                                             ///< The scalar it computes in

    /** @brief The compile-time check of the sizes: known, and the point's the model's; false refuses. */
    static consteval bool known() {
        constexpr bool kKnown = states > 0 && inputs > 0;
        static_assert(
            kKnown,
            "The model's operator() is a template or overloaded, so its parameter types do not say how many states and inputs it has: give the point, OperatingPoint{.x = {...}, .u = {...}}, which also says where."
        );
        if constexpr (kKnown) {
            constexpr size_t kX = model_count<F, 0>();
            constexpr size_t kU = model_count<F, 1>();
            constexpr bool   kFits = (kX == 0 || kX == states) && (kU == 0 || kU == inputs);
            static_assert(kFits, "The OperatingPoint's .x or .u has another size than the model's x or u.");
            return kFits;
        }
        return false;
    }
};

/** @brief The point's entries of a field in the scalar @p T, or N zeros where the point does not give them. */
template<size_t N, typename T, size_t M, typename S>
[[nodiscard]] constexpr ColVec<N, T> entries_or_zeros(const ColVec<M, S>& given) {
    if constexpr (M == 0) {
        return ColVec<N, T>{};
    } else {
        static_assert(M == N, "entries_or_zeros: the sizes are checked first (ModelSizes::known)");
        return given.template as<T>();
    }
}

/** @brief y = x, with C = I and D = 0 its own Jacobian: the output of linearize without a measurement. */
template<size_t NX, size_t NU, typename T>
struct StateOutput {
    /** @brief y = x. */
    [[nodiscard]] constexpr ColVec<NX, T> operator()(const ColVec<NX, T>& x, const ColVec<NU, T>& /*u*/) const { return x; }
    /** @brief C = I, D = 0. */
    [[nodiscard]] constexpr MeasurementJacobian<NX, NU, NX, T> jacobian(const ColVec<NX, T>& /*x*/, const ColVec<NU, T>& /*u*/) const {
        return {.C = Matrix<NX, NX, T>::identity(), .D = Matrix<NX, NU, T>{}};
    }
};

/** @brief The central-difference step of a design's options in its scalar @p T: the JacobianStep's, else ∛eps. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr T jacobian_step_of(const Opts&... opts) {
    return static_cast<T>(option<kind::JacobianStep>(JacobianStep<T>{}, opts...).epsilon);
}

/**
 * @brief The size of the terms that form each equation of a model at the point v = [x; u]:
 *        sᵢ = Σⱼ |∂rᵢ/∂vⱼ|·max(|vⱼ|, 1), from the Jacobian @p J of its residual over all of v
 *
 * What a residual rᵢ(x, u) is judged against: a root found in floating point leaves each |rᵢ| at
 * the rounding of these terms, a few ε·sᵢ, whatever the model's units. The floor of one unit per
 * entry is the central difference's (JacobianStep), so an entry at 0 still counts its column.
 * design::trim certifies its answer against it, and a linearization says whether its point is at
 * rest (LinearizationResult::at_rest).
 */
template<size_t NE, size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr ColVec<NE, T> term_sizes(const Matrix<NE, NX + NU, T>& J, const ColVec<NX, T>& x, const ColVec<NU, T>& u) {
    ColVec<NE, T> s{};
    for (size_t i = 0; i < NE; ++i) {
        T sum{0};
        for (size_t c = 0; c < NX + NU; ++c) {
            sum += damp::abs(J(i, c)) * damp::max(damp::abs(c < NX ? x[c] : u[c - NX]), T{1});
        }
        s[i] = sum;
    }
    return s;
}

/**
 * @brief Every |rᵢ| within max(k·ε·sᵢ, tolᵢ): the residual at the rounding of the terms that form
 *        it, or within the tolerance stated on it (RestTolerance), whichever is larger
 *
 * The one test of a rest point: LinearizationResult::at_rest (the drift, k twice trim's),
 * LinearizationResult::reads_zero (y at the origin) and design::trim's certificate and its stop
 * (k = 1, with the tolerance only once the trim holds an equation within it). A tolerance only
 * widens the bound, so a point within trim's is within at_rest's with the same tolerance.
 *
 * @return true where every entry is; false where one is past it, or where an entry of @p r or
 *         @p s is not finite or one of @p tol is not finite and ≥ 0
 */
template<size_t NE, typename T>
[[nodiscard]] constexpr bool residual_within(const ColVec<NE, T>& r, const ColVec<NE, T>& s, T k, const ColVec<NE, T>& tol) {
    for (size_t i = 0; i < NE; ++i) {
        if (!damp::isfinite(r[i]) || !damp::isfinite(s[i]) || !damp::finite_non_negative(tol[i])) {
            return false;
        }
        if (!(damp::abs(r[i]) <= damp::max(k * eps<T>() * s[i], tol[i]))) {
            return false;
        }
    }
    return true;
}

/** @brief The bound of design::trim's certificate, in ε of each equation's terms (term_sizes): 64·(NX + NU). */
template<size_t NX, size_t NU, typename T>
inline constexpr T trim_certificate = static_cast<T>(64 * (NX + NU));

/** @brief Every entry of a tolerance finite and ≥ 0: a design refuses one that is not with invalid_parameter. */
template<size_t NX, size_t NY, typename T>
[[nodiscard]] constexpr bool tolerance_valid(const RestTolerance<NX, NY, T>& tol) {
    const auto valid = [](T v) { return damp::finite_non_negative(v); };
    return mat::all_of(tol.drift, valid) && mat::all_of(tol.output, valid);
}

/**
 * @brief The compile-time check of a RestTolerance @p Tol given to a model of @p NX states and @p NY
 *        outputs: each field its count, or left out
 * @return It fits: false refuses
 */
template<typename Tol, size_t NX, size_t NY>
consteval bool tolerance_fits() {
    constexpr bool kDrift = Tol::states == 0 || Tol::states == NX;
    static_assert(kDrift, "A RestTolerance's .drift has one entry per state of the model, or is left out: RestTolerance{.drift = {...}}.");
    if constexpr (kDrift) {
        constexpr bool kOutput = Tol::outputs == 0 || Tol::outputs == NY;
        static_assert(
            kOutput,
            "A RestTolerance's .output has one entry per output of the measurement h (on linearize without h, whose y is x, one per state; on trim without h, none), "
            "or is left out: RestTolerance{.drift = {...}, .output = {...}}, or RestTolerance{.drift = {}, .output = {...}}."
        );
        return kOutput;
    }
    return false;
}

/** @brief The tolerance among a design's options in its scalar @p T and sizes, each field left out 0 (none beyond the bound). */
template<size_t NX, size_t NY, typename T, typename... Opts>
[[nodiscard]] constexpr RestTolerance<NX, NY, T> rest_tolerance_of(const Opts&... opts) {
    const auto given = option<kind::RestTolerance>(RestTolerance<>{}, opts...);
    return RestTolerance<NX, NY, T>{entries_or_zeros<NX, T>(given.drift), entries_or_zeros<NY, T>(given.output)};
}

} // namespace detail

/**
 * @brief Result of nonlinear operating-point linearization
 *
 * The Jacobians, the point, and what the linear model leaves out there: @ref drift, the model's
 * ẋ = f(x_op, u_op). Near the point the model is
 * @f$ \dot x \approx \text{drift} + A\,(x - x_{op}) + B\,(u - u_{op}) @f$, and a design on the
 * linearization takes the drift for 0: its law holds x_op with u_op, and its filter predicts no
 * motion there. So a design that builds a law or a filter about the point (design::state_feedback,
 * observer, kalman, mpc, mhe, state_feedforward, output_inverse) refuses a linearization that is
 * not at_rest(), with DesignStatus::not_at_rest. The linearization itself succeeds at any point:
 * the Jacobians are valid there, and an analysis of them (poles, a frequency response, a gain
 * schedule's local model) reads them through to_state_space().
 *
 * Only a linearization given an OperatingPoint, @p OP, is about its point. One without is at the
 * origin and about no point: a design on it is the plain design on to_state_space(), whose law
 * reads y and commands u as they are and holds nothing for a point. It still refuses an origin
 * that is not at rest, and refuses one whose output there, y = h(0, 0), is not 0 (reads_zero()),
 * an offset it would not subtract, with DesignStatus::output_offset: `OperatingPoint{}` names the
 * origin as the point, and a design about it subtracts y there.
 *
 * The result keeps the RestTolerance linearize was given (@ref rest_tolerance), zeros without one,
 * and at_rest() and reads_zero() read it, so a design on the result makes the decision linearize was
 * told to. A tolerance of 0 is the rounding bound alone, so a result without one needs no flag and
 * no type of its own: the result is a design-time object, and no law holds it.
 *
 * So `linearize(f, h)` and `linearize(f, h, OperatingPoint{…})` are of two types, which differ in
 * @p OP: hold a result with `auto` or `constexpr auto`, and a function that takes either names
 * `LinearizationResult<NX, NU, NY, T, OP>` with OP a template parameter of its own.
 *
 * @tparam NX States
 * @tparam NU Inputs
 * @tparam NY Outputs
 * @tparam T  Scalar
 * @tparam OP Whether the linearization was given its point, an OperatingPoint option (false: the
 *            origin, about no point)
 */
template<size_t NX, size_t NU, size_t NY, typename T = double, bool OP = false>
struct [[nodiscard]] LinearizationResult {
    static constexpr bool about_point = OP; ///< Whether a design on it runs about its point: true where linearize was given an OperatingPoint
    Matrix<NX, NX, T>     A{};              ///< State Jacobian A = ∂f/∂x
    Matrix<NX, NU, T>     B{};              ///< Input Jacobian B = ∂f/∂u
    Matrix<NY, NX, T>     C{};              ///< Output Jacobian C = ∂h/∂x
    Matrix<NY, NU, T>     D{};              ///< Feedthrough Jacobian D = ∂h/∂u

    OperatingPoint<NX, NU, NY, T> operating_point{}; ///< The point: x and u, and y = h(x, u) there (the origin, without an OperatingPoint)

    ColVec<NX, T> drift{}; ///< ẋ = f(x, u) at the point, in x's units per second: 0 at an equilibrium, and what the linear model leaves out anywhere else

    T epsilon{}; ///< Relative central-difference step (hᵢ = ε·max(|pᵢ|, 1)); unused for Jacobians the model supplies

    using Tolerance = RestTolerance<NX, NY, T>; ///< The RestTolerance kept

    Tolerance rest_tolerance{}; ///< The RestTolerance linearize was given, a field left out 0 (zeros without one: the rounding bound alone), which at_rest() and reads_zero() read

    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the linearization is refused

    /** @brief True when the linearization succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same linearization in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr LinearizationResult<NX, NU, NY, U, OP> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Whether the point is an equilibrium of the model: each |driftᵢ| within the rounding of
     *        the terms that form ẋᵢ there, or within the RestTolerance linearize was given
     *
     * The test is relative to the data, as design::trim's certificate is: |driftᵢ| ≤ 128·(NX + NU)·ε·sᵢ,
     * with sᵢ = Σⱼ |Aᵢⱼ|·max(|xⱼ|, 1) + Σⱼ |Bᵢⱼ|·max(|uⱼ|, 1) the size of the terms of ẋᵢ at the
     * point, in its units, and ε the scalar's. That is twice the bound a trim certifies its answer
     * to, so the point a converged design::trim found is at rest, in float as in double, and so is
     * one typed in exactly (the origin of a model with f(0, 0) = 0). A point off an equilibrium by
     * a part in a thousand of its coordinates is not: the model moves there, by drift.
     *
     * It is a residual scaled by the point's coordinates through the Jacobians, not an estimate of
     * the rounding f made when it was evaluated. The two agree when the terms that cancel at the
     * point depend on x or u, as gravity against a torque or a flow against a level do. Terms that
     * cancel and depend on neither (two constants, or a function saturated there) are not in sᵢ:
     * their rounding can exceed the bound, and a true equilibrium of such a model is refused unless
     * linearize is told how much drift is rest. With a RestTolerance the test is
     * |driftᵢ| ≤ max(128·(NX + NU)·ε·sᵢ, `rest_tolerance.drift[i]`): the tolerance is used as given,
     * as trim's certificate uses it, so a point trim certified with the same tolerance is at rest
     * here.
     *
     * This is a guard against a wrong point, not a certificate of accuracy. In float the bound is
     * about 1e-4 of the terms' size, the scalar's own resolution of them, and a tolerance only
     * widens it: at a point with a large coordinate a drift inside it can matter to the plant, but
     * a law in float cannot resolve it either, and a tighter bound would refuse true equilibria for
     * their rounding. To check finer than float does, linearize the model in double, where the
     * bound is 1e-13 of the terms, and deploy the design in float (`Law<kRes, float>`). An
     * application with a drift limit of its own reads `drift`.
     *
     * @return true at rest; false for a drift past that bound, one that is not finite, or a
     *         linearization that did not succeed
     */
    [[nodiscard]] constexpr bool at_rest() const {
        if (!success) {
            return false; // a refused linearization, or none: its zeros say nothing about the model
        }
        const ColVec<NX, T> s = detail::term_sizes<NX, NX, NU, T>(hcat(A, B), operating_point.x, operating_point.u);
        return detail::residual_within(drift, s, T{2} * detail::trim_certificate<NX, NU, T>, rest_tolerance.drift);
    }

    /**
     * @brief Whether y = h(x, u) at the point is 0 to the rounding of the terms that form it, or
     *        within the RestTolerance linearize was given: what a design on a linearization about
     *        no point needs, since its law reads y as it is
     *
     * Each |yᵢ| ≤ max(128·(NX + NU)·ε·sᵢ, `rest_tolerance.output[i]`), with
     * sᵢ = Σⱼ |Cᵢⱼ|·max(|xⱼ|, 1) + Σⱼ |Dᵢⱼ|·max(|uⱼ|, 1), the bound at_rest() holds the drift to.
     * At the origin sᵢ is the row sums of |C| and |D|, so a reading that is 0 there by construction
     * (an encoder, sin θ) passes, and an offset (a bias in h, an accelerometer's g·cos θ) does not.
     * A tolerance is for a reading that is 0 there but rounds past the bound (terms of h that
     * cancel); an offset is the point's, `OperatingPoint{}`.
     *
     * @return true where y is 0 there; false where it is not, or not finite, or where the
     *         linearization did not succeed
     */
    [[nodiscard]] constexpr bool reads_zero() const {
        if (!success) {
            return false;
        }
        const ColVec<NY, T> s = detail::term_sizes<NY, NX, NU, T>(hcat(C, D), operating_point.x, operating_point.u);
        return detail::residual_within(operating_point.y, s, T{2} * detail::trim_certificate<NX, NU, T>, rest_tolerance.output);
    }

    /**
     * @brief Convert Jacobians into a continuous-time state-space model
     */
    [[nodiscard]] constexpr StateSpace<NX, NU, NY, T> to_state_space() const {
        return StateSpace{
            .A = A,
            .B = B,
            .C = C,
            .D = D,
            .Ts = T{0}
        };
    }
};

namespace detail {

/**
 * @brief linearize at a point whose sizes are known: the Jacobians, y there, and the checks; about
 *        the point where @p OP, keeping @p tolerance
 */
template<size_t NX, size_t NU, size_t NY, typename T, bool OP, typename F, typename H>
[[nodiscard]] constexpr LinearizationResult<NX, NU, NY, T, OP>
linearized(const F& dynamics, const H& output, const ColVec<NX, T>& x, const ColVec<NU, T>& u, T epsilon, const RestTolerance<NX, NY, T>& tolerance) {
    using Result = LinearizationResult<NX, NU, NY, T, OP>;
    if (!damp::finite_positive(epsilon) || !tolerance_valid(tolerance)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    const auto finite = [](T v) { return damp::isfinite(v); };
    if (!mat::all_of(x, finite) || !mat::all_of(u, finite)) {
        return refused<Result>(DesignStatus::invalid_parameter); // a point not finite, as every design about one refuses it
    }
    const DynamicsJacobian<NX, NU, T>        fj = dynamics_jacobian<NX, NU, T>(dynamics, x, u, epsilon);
    const MeasurementJacobian<NX, NU, NY, T> hj = measurement_jacobian<NX, NU, NY, T>(output, x, u, epsilon);
    Result                                   out{
        .A = fj.A,
        .B = fj.B,
        .C = hj.C,
        .D = hj.D,
        .operating_point = {x, u, output(x, u)},
        .drift = dynamics(x, u), // kept, not tested here: the Jacobians hold at any point, and the designs about the point read it (at_rest)
        .epsilon = epsilon,
        .rest_tolerance = tolerance, // what at_rest() and reads_zero() read, and so every design on the result
    };
    const bool finite_result = mat::all_of(out.A, finite) && mat::all_of(out.B, finite) && mat::all_of(out.C, finite)
                            && mat::all_of(out.D, finite) && mat::all_of(out.operating_point.y, finite) && mat::all_of(out.drift, finite);
    return set_status(out, finite_result ? DesignStatus::ok : DesignStatus::bad_weights);
}

/**
 * @brief The compile-time check that none of @p Args is a point's x or u given after the model:
 *        the point is an OperatingPoint option
 * @return None is: false refuses, and the call's options go unchecked (one error per misuse)
 */
template<typename... Args>
consteval bool point_as_option() {
    constexpr bool kOption = !(MatrixLike<damp::remove_cvref_t<Args>> || ...); // a ColVec, as linearize took x and u before the OperatingPoint option
    static_assert(kOption, "The point is an option: design::linearize(f, h, OperatingPoint{.x = x0, .u = u0}), not x0 and u0 after the model.");
    return kOption;
}

/**
 * @brief The compile-time check that the point's .y, which linearize does not read, has the
 *        model's NY outputs where it is given, as design::trim and the designs about a point check it
 * @return It has: false refuses
 */
template<typename Point, size_t NY>
consteval bool point_outputs_fit() {
    constexpr bool kFits = Point::outputs == 0 || Point::outputs == NY;
    static_assert(kFits, "The OperatingPoint's .y has another size than the model's y = h(x, u). linearize does not read it (the result's point holds h(x, u)): leave it out.");
    return kFits;
}

/**
 * @brief linearize once every size is known, NY's included: the point's .y and the RestTolerance
 *        checked at compile time (each refusal its own error), then the Jacobians at the point
 */
template<size_t NX, size_t NU, size_t NY, typename T, bool OP, typename F, typename H, typename... Opts>
[[nodiscard]] constexpr auto linearize_sized(const F& dynamics, const H& output, const Opts&... opts) {
    using Point = option_t<kind::OperatingPoint, OperatingPoint<>, Opts...>;
    using Tolerance = option_t<kind::RestTolerance, RestTolerance<>, Opts...>;
    using Result = LinearizationResult<NX, NU, NY, T, OP>;
    if constexpr (!(point_outputs_fit<Point, NY>() && tolerance_fits<Tolerance, NX, NY>())) {
        return Result{}; // refused at compile time, each misuse with its own error
    } else {
        const Point point = option<kind::OperatingPoint>(OperatingPoint<>{}, opts...);
        return linearized<NX, NU, NY, T, OP>(
            dynamics, output, entries_or_zeros<NX, T>(point.x), entries_or_zeros<NU, T>(point.u), jacobian_step_of<T>(opts...), rest_tolerance_of<NX, NY, T>(opts...)
        );
    }
}

/** @brief linearize(f, h, opts...) once its options are checked: the sizes, then the Jacobians (or, refused at compile time, nothing more). */
template<bool kStateOutput, typename F, typename H, typename... Opts>
[[nodiscard]] constexpr auto linearize_checked(const F& dynamics, const H& output, const Opts&... opts) {
    using Point = option_t<kind::OperatingPoint, OperatingPoint<>, Opts...>;
    using Sizes = ModelSizes<F, Point>;
    if constexpr (!Sizes::known()) {
        return LinearizationResult<1, 1, 1>{}; // refused at compile time above: no second error
    } else {
        constexpr size_t NX = Sizes::states;
        constexpr size_t NU = Sizes::inputs;
        constexpr bool   OP = option_count<kind::OperatingPoint, Opts...> > 0; // about a point only where the call names one
        using T = Sizes::scalar;
        constexpr bool kDynamics = Dynamics<F, NX, NU, T>;
        static_assert(kDynamics, "The model is ẋ = f(x, u): a function or callable that takes x and u as ColVecs and returns ẋ, a ColVec of x's size.");
        constexpr bool kOutput = kStateOutput || requires(const H& h, const ColVec<NX, T>& x, const ColVec<NU, T>& u) { h(x, u); };
        static_assert(kOutput, "The second argument is the measurement y = h(x, u), a function or callable that takes x and u as ColVecs, or the first option.");
        if constexpr (!kDynamics || !kOutput) {
            return LinearizationResult<NX, NU, 1, T>{}; // refused at compile time above
        } else if constexpr (kStateOutput) {
            static_cast<void>(output);
            return linearize_sized<NX, NU, NX, T, OP>(dynamics, StateOutput<NX, NU, T>{}, opts...);
        } else {
            return linearize_sized<NX, NU, measurement_outputs<H, NX, NU, T>(), T, OP>(dynamics, output, opts...);
        }
    }
}

} // namespace detail

/**
 * @brief Linearizes a Dynamics and Measurement model about an operating point.
 *
 * @code
 * constexpr auto upright = design::linearize(cart_pole, encoders);                          // at the origin
 * constexpr auto tilted = design::linearize(cart_pole, encoders, design::OperatingPoint{.x = {0.0, 0.0, 0.1, 0.0}, .u = {0.98}});
 * constexpr auto plant = upright.to_state_space();
 * @endcode
 *
 * A and B come from the dynamics' jacobian(x, u) when it has one, C and D from the
 * measurement's; the rest by central differences.
 *
 * The point is an OperatingPoint option, whose .x and .u are where the model is linearized; a
 * field left out is zero. Without one the model is linearized at the origin, and the result is
 * about no point: a design on it is the plain design on its Jacobians, as on to_state_space(), and
 * its law holds no point, so `::Tunable` and `::Dense` pay nothing for one. Such a design refuses
 * an origin where y = h(0, 0) is not 0 (LinearizationResult::reads_zero), an offset its law would
 * not subtract, with DesignStatus::output_offset: `OperatingPoint{}` linearizes at the origin about it. The result's
 * point holds y = h(x, u) there, so a .y given is not read (one of another size than h's does not compile). The sizes come from the point where it
 * gives them, else from the model's parameter types: a plain function, or a struct or lambda with
 * one non-template operator()(x, u) const, gives NX and NU, and so does the point of a generic one,
 * whose call names neither (without a point it does not compile). NY is the rows of what h
 * returns. The scalar is the model's, or the point's for a generic model; a point in another
 * scalar is converted.
 *
 * The central-difference step hᵢ = ε·max(|pᵢ|, 1) has a floor of one unit of each coordinate,
 * so a coordinate much smaller than one unit at the operating point (a gap of a few millimetres
 * in metres) is stepped by more than its own size and its column comes out wrong, the more so
 * in float, where ∛eps ≈ 4.9e-3. State such coordinates in units where they are of order one,
 * or give the model an analytic jacobian(x, u), which no step affects.
 *
 * The point need not be an equilibrium: the linearization succeeds anywhere the model is finite,
 * and the result keeps the model's ẋ there as its drift (LinearizationResult::drift), which the
 * linear model leaves out. An analysis reads the Jacobians as they are. A design that builds a law
 * or a filter about the point treats it as a rest point, so it refuses a linearization whose
 * drift is not 0 to the rounding of its terms (LinearizationResult::at_rest), with
 * DesignStatus::not_at_rest: a pendulum linearized at 0.5 rad with no torque would otherwise get an
 * LQR that commands 0 there, and falls. design::trim finds the point where the model rests, and a
 * trim that did not converge, or one solved for a StateDerivative, gives a point that is not. A
 * model whose terms cancel at the point and round past that bound takes a RestTolerance, the drift
 * it calls rest.
 *
 * @par Options
 * - `RestTolerance`: the result keeps it (LinearizationResult::rest_tolerance), and at_rest() and
 *   reads_zero() read it, so every design on the result makes the same decision. Its .output is
 *   read by reads_zero(), which only a design on a linearization about no point (no
 *   OperatingPoint) asks.
 *
 * @param dynamics Continuous dynamics ẋ = f(x, u) (Dynamics)
 * @param output   Measurement y = h(x, u) (Measurement)
 * @param opts     OperatingPoint (where, and the point a design on the result runs about; the
 *                 origin and no point without one), JacobianStep (ε; ∛eps without one) and
 *                 RestTolerance (the drift and the output taken for rest and 0; the rounding bound
 *                 alone without one), each at most once (another kind does not compile)
 * @return LinearizationResult with A, B, C, D Jacobians, the point and the drift there; refused with
 *         DesignStatus::invalid_parameter for a JacobianStep that is not finite and positive, a
 *         RestTolerance entry that is negative or not finite, or an operating point with an entry
 *         that is not finite, and DesignStatus::bad_weights when the model's ẋ or its output there,
 *         or a Jacobian entry, is not finite
 * @note Compare with MATLAB®'s linearize and linmod (matlab::linmod), and with python-control's
 *       linearize, which return the Jacobians at any point and drop f there, and with Drake's
 *       Linearize, which refuses a point where an entry of ẋ passes equilibrium_check_tolerance, one
 *       absolute bound for every state (1e-6 by default). Here the linearization keeps ẋ and the
 *       designs about the point refuse it, against a bound relative to ẋ's terms that a
 *       RestTolerance widens per state. MATLAB® returns
 *       the point's offsets only when asked (linearizeOptions' StoreOffsets), python-control's
 *       StateSpace has none, and Drake's LinearSystem works in u − u0, x − x0 and y − y0. Here
 *       a point given is carried into the law, and none is without one.
 */
template<typename F, typename H, typename... Opts>
    requires(!detail::design_option<H>)
[[nodiscard]] constexpr auto linearize(const F& dynamics, const H& output, const Opts&... opts) {
    if constexpr (!detail::point_as_option<H, Opts...>()) {
        return LinearizationResult<1, 1, 1>{}; // refused at compile time
    } else {
        detail::linearize_options::check<Opts...>();
        return detail::linearize_checked<false>(dynamics, output, opts...);
    }
}

/**
 * @brief Linearizes nonlinear dynamics, with the identity output y = x.
 *
 * Convenience overload for state-feedback workflows: C = I and D = 0. The options are those of
 * linearize(dynamics, output, opts...): `design::linearize(pendulum)` at the origin,
 * `design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}, .u = {-4.7}})` at a point.
 */
template<typename F, typename... Opts>
    requires detail::starts_with_option<Opts...>
[[nodiscard]] constexpr auto linearize(const F& dynamics, const Opts&... opts) {
    detail::linearize_options::check<Opts...>();
    return detail::linearize_checked<true>(dynamics, 0, opts...);
}

} // namespace design
} // namespace damp
