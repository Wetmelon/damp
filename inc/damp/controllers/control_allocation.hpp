// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file control_allocation.hpp
 * @brief Shares the force that a law asks for among more actuators than axes, inside each one's
 *        limits: design::control_allocation → design::ControlAllocationResult → ControlAllocation.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::design {

/**
 * @struct AllocationCost
 * @brief Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes.
 *
 * `AllocationCost{.Qy = diag(1.0, 1.0, 20.0)}` keeps the third axis before the other two: where the
 * actuators cannot give all that is asked, its error counts 20 times as much. `.Ru` shares the work where
 * more than one command gives the same force: an actuator with 4 times the weight takes about a
 * quarter of what it would.
 *
 * Each is a symmetric, positive definite `Matrix`, or a number for one axis or one actuator. Only the
 * ratios within `.Qy` and within `.Ru` matter, not their sizes, and ratios up to about 100 are meant.
 *
 * Left out, neither depends on the units: an axis is weighted by its reach, the largest force that all the
 * actuators together give it, and the actuators so that two which push the same way work at the same
 * share of their ranges.
 *
 * @tparam TQy Type of Qy: Matrix or scalar (Unset: by each axis's reach)
 * @tparam TRu Type of Ru: Matrix or scalar (Unset: by each actuator's range)
 */
template<typename TQy = Unset, typename TRu = Unset>
struct AllocationCost {
    using option_kind = kind::AllocationCost; ///< Design option kind

    TQy Qy{}; ///< Weight on the force that is missing, NW × NW, a row per axis (default: 1 over the square of the axis's reach)
    TRu Ru{}; ///< Weight on the commands, NU × NU, a row per actuator (default: what the actuator adds to the axes' reach, over the square of half its range)
};

AllocationCost() -> AllocationCost<>;
template<typename TQy = Unset>
AllocationCost(TQy) -> AllocationCost<TQy>;
template<typename TQy = Unset, typename TRu = Unset>
AllocationCost(TQy, TRu) -> AllocationCost<TQy, TRu>;

/**
 * @struct ControlAllocationResult
 * @brief Holds the design of a control allocation: the share each actuator takes, and the small QP for when one is at its limit.
 *
 * @tparam NU Actuators
 * @tparam NW Axes
 * @tparam T  Scalar type
 */
template<size_t NU, size_t NW, typename T = double>
struct [[nodiscard]] ControlAllocationResult {
    Matrix<NU, NW, T> share{};                                 ///< The commands per unit of force, while no limit is active
    Matrix<NW, NU, T> effectiveness{};                         ///< What one unit of each command gives each axis, as the design was given it
    Matrix<NU, NU, T> hessian{};                               ///< The QP's: Ru, and the weight on the missing force
    Matrix<NU, NW, T> pull{};                                  ///< What the QP's gradient gains per unit of missing force, for the second solve
    ColVec<NW, T>     resolution{};                            ///< The missing force that counts as none, per axis: a thousandth of the axis's reach
    Bounds<NU, T>     limits{};                                ///< Each actuator's range
    size_t            max_iterations{0};                       ///< The QP's iterations per tick, at most
    bool              success{false};                          ///< status == DesignStatus::ok
    DesignStatus      status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr ControlAllocationResult<NU, NW, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The options design::control_allocation takes. */
using control_allocation_options = option_set<kind::ActuatorLimits, kind::AllocationCost, kind::QPIterations>;

/** @brief Whether @p Opts gives each of @p NU actuators a range: a control allocation has nothing to do without one. */
template<size_t NU, typename... Opts>
inline constexpr bool allocation_bounded = option_t<kind::ActuatorLimits, ActuatorLimits<NU + 1, double>, Opts...>::inputs == NU; // without one, a size that does not fit

/** @brief Whether the AllocationCost among @p Opts, if any, has a weight for each of @p NW axes and @p NU actuators. */
template<size_t NU, size_t NW, typename... Opts>
inline constexpr bool allocation_cost_fits = [] {
    using Cost = option_t<kind::AllocationCost, AllocationCost<>, Opts...>;
    using Qy = decltype(Cost::Qy);
    using Ru = decltype(Cost::Ru);
    return (is_unset<Qy> || SquareWeight<Qy, NW>) && (is_unset<Ru> || SquareWeight<Ru, NU>);
}();

/** @brief Whether @p W is a weight: symmetric, finite, and positive definite. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool definite_weight(const Matrix<N, N, T>& W) {
    return mat::is_symmetric_or_hermitian(W) && mat::cholesky(W).has_value();
}

/** @brief The symmetric part of @p A, whose two halves rounding alone tells apart. */
template<size_t N, typename T>
constexpr Matrix<N, N, T> symmetric_part(const Matrix<N, N, T>& A) {
    return (A + A.transpose()) * (T{1} / T{2});
}

/** @brief How much dearer a missing force is than the effort that gives it: the QP's error in the force, against the commands' */
inline constexpr double kAllocationExact = 1e4;

/** @brief The design on the matrix @p B, whose sizes, limits, and cost the caller has checked. */
template<size_t NW, size_t NU, typename T, typename Cost>
constexpr ControlAllocationResult<NU, NW, T> allocation_of(const Matrix<NW, NU, T>& B, const Bounds<NU, T>& limits, const Cost& cost, size_t max_iterations) {
    using Result = ControlAllocationResult<NU, NW, T>;
    ColVec<NU, T>     range{}; // half of each actuator's
    Matrix<NW, NW, T> by_reach{};
    ColVec<NW, T>     reach{};
    bool              usable = mat::all_of(B, [](T v) { return damp::isfinite(v); }) && max_iterations > 0;
    for (size_t j = 0; j < NU; ++j) {
        const T half = (limits.upper(j) / T{2}) - (limits.lower(j) / T{2}); // halves first: the ends may be ∓max(), unbounded
        usable = usable && damp::finite_positive(half) && damp::isfinite(half * half);
        range(j) = half;
        for (size_t i = 0; i < NW; ++i) {
            reach(i) += damp::abs(B(i, j)) * half;
        }
    }
    if (!usable) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    for (size_t i = 0; i < NW; ++i) {
        if (!damp::finite_positive(reach(i))) {
            return refused<Result>(DesignStatus::singular); // no actuator moves this axis
        }
        by_reach(i, i) = T{1} / (reach(i) * reach(i));
    }
    Matrix<NU, NU, T> by_range{};
    for (size_t j = 0; j < NU; ++j) {
        T part{}; // of the axes' reach. The commands go as 1/by_range, so as the range where two push the same way
        for (size_t i = 0; i < NW; ++i) {
            part += damp::abs(B(i, j)) * range(j) / reach(i);
        }
        by_range(j, j) = (part > T{0} ? part : T{1}) / (range(j) * range(j)); // one that moves nothing gets no command at any weight
    }
    const Matrix<NU, NU, T> Ru = square_matrix<NU, T>(cost.Ru, by_range);
    const Matrix<NW, NW, T> Qy = square_matrix<NW, T>(cost.Qy, by_reach);
    if (!definite_weight(Ru) || !definite_weight(Qy)) {
        return refused<Result>(DesignStatus::bad_weights);
    }

    // u = R⁻¹Bᵀ(B R⁻¹Bᵀ)⁻¹·w, the least uᵀR u that gives w
    const auto back = mat::cholesky_solve(Ru, Matrix<NU, NW, T>(B.transpose()));
    if (!back) {
        return refused<Result>(DesignStatus::bad_weights);
    }
    const Matrix<NW, NW, T> gram = symmetric_part(Matrix<NW, NW, T>(B * *back));
    const auto              share = mat::solve(gram, Matrix<NW, NU, T>(back->transpose()));
    if (!share) {
        return refused<Result>(DesignStatus::singular); // two axes that the actuators only move together
    }

    // The price of a missing force, set by the axis that it is lowest for
    T least = damp::numeric_limits<T>::max();
    for (size_t i = 0; i < NW; ++i) {
        least = damp::min(least, Qy(i, i) * gram(i, i));
    }
    const T                 price = static_cast<T>(kAllocationExact) / least;
    const Matrix<NU, NW, T> pull = (B.transpose() * Qy) * price;
    Result                  r{
        .share = share->transpose(),
        .effectiveness = B,
        .hessian = symmetric_part(Matrix<NU, NU, T>(Ru + (pull * B))),
        .pull = pull,
        .resolution = reach * static_cast<T>(1e-3),
        .limits = limits,
        .max_iterations = max_iterations,
    };
    if (!factor_hessian(damp::as<float>(r.hessian))) {
        return refused<Result>(DesignStatus::bad_weights); // weights too far apart for a float tick
    }
    return set_status(r, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Designs a control allocation, which shares the force a law asks for among more actuators than axes, inside each one's limits.
 *
 * Designs the step after a law on a machine with more actuators than motions to control, such as a stage on
 * eight linear motors, a multirotor, or a vehicle with a motor on each wheel. The law asks for a force on each
 * axis, and the ControlAllocation finds a command for each actuator that gives it. Of all the
 * commands that do, it takes the one with the least effort. Where the actuators cannot give the whole
 * force, it gives the nearest one, and no actuator passes its limits.
 *
 * @code
 * // A stage on four linear motors: a column holds what 1 N from that motor does, along x, along y, and as a moment
 * constexpr Matrix kB{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
 *
 * constexpr auto kShare = design::control_allocation(
 *     kB, design::ActuatorLimits{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}});
 *
 * static constinit Law<kShare, float> share;
 * // each tick: u = share.step(law.step(r, y)); law.back_calculate(share.achieved());
 * @endcode
 *
 * The matrix holds for small moves about one position. Where it changes with the position, design again
 * for the new one and install it, `share.set_gains(design::control_allocation(B_at(q), limits))`, on a
 * `ControlAllocation` or a `::Dense`: one of 3 axes and 4 motors is cheap enough for a slow tick.
 *
 * @param effectiveness What one unit of each actuator's command gives each axis: a row per axis, a column per actuator.
 * @param opts `ActuatorLimits`, which every allocation needs, and the other options, in any order, at most one of each kind.
 * @return The design, a @ref ControlAllocationResult. `Law<kRes, T>` and ControlAllocation run it.
 *
 * @par Options
 * - `ActuatorLimits`: each actuator's range, both ends of it. A propeller that cannot pull has a lower end of 0.
 * - `QPIterations`: 12 for each actuator when left out. None of 450,000 random forces on machines of 4 to 14
 *   actuators took that many. A tick that runs out still returns commands inside the limits, and not
 *   the nearest ones.
 *
 * @par Errors
 * - `invalid_parameter`: an entry of the matrix that is not finite, an actuator whose range is empty or not
 *   finite at both ends, or no iterations.
 * - `singular`: an axis that no actuator moves, or two axes that the actuators only move together.
 * - `bad_weights`: a weight that is not symmetric and positive definite, or weights too far apart for `float`.
 *
 * @par Algorithm
 * With @f$B@f$ the matrix and @f$w@f$ the force asked for, the commands of least effort
 * @f$u^\top R_u u@f$ that give @f$w@f$ are
 * @f[
 *   u^\star = R_u^{-1} B^\top \big(B R_u^{-1} B^\top\big)^{-1} w ,
 * @f]
 * a constant matrix times @f$w@f$. Where one of them is past its limit, the move @f$\delta@f$ from there comes
 * from a QP,
 * @f[
 *   \min_\delta\; \delta^\top R_u\, \delta + \rho\, (B\delta)^\top Q_y\, (B\delta)
 *   \quad \text{s.t.} \quad u_{min} \le u^\star + \delta \le u_{max} ,
 * @f]
 * whose price @f$\rho@f$ on a missing force is @f$10^4@f$ times that of the effort which gives it. The QP
 * is solved by the active-set method that design::mpc's tick runs, from the last tick's answer, and once
 * more with what was missing added to the force, which leaves the square of the first error. While no
 * limit is active the answer is @f$\delta = 0@f$, and the force is exact.
 *
 * @note Compare with MATLAB®'s Control Allocation examples for Simulink®, and with the allocation of PX4 and Paparazzi.
 * @see "Efficient active set algorithms for solving constrained least squares problems in aircraft control allocation"
 *      (Härkegård, 2002), IEEE CDC: the weighted least-squares form
 */
template<size_t NW, size_t NU, typename T, typename... Opts>
constexpr ControlAllocationResult<NU, NW, T> control_allocation(const Matrix<NW, NU, T>& effectiveness, const Opts&... opts) {
    static_assert(damp::is_floating_point_v<T>, "A control allocation's matrix is floating-point.");
    detail::control_allocation_options::check<Opts...>();
    constexpr bool kBounded = detail::allocation_bounded<NU, Opts...>;
    static_assert(
        kBounded,
        "A control allocation needs the range of every actuator, one entry per column of its matrix at each end: control_allocation(B, ActuatorLimits{.lower = {...}, .upper = {...}})."
    );
    constexpr bool kWeighted = detail::allocation_cost_fits<NU, NW, Opts...>;
    static_assert(
        kWeighted,
        "AllocationCost's .Qy weighs each axis, a row of the allocation's matrix, and .Ru each actuator, a column: .Qy = diag(...) with one entry per axis, .Ru = diag(...) with one per actuator."
    );
    if constexpr (kBounded && kWeighted) {
        size_t max_iterations = 12 * NU;
        if constexpr (detail::option_count<kind::QPIterations, Opts...> > 0) {
            max_iterations = detail::the<kind::QPIterations>(opts...).max_iterations;
        }
        return detail::allocation_of(effectiveness, detail::actuator_limits_of<NU, T>(opts...), detail::option<kind::AllocationCost>(AllocationCost<>{}, opts...), max_iterations);
    } else {
        return ControlAllocationResult<NU, NW, T>{};
    }
}

} // namespace damp::design

namespace damp {

namespace detail {

/** @brief The kinds of limits an allocation takes at run time. */
using allocation_limit_kinds = option_set<design::kind::ActuatorLimits>;

/** @brief Each actuator's range, as set_limits lays options over it. */
template<size_t NU, typename T>
struct AllocationLimits {
    Bounds<NU, T> actuator{}; ///< The commands [lower, upper]
};

/** @brief The rows of the QP's box on the commands' move. */
template<size_t NU, typename T>
inline constexpr TwoSidedRows<NU, NU, T> kEachCommand{.A = Matrix<NU, NU, T>::identity()};

/** @brief What the QP's scan reads of them. */
template<size_t NU, typename T>
inline constexpr QPRows<NU, T> kEachCommandRead = QPRows<NU, T>::of(two_sided(kEachCommand<NU, T>, Bounds<NU, T>{}));

/** @brief Where a ControlAllocation keeps its design: in the object, any value at run time. */
template<size_t NU, size_t NW, typename T>
struct HeldAllocation {
    static constexpr bool constant = false;         ///< The design's data are members
    using share = Matrix<NU, NW, T>;                ///< The commands per unit of force
    using effectiveness = Matrix<NW, NU, T>;        ///< The force per unit of each command
    using pull = Matrix<NU, NW, T>;                 ///< The QP's gradient per unit of missing force
    using Factor = HeldValue<HessianFactor<NU, T>>; ///< The factor of the QP's Hessian
    using Resolution = HeldValue<ColVec<NW, T>>;    ///< The missing force that counts as none
    using Limits = HeldValue<Bounds<NU, T>>;        ///< Each actuator's range
    using Iterations = HeldValue<size_t>;           ///< The QP's iterations, at most
};

/** @brief A `constexpr` allocation in the runtime's scalar: what the stores of its Law and its ::Tunable take their structure from. */
template<const auto& Res, typename T>
struct AllocationDesign {
    static constexpr auto design = damp::as<T>(Res); ///< The design

    static constexpr auto   kShare = design.share;                 ///< The commands per unit of force
    static constexpr auto   kEffectiveness = design.effectiveness; ///< The force per unit of each command
    static constexpr auto   kPull = design.pull;                   ///< The QP's gradient per unit of missing force
    static constexpr auto   kResolution = design.resolution;       ///< The missing force that counts as none
    static constexpr auto   kLimits = design.limits;               ///< Each actuator's range
    static constexpr size_t kIterations = design.max_iterations;   ///< The QP's iterations, at most
    static constexpr auto   kFactor = [] {
        const auto factor = factor_hessian(design.hessian);
        return factor ? *factor : damp::remove_cvref_t<decltype(*factor)>{}; // a failed design's, which the runtime refuses
    }(); ///< The factor of the QP's Hessian
};

/** @brief An allocation on a `constexpr` design's nonzeros: its Law<kRes, T>'s store, constants of the type, or its ::Tunable's, members. */
template<const auto& Res, typename T, Storage Where>
struct AllocationStore : AllocationDesign<Res, T> {
    using Design = AllocationDesign<Res, T>; ///< The design

    static constexpr bool constant = Where == Storage::constants; ///< The design's data are constants of the type

    using share = OnDesign<Design::kShare, Where>;                 ///< The commands per unit of force
    using effectiveness = OnDesign<Design::kEffectiveness, Where>; ///< The force per unit of each command

    using pull = OnDesign<Design::kPull, Where>; ///< The QP's gradient per unit of missing force

    /** @brief A value of the design: a constant of the type, or a member. */
    template<const auto& V>
    using Slot = damp::conditional_t<constant, TypeConstant<V>, HeldValue<damp::remove_cvref_t<decltype(V)>>>;

    using Factor = Slot<Design::kFactor>;         ///< The factor of the QP's Hessian
    using Resolution = Slot<Design::kResolution>; ///< The missing force that counts as none
    using Limits = Slot<Design::kLimits>;         ///< Each actuator's range
    using Iterations = Slot<Design::kIterations>; ///< The QP's iterations, at most
};

} // namespace detail

/**
 * @brief Runs a control allocation: the command for each actuator that gives the force a law asks for.
 *
 * Runs a design of `design::control_allocation`. Tick it after the law, and tell the law what the
 * actuators gave, so that its integrators hold while they are at their limits:
 *
 * @code
 * // kAxes: a law with a command for each of three axes. kShare: as on design::control_allocation's page
 * static constinit Law<kAxes, float>  law;
 * static constinit Law<kShare, float> share;
 *
 * ColVec<4, float> stage_tick(const ColVec<3, float>& r, const ColVec<3, float>& y) {
 *     const auto u = share.step(law.step(r, y)); // a command for each motor, inside its limits
 *     law.back_calculate(share.achieved());      // the force they give: what was asked, or the nearest to it
 *     return u;
 * }
 * @endcode
 *
 * An actuator that has failed is one with no room: on a `::Tunable` or a `::Dense`, set both of its limits
 * to 0 with `set_limits`, and the others take over its share from the next tick on.
 *
 * | Member | What it is |
 * | --- | --- |
 * | `step(w)` | the command for each actuator, for the force @p w on each axis |
 * | `achieved()` | the force that the last commands give, per axis: @p w itself where nothing is missing |
 * | `last_command()` | the last commands |
 * | `saturated()` | whether a limit holds one of them. The others may still give the whole force: compare `achieved()` |
 * | `last_iterations()` | the iterations that the last tick's QP took, over both of its solves: 0 while no limit is active |
 *
 * @tparam NU    Actuators
 * @tparam NW    Axes
 * @tparam T     Scalar type
 * @tparam Store Where the design's data live: in the object (the default), or on a `constexpr` design's nonzeros, as
 *               `Law<kRes, T>` and its `::Tunable` name it
 *
 * @see design::control_allocation
 */
template<size_t NU, size_t NW, typename T = float, typename Store = detail::HeldAllocation<NU, NW, T>>
class ControlAllocation {
public:
    using Command = ColVec<NU, T>; ///< A command per actuator
    using Force = ColVec<NW, T>;   ///< A force per axis

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an allocation with no design: `valid()` is false and `step()` returns 0, until a design is assigned or `set_gains` installs one. */
    constexpr ControlAllocation() = default;

    /**
     * @brief Runs a design of `design::control_allocation`, in any scalar.
     *
     * A failed design does not compile when it is constant-evaluated. At run time it leaves
     * `valid()` false. A `Law<kRes, T>` reads the design from its type instead.
     */
    template<typename U>
    constexpr ControlAllocation(const design::ControlAllocationResult<NU, NW, U>& result) { // NOLINT(google-explicit-constructor): assign-from-design
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if constexpr (!Store::constant) {
            if (install(result)) {
                limits_.set(damp::as<T>(result.limits));
            }
        }
    }

    /** @brief Returns whether it has a design it runs. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Returns the command for each actuator that gives the force @p w, or the nearest to it, inside the limits.
     * @param w The force asked for, per axis: a law's command.
     */
    constexpr Command step(const Force& w) {
        if (!valid()) {
            return Command{};
        }
        const Bounds<NU, T>& box = limits_.value();
        const Command        asked{share_ * w};
        // the move from there that the limits leave room for; 0 while every command is inside its own
        const Bounds<NU, T> room{.lower = box.lower - asked, .upper = box.upper - asked};
        const auto          sides = detail::two_sided(detail::kEachCommand<NU, T>, room);
        const auto          move = warm_.solve(factor_.value(), Command{}, sides, iterations_.value());
        last_iterations_ = move.iterations;
        Command delta = move.x;
        if (last_iterations_ < iterations_.value()) {
            // once more, aimed past the force by what is missing: that leaves the square of the first one's error
            const Force missing{effectiveness_ * move.x};
            const auto  again = warm_.solve(factor_.value(), Command{pull_ * missing}, sides, iterations_.value() - last_iterations_);
            last_iterations_ += again.iterations;
            delta = again.x;
        }
        command_ = box.saturate(Command{asked + delta});
        saturated_ = !box.contains(asked);
        // a limit that the others make up for leaves a rounding's worth: a law told of it would hold its integrators for nothing
        const Force given{effectiveness_ * command_};
        for (size_t i = 0; i < NW; ++i) {
            achieved_(i) = (!saturated_ || damp::abs(given(i) - w(i)) <= resolution_.value()(i)) ? w(i) : given(i);
        }
        return command_;
    }

    /** @brief Returns the force that the last commands give, per axis: what was asked, or the nearest to it, for the law's `back_calculate`. */
    [[nodiscard]] constexpr const Force& achieved() const { return achieved_; }

    /** @brief Returns the last commands. */
    [[nodiscard]] constexpr const Command& last_command() const { return command_; }

    /** @brief Returns whether a limit holds one of the last commands. */
    [[nodiscard]] constexpr bool saturated() const { return saturated_; }

    /** @brief Returns the iterations that the last tick's QP took. */
    [[nodiscard]] constexpr size_t last_iterations() const { return last_iterations_; }

    /** @brief Forgets the last commands and where the next QP starts from. */
    constexpr void reset() {
        warm_ = {};
        command_ = {};
        achieved_ = {};
        saturated_ = false;
        last_iterations_ = 0;
    }

    // ---- limits and gains ---------------------------------------------------------------

    /** @brief Returns each actuator's range. */
    [[nodiscard]] constexpr design::ActuatorLimits<NU, T> actuator_limits() const { return detail::limit_option<design::ActuatorLimits<NU, T>>(limits()); }

    /**
     * @brief Changes the actuators' ranges, as `design::ActuatorLimits` with both ends: false, nothing changed, for one that is not a finite box.
     *
     * The weights that the design took from the ranges stay. An actuator with both ends at 0 takes no part.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(!Store::constant)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::allocation_limit_kinds>(*this, opts...);
    }

    /**
     * @brief Installs a redesign of the same sizes, such as the one for another position, and keeps the limits in force.
     *
     * Refused (false, nothing changed) for a failed design, and on a `Law<kRes, T>::Tunable` for a
     * nonzero where its design has an exact 0. A `Law<kRes, T>` has no `set_gains`.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires(!Store::constant)
    [[nodiscard]] constexpr bool set_gains(const design::ControlAllocationResult<NU, NW, U>& result) {
        const bool first = !valid();
        if (!install(result)) {
            return false;
        }
        if (first) {
            limits_.set(damp::as<T>(result.limits));
        }
        return true;
    }

private:
    friend struct detail::Access; // limits(), take_limits(), holds_limit

    template<typename Kind>
    static constexpr bool holds_limit = damp::is_same_v<Kind, design::kind::ActuatorLimits>;

    /** @brief The limits in force. */
    [[nodiscard]] constexpr detail::AllocationLimits<NU, T> limits() const { return {.actuator = limits_.value()}; }

    /** @brief Puts @p lim in force: false, nothing changed, for a box that is not one, or not finite at both ends. */
    [[nodiscard]] constexpr bool take_limits(const detail::AllocationLimits<NU, T>& lim) {
        constexpr T unbounded = damp::numeric_limits<T>::max() / T{4}; // as Bounds::as reads an end
        bool        usable = lim.actuator.valid();
        for (size_t j = 0; j < NU; ++j) {
            usable = usable && lim.actuator.lower(j) > -unbounded && lim.actuator.upper(j) < unbounded;
        }
        if (usable) {
            limits_.set(lim.actuator);
        }
        return usable;
    }

    /** @brief Takes @p result's matrices, not its limits: false, nothing changed, for a design that failed or that the store has no place for. */
    template<typename U>
    [[nodiscard]] constexpr bool install(const design::ControlAllocationResult<NU, NW, U>& result) {
        const auto res = damp::as<T>(result);
        const auto factor = detail::factor_hessian(res.hessian);
        if (!res.success || !factor || !detail::store_admits<typename Store::share>(res.share) || !detail::store_admits<typename Store::effectiveness>(res.effectiveness)
            || !detail::store_admits<typename Store::pull>(res.pull)) {
            return false;
        }
        share_ = typename Store::share(res.share);
        effectiveness_ = typename Store::effectiveness(res.effectiveness);
        pull_ = typename Store::pull(res.pull);
        factor_.set(*factor);
        resolution_.set(res.resolution);
        iterations_.set(res.max_iterations);
        valid_ = true;
        return true;
    }

    // the design
    [[no_unique_address]] Store::share         share_{};
    [[no_unique_address]] Store::effectiveness effectiveness_{};
    [[no_unique_address]] Store::pull          pull_{};
    [[no_unique_address]] Store::Factor        factor_{};
    [[no_unique_address]] Store::Resolution    resolution_{};
    [[no_unique_address]] Store::Limits        limits_{};
    [[no_unique_address]] Store::Iterations    iterations_{};

    [[no_unique_address]] detail::Validity<Store::constant ? detail::Checked::where_declared : detail::Checked::at_run_time> valid_{false}; ///< It has a design it runs

    // the last tick
    detail::WarmStart<NU, NU, T, detail::TypeConstant<detail::kEachCommandRead<NU, T>>> warm_{}; ///< The QP's last active set

    Command command_{};          ///< The last commands
    Force   achieved_{};         ///< The force they give
    size_t  last_iterations_{0}; ///< The QP's
    bool    saturated_{false};   ///< A limit holds one of them
};

/** @brief Deduce the allocation from its design, keeping the result's scalar: ControlAllocation share{res.as<float>()}. */
template<size_t NU, size_t NW, typename T>
ControlAllocation(const design::ControlAllocationResult<NU, NW, T>&) -> ControlAllocation<NU, NW, T>;

namespace detail {

/** @brief design::control_allocation deploys as ControlAllocation, on the nonzeros of its matrices; ::Tunable's set_gains(res) replaces them within that structure. */
template<size_t NU, size_t NW, typename U>
struct law_family<design::ControlAllocationResult<NU, NW, U>> {
    template<const auto& Res, typename T>
    using dense = ControlAllocation<NU, NW, T, HeldAllocation<NU, NW, T>>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = ControlAllocation<NU, NW, T, AllocationStore<Res, T, Storage::members>>; ///< On the design's nonzeros, as members
    template<const auto& Res, typename T>
    using constant = ControlAllocation<NU, NW, T, AllocationStore<Res, T, Storage::constants>>; ///< On the design's nonzeros, as constants of the type
};

} // namespace detail

} // namespace damp
