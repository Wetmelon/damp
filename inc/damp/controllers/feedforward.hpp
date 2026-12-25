// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file feedforward.hpp
 * @brief Adds a gain on the references to the commands of a law with several, behind their limits: design::feedforward
 *        with a matrix → design::FeedforwardResult → Feedforward.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @brief Holds a law's design, the gain from its references to its commands, and the limits on the sum, checked together.
 *
 * It deploys as a `Law`, as the law's design does.
 *
 * @tparam T     The law's scalar
 * @tparam Inner The law's design
 * @tparam NU    The commands
 * @tparam NR    The references
 */
template<typename T, typename Inner, size_t NU, size_t NR>
struct [[nodiscard]] FeedforwardResult {
    static constexpr size_t parts = 1;        ///< The law
    static constexpr size_t kReferences = NR; ///< The references the law takes

    Inner                        law{};                                   ///< The law's design
    Matrix<NU, NR, T>            gain{};                                  ///< The gain from the references to the commands
    detail::CommandLimits<T, NU> limits{};                                ///< The limits on the sum, the input the plant gets
    T                            Ts{};                                    ///< [s] The sample period
    bool                         success{false};                          ///< status == DesignStatus::ok
    DesignStatus                 status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The law's design, part 0. */
    template<size_t I>
        requires(I < parts)
    [[nodiscard]] constexpr const auto& part() const {
        return law;
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        FeedforwardResult<U, decltype(damp::as<U>(law)), NU, NR> out = detail::convert<T, U>(*this);
        return detail::set_composite_status(out, status);
    }

    /**
     * @brief Returns the law and its feedforward as one discrete state-space block from [r; y] to u, what
     *        `design::close_loop` closes on the plant.
     *
     * The runtime's tick with no limit active: the law's own block, the gain added to its feedthrough of r, and what a
     * filter in the law takes of the command that the gain adds. A failed design's is the zero system.
     */
    [[nodiscard]] constexpr auto to_state_space() const
        requires requires(const Inner& in) { in.to_state_space(); }
    {
        auto out = law.to_state_space();
        if (!success) {
            out = {.Ts = Ts};
            return out;
        }
        constexpr size_t NX = decltype(out)::states;
        mat::block<NU, NR>(out.D, 0, 0) = Matrix<NU, NR, T>(mat::block<NU, NR>(out.D, 0, 0) + gain);
        if constexpr (detail::Access::takes_added_command<Inner>) {
            const Matrix<NX, NR, T> fed = detail::Access::added_command(law) * gain;
            mat::block<NX, NR>(out.B, 0, 0) = Matrix<NX, NR, T>(mat::block<NX, NR>(out.B, 0, 0) + fed);
        }
        return out;
    }

private:
    friend struct detail::Access; // added_command()

    /** @brief What the block's states take per unit of a command added after the sum, where this is the law of another. */
    [[nodiscard]] constexpr auto added_command() const
        requires detail::Access::takes_added_command<Inner>
    {
        return detail::Access::added_command(law);
    }
};

} // namespace design

namespace detail {

/** @brief What a feedforward holds of its design: the gain, the references at the operating point, and the period. */
template<typename T, size_t NR, typename Gain, typename Rest, SisoShape Siso = SisoShape{}>
struct FeedforwardSet {
    static constexpr SisoShape siso = Siso;            ///< The limits held
    static constexpr Checked   checked = Siso.checked; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true
    static constexpr size_t    references = NR;        ///< The references

    Gain                       gain{}; ///< From the references to the commands
    [[no_unique_address]] Rest at{};   ///< The references at the point (PointReference), or nothing about none
    T                          Ts{};   ///< [s] The sample period

    /** @brief The set of the design @p res: nullopt for a gain with no place in the store, or a point that is not finite in T. */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<FeedforwardSet> of(const R& res) {
        const auto gain = damp::as<T>(res.gain);
        const auto at = Rest::of(res);
        if (!at || !store_admits<Gain>(gain)) {
            return damp::nullopt;
        }
        return FeedforwardSet{.gain = Gain(gain), .at = *at, .Ts = static_cast<T>(res.Ts)};
    }
};

/** @brief The gain of the `constexpr` feedforward @p Res, whose nonzeros its Law's and its ::Tunable's store hold. */
template<const auto& Res, typename T>
inline constexpr auto feedforward_gain = damp::as<T>(Res.gain);

} // namespace detail

/**
 * @brief Runs a law and a gain from its references to its commands, behind their limits, as `design::feedforward` designs them with a matrix.
 *
 * Call it as you call the law: `step(r, …)` with the arguments of the law's own `step`, `step(r, x)` on an LQI and
 * `step(r, y)` on an LQG.
 *
 * @code
 * static constinit Law<kForward, float> law; // kForward = design::feedforward(kLqi, Matrix{{2.0, 0.0}, {0.1, 1.5}}, design::ActuatorLimits{…})
 * const ColVec<2, float> u = law.step({r0, r1}, x); // each period: the inputs for the plant, inside the limits
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, …) | one tick: the law, the gain on r, then the limits on their sum |
 * | track(u, r, …) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the limits changed it |
 * | actuator_limits(), actuator_rate_limits() | the limits on the sum; the law's own are `law().actuator_limits()` |
 * | set_limits(opts...) | changes the limits given, and keeps the others |
 * | last_command() | the last input returned |
 * | saturated() | whether that input is at a limit, on it or on its rate, on one of its channels |
 * | last_status() | what the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one |
 * | operating_point(), set_operating_point(op) | the law's point, and moves it, and the references at it with it |
 * | valid(), sample_time() | whether the law runs; its sample period |
 * | reset() | the law at rest |
 * | set_gains(res) | installs another design of the same sizes, or nothing |
 * | law() | the law, with its own functions |
 *
 * @par Anti-windup
 * The law learns once a tick what the clamps cut off, at the start of the next `step` or with `back_calculate`: of each
 * channel, no more than takes its own command to 0, or to the operating point's u, as the rest is the gain's
 * (`design::feedforward`, Algorithm).
 *
 * @par About an operating point
 * r is absolute, as the law takes it, and the gain works on r less the references at the point, so at the point the plant
 * gets the point's u.
 *
 * @see design::feedforward
 *
 * @tparam T     Scalar type, float or double
 * @tparam Store Where the design and the limits live, set by `Law<kRes, T>` or deduced from the design
 */
template<typename T, typename Store>
class Feedforward : public detail::ClampedComposite<Feedforward<T, Store>, T, Store, 1> {
    using Core = detail::ClampedComposite<Feedforward, T, Store, 1>;
    friend Core; // its report() and rest()
    using Core::cmd_;
    using Inner = Core::Inner; ///< The law
    using Given = Core::Given; ///< An input as an argument

    // the sizes
    static constexpr size_t NU = Core::kCommands;        ///< The commands
    static constexpr size_t NR = Store::Set::references; ///< The references

    using Commands = ColVec<NU, T>;                 ///< One entry per command, of one too
    using Channels = damp::make_index_sequence<NU>; ///< Their indices

    // ---- members ------------------------------------------------------------------------

    Commands asked_{}; ///< The law's last commands
    Commands total_{}; ///< Those and the gain's, before the limits

public:
    using Command = Core::Command;               ///< The command: a number on a law with one, else a ColVec
    using Reference = detail::reported_t<NR, T>; ///< The reference: a number on a law with one, else a ColVec

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`. */
    constexpr Feedforward() { rest(); }

    /** @brief Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<detail::composite_result R>
    constexpr Feedforward(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {
        rest();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the law, the gain on @p r, and the limits on their sum, and returns the input for the plant.
     *
     * @param r The references
     * @param m What the law's own `step` takes after them: x, or y
     * @return The input, inside the limits; 0 on a law that is not `valid()`
     */
    template<typename... M>
        requires requires(Inner& in, const Reference& ref, const M&... m) { in.step(ref, m...); }
    [[nodiscard]] constexpr Command step(const Reference& r, const M&... m) {
        if (!this->valid()) {
            return Command{};
        }
        this->settle();
        asked_ = law().step(r, m...);
        total_ = asked_ + forward(r);
        this->pending_ = true;
        return cmd_.emit(reported(total_));
    }

    /**
     * @brief Takes the place of `step(r, …)` while another source drives the plant, so that the next input
     *        starts from @p u.
     *
     * @param u The input applied to the plant
     * @param r The references
     * @param m What the law's own `track` takes after them: x, or y
     */
    template<typename... M>
        requires requires(Inner& in, Given u, const Reference& ref, const M&... m) { in.track(u, ref, m...); }
    constexpr void track(Given u, const Reference& r, const M&... m) {
        if (!this->valid()) {
            return;
        }
        this->settle();
        asked_ = Commands(cmd_.saturate(u)) - forward(r); // what the gain leaves of it
        total_ = u;
        law().track(reported(asked_), r, m...);
        cmd_.hand_over(u);
        law().back_calculate(u, reported(Commands(Commands(u) - asked_)));
    }

    // ---- the point ----------------------------------------------------------------------

    /**
     * @brief Moves the law to another operating point, and the references that the gain works about with it, from the next
     *        tick on.
     *
     * The gain's share moves at once, by the gain times the change of r less the references at the point.
     *
     * @return False, nothing changed, where the law refuses the point
     */
    template<typename Point>
        requires(Core::kPoint && !Store::constant && requires(Inner& in, const Point& op) { in.set_operating_point(op); })
    [[nodiscard]] constexpr bool set_operating_point(const Point& op) {
        return this->changed([&](Feedforward& next) {
            if (!next.law().set_operating_point(op)) {
                return false;
            }
            next.data().at.move_to(damp::as<T>(op.y));
            return true;
        });
    }

    // ---- parts --------------------------------------------------------------------------

    using Core::law;

private:
    /** @brief A vector as the laws report it and take it: the number itself for one entry. */
    [[nodiscard]] static constexpr Command reported(const Commands& v) {
        if constexpr (NU == 1) {
            return v(0);
        } else {
            return v;
        }
    }

    /** @brief What the gain adds at the references @p r: on their difference from the point's, formed once. */
    [[nodiscard]] constexpr Commands forward(const Reference& r) const {
        if constexpr (Core::kPoint) {
            return Commands(this->data().gain * detail::formed(ColVec<NR, T>(ColVec<NR, T>(r) - ColVec<NR, T>(this->data().at.rest))));
        } else {
            return Commands(this->data().gain * ColVec<NR, T>(r));
        }
    }

    /** @brief Tells the law that the plant received @p u_sat, @p u_ff of it added after the sum. */
    constexpr void report(Given u_sat, Given u_ff) { law().back_calculate(u_sat, reported(not_asked(u_sat, u_ff, Channels{}))); }

    /** @brief The part of @p u_sat that the law did not ask for, of each command. */
    template<size_t... I>
    [[nodiscard]] constexpr Commands not_asked(const Commands& u_sat, const Commands& u_ff, damp::index_sequence<I...> /*commands*/) const {
        return Commands{one_not_asked<I>(u_sat(I), u_ff(I))...};
    }

    /** @brief Of the @p I-th: past what the clamp cut off the law's own command, no further than to its rest, or to the input that went out where that is farther. */
    template<size_t I>
    [[nodiscard]] constexpr T one_not_asked(T u_sat, T u_ff) const {
        const T sent = u_sat - u_ff;
        const T cut = sent - total_(I);
        const T tol = T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(u_ff) + damp::abs(total_(I))); // past the rounding of the sum
        const T at = this->template absolute<I>(T{0});
        const T own = (damp::abs(cut) > tol) ? detail::toward(cut, damp::min(at, sent) - asked_(I), damp::max(at, sent) - asked_(I)) : T{0};
        return u_sat - asked_(I) - own;
    }

    /** @brief The record of a law that has run no tick: the input at rest, 0 or the operating point's u. */
    constexpr void rest() {
        asked_ = resting(Channels{});
        total_ = asked_;
        cmd_.hand_over(reported(asked_));
    }

    /** @brief Each command at rest. */
    template<size_t... I>
    [[nodiscard]] constexpr Commands resting(damp::index_sequence<I...> /*commands*/) const {
        return Commands{this->template absolute<I>(T{0})...};
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename Inner, size_t NU, size_t NR>
Feedforward(const design::FeedforwardResult<T, Inner, NU, NR>&) -> Feedforward<
    T,
    detail::dense_composite_store_t<design::FeedforwardResult<T, Inner, NU, NR>, T, detail::FeedforwardSet<T, NR, Matrix<NU, NR, T>, detail::point_reference_t<Inner, T>>>>;

namespace detail {

/** @brief A law with a gain on its references beside it deploys as Feedforward. */
template<typename U, typename Inner, size_t NU, size_t NR>
struct law_family<design::FeedforwardResult<U, Inner, NU, NR>> : composite_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = Feedforward<T, composite_store_t<Res, T, Gains, FeedforwardSet<T, NR, Matrix<NU, NR, T>, point_reference_t<Inner, T>>>>; ///< The runtime on a gain store
    /** @brief The gain's nonzeros and the references at the point, on the design's limits. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return FeedforwardSet<T, NR, MaskedOf<feedforward_gain<Res, T>>, point_reference_t<Inner, T>, siso_shape_of(Res)>::of(Res);
    }
};

} // namespace detail

} // namespace damp
