// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file steady_state_target.hpp
 * @brief The steady-state target a law tracks through: SteadyStateTargetResult, a law's res.target → SteadyStateTarget
 *
 * The target holds the controlled outputs @f$ z = C_z x + D_z u + C_{d,z} \hat d @f$ (rows of
 * the measured outputs) at r under the estimated disturbance:
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d\hat d \\ r - C_{d,z}\hat d \end{bmatrix},
 * @f]
 * solved once at design time for unit d and r, so the runtime target is two matrix–vector
 * products (with NZ < NU the minimum-norm solution). More held outputs than inputs does not
 * compile: no steady state holds them all. Shared by the laws that track through a target
 * (an LQR, LQG or MPC with TrackedOutputs or a disturbance model); a law with a disturbance model
 * re-anchors its estimator (a FixedGainObserver with design::kalman's fixed gain) on it. A
 * MeasuredDisturbance d, read each tick, enters beside d̂ through its own B_d (none on the
 * readings): the right side is then under [d̂; d].
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/matrix/block.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

/**
 * @brief Lists the outputs a law holds at r through its steady-state target, when it has no
 *        integrators or disturbance model.
 *
 * `TrackedOutputs{0}` lists them, in that order (the references r follow it). Left out, the law is
 * a regulator and takes no r. A law takes it with or without a filter.
 *
 * The target is the model's: x* = Nₓ·r, u* = Nᵤ·r. A model error or a constant disturbance
 * leaves an offset; integral action (an LQI, an LQGI) or a disturbance model (an LQG or an
 * MPC, whose model's outputs are the held ones) removes it. An MPC's QP still weighs every output,
 * those it does not list toward C·x*. Beside a disturbance model it does not compile: the model's
 * .outputs are the held ones. Nor does it beside an IntegralAction, whose integrators hold r, nor a
 * list longer than the plant's inputs, or TrackedOutputs{} on a plant with more outputs than
 * inputs: a steady state holds at most one output per input. An index past the plant's outputs or
 * listed twice is refused with DesignStatus::bad_weights.
 *
 * NZ is the count listed, `TrackedOutputs{0, 2}` (or `TrackedOutputs{{0, 2}}`, @ref outputs in its
 * braces); `TrackedOutputs{}` is every measured output.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini), the reference
 *      input of state-space design (N_x, N_u)
 *
 * @tparam NZ Outputs held at r, listed in @ref outputs (0: every measured output)
 */
template<size_t NZ = 0>
struct TrackedOutputs {
    using option_kind = kind::TrackedOutputs; ///< Its kind of design option
    size_t outputs[NZ]{};                     ///< Indices of the measured outputs held at r, each once, in order: r follows it (left out: every measured output)
};

/** @brief Every measured output held at r: no list. */
template<>
struct TrackedOutputs<0> {
    using option_kind = kind::TrackedOutputs; ///< Its kind of design option
};

/** @brief TrackedOutputs{0, 2}: NZ from the indices, as Poles{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
TrackedOutputs(I, Rest...) -> TrackedOutputs<1 + sizeof...(Rest)>;
/** @brief TrackedOutputs{{0, 2}} and TrackedOutputs{.outputs = {0, 2}}: NZ from the braces. */
template<size_t NZ>
TrackedOutputs(size_t (&&)[NZ]) -> TrackedOutputs<NZ>;

/**
 * @struct SteadyStateTargetResult
 * @brief The steady-state target's maps: the steady state and input [x_t; u_t], per unit
 *        disturbance and per unit reference.
 *
 * With a MeasuredDisturbance, target_d is per unit [d̂; d], the estimated disturbance's columns
 * then the measured one's NM, as every law's target is: SteadyStateTarget::equilibrium(r, [d̂; d])
 * gives the (x_t, u_t) the law holds under that d.
 *
 * About an operating point (a law's design on a linearization, or with an OperatingPoint option)
 * the maps are the deviation model's and r is in y's units: @c offset is the point on the target's
 * model less target_r times the held outputs' y_op, so [x_t; u_t] = target_d·d + target_r·r +
 * offset is absolute, and at r = y_op and d = 0 it is the point itself. A target that anchors a
 * filter (ND > 0) also holds @c reference, the held outputs' y_op: the anchor is the target's move
 * from the point, target_d·d + target_r·(r − reference), with no point in the sum.
 *
 * @tparam NX States of the filter's model before the disturbance (the plant, then the delay states of an InputDelay and an OutputDelay)
 * @tparam ND Disturbance columns: the disturbance model's states, then a MeasuredDisturbance's inputs (0: the target from r alone)
 * @tparam NZ Controlled outputs (the listed measured outputs, or all of them)
 * @tparam OP Whether the target is about an operating point (offset; false: none)
 */
template<size_t NX, size_t NU, size_t ND, size_t NZ, typename T = double, bool OP = false>
struct [[nodiscard]] SteadyStateTargetResult {
    /** @brief The maps in another scalar: as<U>()'s type. */
    template<typename U>
    using as_t = SteadyStateTargetResult<NX, NU, ND, NZ, U, OP>;
    using Offset = detail::maybe<OP, ColVec<NX + NU, T>, detail::OffSlot::target_offset>;
    static constexpr bool kReference = OP && NZ > 0 && ND > 0; ///< The target holds r at the point: about one, with a reference and a disturbance to anchor a filter under
    using Reference = detail::maybe<kReference, ColVec<NZ, T>, detail::OffSlot::target_reference>;

    Matrix<NX + NU, ND, T>          target_d{};                          ///< The steady state and input [x_t; u_t], per unit estimated disturbance d̂, then per unit measured disturbance d: one column each
    Matrix<NX + NU, NZ, T>          target_r{};                          ///< The steady state and input [x_t; u_t], per unit reference r: one column per controlled output
    bool                            success{false};                      ///< Whether the design succeeded: status == DesignStatus::ok
    DesignStatus                    status{DesignStatus::not_converged}; ///< ok, or why the target is refused
    [[no_unique_address]] Offset    offset{};                            ///< The steady state and input [x_t; u_t] at r = 0 and d = 0 about an operating point (OP): the point less target_r·y_op, so the target is absolute
    [[no_unique_address]] Reference reference{};                         ///< r at the operating point, the held outputs' y_op, where the target anchors a filter (OP, ND > 0): what anchor() takes off r

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The maps in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr SteadyStateTargetResult<NX, NU, ND, NZ, U, OP> as() const {
        SteadyStateTargetResult<NX, NU, ND, NZ, U, OP> out{target_d.template as<U>(), target_r.template as<U>(), success, status};
        if constexpr (OP) {
            out.offset = offset.template as<U>();
        }
        if constexpr (kReference) {
            out.reference = reference.template as<U>();
        }
        return out;
    }
};

namespace detail {

/** @brief The outputs a disturbance model or TrackedOutputs lists, as an array: none when it lists none (every output). */
template<typename Spec>
[[nodiscard]] constexpr auto listed_outputs(const Spec& spec) {
    if constexpr (ListsOutputs<Spec>) {
        constexpr size_t        NZ = outputs_listed<Spec>;
        damp::array<size_t, NZ> out{};
        for (size_t i = 0; i < NZ; ++i) {
            out[i] = spec.outputs[i];
        }
        return out;
    } else {
        static_cast<void>(spec);
        return damp::array<size_t, 0>{};
    }
}

/** @brief The controlled outputs of a target under @p Spec on NY outputs: those it lists, else every output. */
template<typename Spec, size_t NY>
inline constexpr size_t target_outputs = (outputs_listed<Spec> == 0) ? NY : outputs_listed<Spec>;

/**
 * @brief The outputs a target under @p Aim (target_spec_of) holds at r: those a disturbance model or
 *        a TrackedOutputs lists, every output when it lists none; none for a regulator
 *        (Absent), which takes no r.
 */
template<typename Aim, size_t NY>
inline constexpr size_t reference_outputs = damp::is_same_v<Aim, detail::Absent> ? 0 : target_outputs<Aim, NY>;

/**
 * @brief How many outputs the target of a design with @p Opts holds, at r or at 0: those a
 *        disturbance model lists, else those a TrackedOutputs lists, every one of the NY when its
 *        list is empty; with neither the design is a regulator, whose target under a
 *        MeasuredDisturbance holds every output at 0, or an LQI's @p NI integrated ones, and
 *        which has none without one.
 */
template<size_t NU, size_t NY, size_t NI, typename... Opts>
consteval size_t held_count() {
    using Spec = option_t<kind::Disturbance, detail::Absent, Opts...>;
    using Held = option_t<kind::TrackedOutputs, detail::Absent, Opts...>;
    if constexpr (DisturbanceModel<Spec>) {
        return target_outputs<Spec, NY>;
    } else if constexpr (OptionOf<Held, kind::TrackedOutputs>) {
        return target_outputs<Held, NY>;
    } else if constexpr (option_count<kind::MeasuredDisturbance, Opts...> > 0) {
        return (NI > 0) ? NI : NY;
    } else {
        return 0;
    }
}

/**
 * @brief The compile-time check of the outputs a design's target holds, the same in every design
 *        with one (design::state_feedback, design::mpc, steady_state_target): at most NU
 *        outputs held. One TrackedOutputs at most, and none beside a disturbance model or an
 *        IntegralAction, is the design's option set's check (one_of).
 *
 * A steady state holds at most one output per input: with more, none holds them all, and the
 * nearest one in least squares holds none of them, so a design that asks for more does not
 * compile and names the outputs it holds. A regulator (no disturbance model, no TrackedOutputs) has a target
 * only under a MeasuredDisturbance, which holds every output at 0, or, on an LQI, its @p NI
 * integrated outputs (0: no IntegralAction).
 */
template<size_t NU, size_t NY, size_t NI, typename... Opts>
constexpr void check_held_outputs() {
    static_assert(
        held_count<NU, NY, NI, Opts...>() <= NU,
        "No steady state holds more outputs than the plant has inputs: list the ones the target holds, at most one per input, "
        "TrackedOutputs{{i, ...}} (r = 0 for a regulator under a MeasuredDisturbance) or a disturbance model's .outputs = {i, ...}; "
        "an LQI under a MeasuredDisturbance holds its IntegralAction's .outputs."
    );
}

/**
 * @brief The option a target is designed on, from a design's disturbance model and TrackedOutputs, the
 *        one pick of every design: the disturbance model, which holds the outputs it lists, else
 *        the outputs a TrackedOutputs @p held lists (every output when it lists none), else
 *        Absent, a regulator, which holds nothing at r. Anything else in either place (a
 *        Absent, an IntegralAction, an option left out) is neither.
 */
template<typename Spec, typename Held>
[[nodiscard]] constexpr auto target_spec_of(const Spec& spec, const Held& held) {
    static_cast<void>(spec);
    static_cast<void>(held);
    if constexpr (DisturbanceModel<Spec>) {
        return spec;
    } else if constexpr (OptionOf<Held, kind::TrackedOutputs>) {
        return held;
    } else {
        return detail::Absent{};
    }
}

/**
 * @brief The kinds of option steady_state_target takes: every option of design::state_feedback and
 *        design::mpc, in their groups, so a law's pack fits its target. The model features (a
 *        disturbance model, TrackedOutputs, MeasuredDisturbance, the delays) make the target, and
 *        so does an IntegralAction's list of outputs, the ones an LQI's target holds at 0 under a
 *        measured d; the rest (a filter spec, the limits, DemandLimit, Handover, an
 *        MPC's terminal option and QP budget) leave it as it is and are ignored.
 */
using steady_state_target_kinds = option_set<
    kind::InputDelay,
    kind::OutputDelay,
    one_of<kind::IntegralAction, kind::TrackedOutputs, kind::Disturbance>,
    kind::MeasuredDisturbance,
    one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>,
    kind::InputLimits,
    kind::InputRateLimits,
    kind::DisturbanceLimits,
    kind::DemandLimit,
    kind::Handover,
    kind::OutputLimits,
    kind::StateLimits,
    kind::Terminal,
    kind::QPIterations,
    kind::OperatingPoint>;

/**
 * @brief The target maps of a model: [A − I, B; C_z, D_z]·[x_t; u_t] = [−B_d·d; r − C_{d,z}·d]
 *        solved for unit d and r, @p M the left side (see steady_state_target): square with
 *        NZ = NU, the minimum-norm solution with fewer. More (NZ > NU) does not reach it from a
 *        design: check_held_outputs refuses it at compile time.
 */
template<size_t NXE, size_t NU, size_t NZ, size_t ND, typename T>
[[nodiscard]] constexpr SteadyStateTargetResult<NXE, NU, ND, NZ, T> target_solve(const Matrix<NXE + NZ, NXE + NU, T>& M, const Matrix<NXE, ND, T>& Bd, const Matrix<NZ, ND, T>& Cdz) {
    using Result = SteadyStateTargetResult<NXE, NU, ND, NZ, T>;
    //! d enters the state update through B_d and the controlled outputs through their C_d rows:
    //! z = C_z x + D_z u + C_{d,z} d is held at r.
    Matrix<NXE + NZ, ND, T> rhs_d{};
    rhs_d.template block<NXE, ND>(0, 0) = -Bd;
    for (size_t i = 0; i < NZ; ++i) {
        for (size_t j = 0; j < ND; ++j) {
            rhs_d(NXE + i, j) = -Cdz(i, j);
        }
    }
    Matrix<NXE + NZ, NZ, T> rhs_r{};
    rhs_r.template block<NZ, NZ>(NXE, 0) = Matrix<NZ, NZ, T>::identity();
    Result out{};
    if constexpr (NZ == NU) {
        const auto td = mat::solve(M, rhs_d);
        const auto tr = mat::solve(M, rhs_r);
        if (!td || !tr) {
            return refused<Result>(DesignStatus::singular); // no unique steady state for these outputs
        }
        out.target_d = td.value();
        out.target_r = tr.value();
    } else {
        const auto Mp = mat::pseudo_inverse(M);
        if (!Mp) {
            return refused<Result>(DesignStatus::not_converged); // its sweeps ran out: M is finite here
        }
        out.target_d = *Mp * rhs_d;
        out.target_r = *Mp * rhs_r;
        {
            //! NZ < NU: a steady state holds r only if [A − I, B; C_z, D_z] has full row rank. The
            //! minimum-norm solution must then solve the system to roundoff (relative to ‖M‖·‖T‖,
            //! which carries the conditioning); a rank-deficient M leaves an O(1) residual.
            const T tol = static_cast<T>(NXE + NU) * T{64} * eps<T>();
            const T res_d = Matrix<NXE + NZ, ND, T>((M * out.target_d) - rhs_d).norm();
            const T res_r = Matrix<NXE + NZ, NZ, T>((M * out.target_r) - rhs_r).norm();
            if (!(res_d <= tol * ((M.norm() * out.target_d.norm()) + rhs_d.norm())) || !(res_r <= tol * ((M.norm() * out.target_r.norm()) + rhs_r.norm()))) {
                return refused<Result>(DesignStatus::singular); // no steady state holds every r
            }
        }
    }
    return set_status(out, DesignStatus::ok);
}

/** @brief [A − I, B; C_z, D_z] of a model, C_z and D_z its outputs @p Cz, @p Dz held at r. */
template<size_t NXE, size_t NU, size_t NZ, typename T>
[[nodiscard]] constexpr Matrix<NXE + NZ, NXE + NU, T> target_system(
    const Matrix<NXE, NXE, T>& A,
    const Matrix<NXE, NU, T>&  B,
    const Matrix<NZ, NXE, T>&  Cz,
    const Matrix<NZ, NU, T>&   Dz
) {
    Matrix<NXE + NZ, NXE + NU, T> M{};
    M.template block<NXE, NXE>(0, 0) = A - Matrix<NXE, NXE, T>::identity();
    M.template block<NXE, NU>(0, NXE) = B;
    M.template block<NZ, NXE>(NXE, 0) = Cz;
    M.template block<NZ, NU>(NXE, NXE) = Dz;
    return M;
}

/**
 * @brief The target maps on the filter's model of @p sys under the options (see
 *        steady_state_target), in the plant's time domain (@p D plant) or sampled at @p Ts,
 *        with the delay states of @p delay. @p measured, a measured disturbance's channel on
 *        the same model (measured_channel), adds its NM columns after the disturbance model's: target_d is
 *        then [x_t; u_t] per unit [d̂; d], and the measured d reaches no reading directly.
 *        @p model is that model when the caller has sampled it already (sampled_model(sys, Ts,
 *        D, delay)), else null.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay = NoDelay, size_t NM = 0>
[[nodiscard]] constexpr auto target_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Spec&                                                              spec,
    const Delay&                                                             delay = Delay{},
    const Matrix<NX + delay_states<Delay, NU, NY>, NM, T>&                   measured = Matrix<NX + delay_states<Delay, NU, NY>, NM, T>{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
) {
    constexpr size_t NXE = NX + delay_states<Delay, NU, NY>;
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    constexpr size_t NZ = target_outputs<Spec, NY>;
    using Result = SteadyStateTargetResult<NXE, NU, ND + NM, NZ, T>;
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const auto rows = selected_outputs<NY>(listed_outputs(spec));
    if (!rows) {
        return refused<Result>(DesignStatus::bad_weights); // a controlled output out of range or listed twice
    }
    const auto ch = on_late_readings(spec, disturbance_channels(spec, sys, m.law, Ts), sys, Ts, delay); // the filter's: d on a late reading as it was when taken
    if (!mat::all_of(ch.Bd, [](T v) { return damp::isfinite(v); }) || !mat::all_of(ch.Cd, [](T v) { return damp::isfinite(v); })) {
        return refused<Result>(DesignStatus::bad_weights); // a non-finite B_d or C_d
    }

    //! [A − I, B; C_z, D_z]: z the listed rows of the law's model, C_{d,z} the same rows of C_d
    Matrix<NZ, NXE, T>     Cz{};
    Matrix<NZ, NU, T>      Dz{};
    Matrix<NZ, ND + NM, T> Cdz{};
    for (size_t i = 0; i < NZ; ++i) {
        for (size_t j = 0; j < NXE; ++j) {
            Cz(i, j) = m.law.C((*rows)[i], j);
        }
        for (size_t j = 0; j < NU; ++j) {
            Dz(i, j) = m.law.D((*rows)[i], j);
        }
        for (size_t j = 0; j < ND; ++j) {
            Cdz(i, j) = ch.Cd((*rows)[i], j);
        }
    }
    return target_solve<NXE, NU>(target_system(m.law.A, m.law.B, Cz, Dz), side_by_side(ch.Bd, measured), Cdz);
}

/**
 * @brief The target of a law whose r is not the target's (an LQ regulator, an LQI) under a
 *        measured disturbance alone: the steady state that holds @p S·y at 0 under d on the
 *        model of @p sys with @p delay, @p measured the disturbance's channel on it. Only its
 *        map of d is kept (target_r has no columns): an LQ regulator holds every output at 0
 *        (S = I), an LQI its integrated outputs (S = Ci), whose integrators then hold r.
 *        @p model is that model when the caller has sampled it already, else null.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NS, typename Delay, size_t NM>
[[nodiscard]] constexpr SteadyStateTargetResult<NX + delay_states<Delay, NU, NY>, NU, NM, 0, T> held_at_zero(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Matrix<NS, NY, T>&                                                 S,
    const Delay&                                                             delay,
    const Matrix<NX + delay_states<Delay, NU, NY>, NM, T>&                   measured,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
) {
    constexpr size_t NXE = NX + delay_states<Delay, NU, NY>;
    using Result = SteadyStateTargetResult<NXE, NU, NM, 0, T>;
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const auto full = target_solve<NXE, NU>(target_system(m.law.A, m.law.B, Matrix<NS, NXE, T>(S * m.law.C), Matrix<NS, NU, T>(S * m.law.D)), measured, Matrix<NS, NM, T>{});
    Result     out{};
    out.target_d = full.target_d;
    return set_status(out, full.status);
}

/**
 * @brief The outputs a target under @p spec holds, as a map of y: a 1 in row i at the i-th held
 *        output, every output in order where it lists none. r's map of y at an operating point
 *        (target_offset); zero for a list the target refuses.
 */
template<size_t NY, typename T, typename Spec>
[[nodiscard]] constexpr Matrix<target_outputs<Spec, NY>, NY, T> held_selector(const Spec& spec) {
    Matrix<target_outputs<Spec, NY>, NY, T> S{};
    if (const auto rows = selected_outputs<NY>(listed_outputs(spec))) {
        for (size_t i = 0; i < target_outputs<Spec, NY>; ++i) {
            S(i, (*rows)[i]) = T{1};
        }
    }
    return S;
}

/**
 * @brief The target @p res about the operating point @p point: the same maps, carrying the offset
 *        that makes it absolute (target_offset), r in y's units through @p map, the outputs it
 *        holds, and with a disturbance r at the point, @p map·y_op, for its anchor.
 *        steady_state_target's and design::state_feedback's, on the target's model with
 *        @p NID input delay states per input.
 */
template<size_t NID, size_t NXE, size_t NU, size_t ND, size_t NZ, typename T, size_t NX, size_t NY>
[[nodiscard]] constexpr SteadyStateTargetResult<NXE, NU, ND, NZ, T, true> target_at_point(
    const SteadyStateTargetResult<NXE, NU, ND, NZ, T>& res,
    const Matrix<NZ, NY, T>&                           map,
    const OperatingPoint<NX, NU, NY, T>&               point
) {
    SteadyStateTargetResult<NXE, NU, ND, NZ, T, true> out{res.target_d, res.target_r, res.success, res.status};
    out.offset = target_offset<NID>(res.target_r, map, point);
    if constexpr (NZ > 0 && ND > 0) {
        out.reference = ColVec<NZ, T>(map * point.y);
    }
    return out;
}

/** @brief Ci of the integrators on the listed outputs, one row each; nullopt for an index out of range or listed twice. */
template<size_t NI, size_t NY, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NI, NY, T>> output_selector(const damp::array<size_t, NI>& outputs) {
    const auto rows = selected_outputs<NY>(outputs);
    if (!rows) {
        return damp::nullopt;
    }
    Matrix<NI, NY, T> Ci{};
    for (size_t i = 0; i < NI; ++i) {
        Ci(i, (*rows)[i]) = T{1};
    }
    return Ci;
}

/**
 * @brief The target held_target returns for the pick @p Aim on the model of a plant of NX states,
 *        NU inputs, NY outputs and NW noise inputs with @p Delay, under NM measured disturbances:
 *        [x_t; u_t] per unit [d̂; d] (the disturbance model's states, then NM), per unit r on the outputs it holds.
 */
template<typename Aim, size_t NX, size_t NU, size_t NY, size_t NW, typename Delay, size_t NM, typename T>
using held_target_t = SteadyStateTargetResult<NX + delay_states<Delay, NU, NY>, NU, disturbance_states<Aim, NU, NY, NW> + NM, reference_outputs<Aim, NY>, T>;

/**
 * @brief The target a design holds on its pick @p aim (target_spec_of), @p measured a measured
 *        disturbance's channel on the model of @p sys with `delay`: target_design on a
 *        disturbance model or a TrackedOutputs; a regulator's (Absent) the steady state
 *        under d that holds at 0 the outputs @p held selects, an LQI's integrated outputs Ci (NS >
 *        0), else every output (held_at_zero), or none without a measured d, the target x = 0,
 *        u = 0, with no map at all. design::mpc's, design::state_feedback's and
 *        steady_state_target's. @p model is the model when the caller has sampled it already
 *        (sampled_model(sys, Ts, D, delay), as design::mpc has for its own), else null.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Aim, typename Delay, size_t NM, size_t NS = 0>
[[nodiscard]] constexpr held_target_t<Aim, NX, NU, NY, NW, Delay, NM, T> held_target(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Aim&                                                               aim,
    const Delay&                                                             delay,
    const Matrix<NX + delay_states<Delay, NU, NY>, NM, T>&                   measured,
    const Matrix<NS, NY, T>&                                                 held = Matrix<NS, NY, T>{},
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
) {
    if constexpr (!damp::is_same_v<Aim, detail::Absent>) {
        static_cast<void>(held);
        return target_design<D>(sys, Ts, aim, delay, measured, model);
    } else if constexpr (NM > 0 && NS > 0) {
        return held_at_zero<D>(sys, Ts, held, delay, measured, model);
    } else if constexpr (NM > 0) {
        static_cast<void>(held);
        return held_at_zero<D>(sys, Ts, Matrix<NY, NY, T>::identity(), delay, measured, model);
    } else {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        static_cast<void>(measured);
        static_cast<void>(held);
        static_cast<void>(model);
        SteadyStateTargetResult<NX + delay_states<Delay, NU, NY>, NU, 0, 0, T> none{};
        return set_status(none, DesignStatus::ok);
    }
}

/**
 * @brief target_with once its options fit: held_target under the measured disturbance's channel on
 *        the model of @p sys with @p delay, a regulator's holding at 0 the outputs @p held selects
 *        (an LQI's; none: every output), nullopt for an output listed out of range or twice.
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay, size_t NM, size_t NS>
[[nodiscard]] constexpr auto held_target_under(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const Spec&                              spec,
    const Delay&                             delay,
    const MeasuredDisturbance<NX, NM, T>&    measured,
    const damp::optional<Matrix<NS, NY, T>>& held
) {
    const auto channel = measured_channel<D>(sys, Ts, measured, delay);
    using Result = held_target_t<Spec, NX, NU, NY, NW, Delay, NM, T>;
    if (!channel || !held) {
        const auto m = sampled_model(sys, Ts, D, delay);
        return refused<Result>((m.status != DesignStatus::ok) ? m.status : DesignStatus::bad_weights); // the model's refusal first, as the designs'; else a non-finite B_d or a bad list
    }
    return held_target<D>(sys, Ts, spec, delay, *channel, *held);
}

/**
 * @brief steady_state_target on its options, on the model of @p sys with `delay`: held_target on
 *        the outputs the laws hold (target_spec_of: the disturbance model's, else the
 *        TrackedOutputs', else a regulator's or an LQI's under a MeasuredDisturbance) and, after the disturbance model's
 *        columns, the MeasuredDisturbance's channel on that model (measured_channel), the target
 *        every design with the same options holds. Without one (NM = 0) the channel has no
 *        columns: the target without it. With neither a disturbance model nor a TrackedOutputs nor a
 *        MeasuredDisturbance there is nothing to hold, and it does not compile.
 * @return refused as the model is (a sample time, a delay), else with DesignStatus::bad_weights
 *         for a non-finite B_d or an IntegralAction's output out of range or listed twice
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay, typename... Opts>
[[nodiscard]] constexpr auto target_with(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T Ts, const Delay& delay, const Opts&... opts) {
    steady_state_target_kinds::check<Opts...>();
    constexpr size_t NL = listed_by<kind::IntegralAction, Opts...>; // an LQI's integrated outputs, listed (0: every output)
    check_held_outputs<NU, NY, NL, Opts...>();
    constexpr bool   kModelFits = check_delays<D, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, false, Opts...>() && steady_state_target_kinds::apart<Opts...>;
    const auto       spec = target_spec_of(option<kind::Disturbance>(detail::Absent{}, opts...), option<kind::TrackedOutputs>(detail::Absent{}, opts...));
    const auto       measured = measured_of<NX, T>(opts...);
    constexpr size_t NM = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>::inputs;
    static_assert(
        !damp::is_same_v<damp::remove_cvref_t<decltype(spec)>, detail::Absent> || NM > 0,
        "steady_state_target holds the outputs a TrackedOutputs or a disturbance model lists: TrackedOutputs{} for every output, "
        "TrackedOutputs{{i, ...}} for some. With neither it is a regulator's or an LQI's, which holds nothing at r: give it a MeasuredDisturbance "
        "for the steady state under d."
    );
    if constexpr (!kModelFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        return SteadyStateTargetResult<NX, NU, 0, 0, T>{}; // the message says why: nothing further
    } else {
        const auto held = output_selector<NL, NY, T>(listed_outputs(option<kind::IntegralAction>(detail::Absent{}, opts...))); // the outputs an LQI's target holds at 0
        return held_target_under<D>(sys, Ts, spec, delay, measured, held);
    }
}

/**
 * @brief The target @p res about the point @p plant carries or an OperatingPoint among @p opts
 *        gives (point_of): its offset, the point on the target's model less target_r·y_op on the
 *        outputs it holds at r, so r is in y's units (target_at_point); refused with a failed
 *        linearization's status, and with invalid_parameter for a point that is not finite. Itself
 *        without a point.
 */
template<typename... Opts, PlantModel P, size_t NXE, size_t NU, size_t ND, size_t NZ, typename T>
[[nodiscard]] constexpr auto target_about(const P& plant, const SteadyStateTargetResult<NXE, NU, ND, NZ, T>& res, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    if constexpr (has_point<decltype(point)>) {
        using Out = SteadyStateTargetResult<NXE, NU, ND, NZ, T, true>;
        const auto map = [&] {
            if constexpr (NZ > 0) {
                return held_selector<plant_outputs<P>, T>(target_spec_of(option<kind::Disturbance>(detail::Absent{}, opts...), option<kind::TrackedOutputs>(detail::Absent{}, opts...)));
            } else {
                return Matrix<0, plant_outputs<P>, T>{}; // a regulator's target: the point itself
            }
        }();
        const Out out = target_at_point<input_delay_states<decltype(delays_of(opts...))>>(res, map, point);
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<Out>(model);
        }
        return (out.success && !point_finite(point)) ? refused<Out>(DesignStatus::invalid_parameter) : out;
    } else if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<SteadyStateTargetResult<NXE, NU, ND, NZ, T>>(model);
    } else {
        return res;
    }
}

/**
 * @brief The steady-state target of a law on a discrete plant, on its own: the maps from the
 *        disturbance and the reference to the steady state and input [x_t; u_t].
 *
 * The steady state (x_t, u_t) at which the outputs a law holds equal r under the estimated and the
 * measured disturbance, as two linear maps of d and r, solved once at design time so the runtime
 * target is two matrix–vector products. A law's design holds it as its result's `target`
 * (design::state_feedback, design::mpc: held_target, target_at_point), and this call solves it
 * alone, so the tests compare a design's target with its parts. It takes every option those
 * designs take, so a law's option pack fits it unchanged and gives the target that law holds. It
 * runs as SteadyStateTarget, `SteadyStateTarget target{res}`, as a law's `res.target` does.
 *
 * This form takes a discrete plant. It solves, for unit d and r,
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d d \\ r - C_{d,z} d \end{bmatrix}
 * @f]
 * on the filter's model of design::kalman with the same options. C_z and D_z are the rows of the
 * measured outputs the laws hold at r, those the disturbance model lists, else those a
 * TrackedOutputs lists, all of them when the one given lists none. B_d and C_d are the disturbance
 * model's channels and C_{d,z} the same rows of C_d, none without one: the target from r alone.
 * With neither a disturbance model nor a TrackedOutputs it is a regulator's target, as
 * design::state_feedback and design::mpc then are: no map of r, and the steady state under a
 * MeasuredDisturbance. Without a MeasuredDisturbance too it would hold nothing, and does not
 * compile: TrackedOutputs{} holds every output at r.
 *
 * About an operating point, the linearization as the plant or an OperatingPoint option, the maps
 * are the deviation model's, r is in y's units and the target is in absolute units, its offset
 * added (SteadyStateTargetResult::offset): the target of design::state_feedback on the same plant
 * and point, as its law's equilibrium() reports it. A linearization that failed is refused with its
 * own status.
 *
 * Offset-free control needs the steady state to exist and the augment detectable (design::kalman
 * checks it). An option of a kind given twice, a TrackedOutputs beside a disturbance model, an
 * IntegralAction beside either, two filter specs, more held outputs than inputs, or a delay on this form does not
 * compile, as in design::state_feedback and design::mpc.
 *
 * @param sys The discrete plant (Ts > 0): a StateSpace, or a linearization that carries its operating point.
 * @param opts A law's options, in any order, at most one of each kind: a disturbance model, a TrackedOutputs or a MeasuredDisturbance at least; the rest are accepted and ignored.
 * @return The target's maps and status, a SteadyStateTargetResult.
 *
 * @par Options
 * - `TrackedOutputs`: the outputs the target holds at r, in that order, every measured output when
 *   it lists none: C_z and D_z are their rows. Beside a disturbance model it does not compile:
 *   the model's .outputs are the held ones.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the target
 *   holds the outputs the model's .outputs lists, every one when it lists none, under the
 *   disturbance d̂; B_d and C_d are its channels. The model needs no filter here; a law needs one
 *   beside it. Its .walk is not read here, only checked for its size when given.
 * - `MeasuredDisturbance`: a disturbance read each tick adds its own B_d to the state rows' right
 *   side, none to the outputs', its NM columns after the disturbance model's. target_d is then the
 *   steady state per unit [d̂; d], the target design::state_feedback and design::mpc hold with the
 *   same options, and a design without one is the type it was. With neither a disturbance model
 *   nor a TrackedOutputs the target is a regulator's: the steady state that holds every output at
 *   0 under d, or with an IntegralAction an LQI's.
 * - `IntegralAction`: only its list of outputs is read. Under a MeasuredDisturbance, with neither a
 *   disturbance model nor a TrackedOutputs, the target is an LQI's, which holds at 0 the outputs it
 *   integrates (its integrators hold r). Beside a disturbance model or a TrackedOutputs it does not
 *   compile.
 * - `KalmanNoise`, `ObserverPoles`, `ObserverGain`, `Handover`, `DareCost`,
 *   `InvariantSet`, `TerminalCost`, `QPIterations`: accepted and ignored, as it does not move
 *   the target.
 * - `OperatingPoint`: r is in y's units and the target absolute.
 * - `InputLimits`, `InputRateLimits`, `OutputLimits`, `StateLimits`, `DisturbanceLimits`,
 *   `DemandLimit`: accepted and ignored. A limit does not bound the target: the law clamps its
 *   command, or its QP its plan, about the target.
 *
 * @par Errors
 * - `singular`: NZ = NU and the steady state is not unique, or NZ < NU and no steady state holds
 *   every r (the system is rank deficient).
 * - `not_converged`: the minimum-norm solve (NZ < NU) does not converge.
 * - `bad_weights`: a controlled or integrated output out of range or listed twice, or a non-finite
 *   entry of the plant, of B_d or C_d, or of a MeasuredDisturbance's B_d.
 * - `invalid_sample_time`: a continuous plant on this form.
 * - `invalid_parameter`: an operating point with an entry that is not finite.
 *
 * @par Algorithm
 * With NZ = NU the system is square and solved. With NZ < NU the solution is the minimum-norm one,
 * which must solve the system to roundoff relative to the data: a rank-deficient system leaves a
 * residual of order one and is refused. With NZ > NU no steady state holds every r, and the design
 * does not compile: a plant with more outputs than inputs lists the ones r holds, at most NU, in a
 * TrackedOutputs or the disturbance model's .outputs.
 *
 * @see "Offset-free reference tracking with model predictive control" (Maeder, Borrelli &
 *      Morari, 2009), Automatica 45(9)
 * @see "Disturbance modeling for offset-free linear model predictive control" (Muske &
 *      Badgwell, 2002), Journal of Process Control 12(5)
 */
template<PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto steady_state_target(const P& sys, const Opts&... opts) {
    return detail::target_about<Opts...>(sys, detail::target_with<detail::Domain::plant>(detail::plant_of(sys), detail::plant_scalar_t<P>{0}, detail::NoDelay{}, opts...), opts...);
}

/**
 * @brief The steady-state target of a law on a continuous plant sampled at Ts: on the discrete
 *        filter's model of design::kalman(sys, Ts, noise, opts…).
 *
 * The target of steady_state_target(sys, opts…) on the plant sampled at Ts (ZOH), with the same
 * options and the delays this form takes. It is refused as the discrete form is, and as below.
 *
 * @param sys The continuous plant (sys.Ts = 0): a StateSpace, or a linearization that carries its operating point.
 * @param Ts The law's sample period, finite and positive [s].
 * @param opts A law's options, in any order, at most one of each kind: a disturbance model, a TrackedOutputs or a MeasuredDisturbance at least, an IntegralAction, an InputDelay, an OutputDelay; the rest are accepted and ignored.
 * @return The target's maps and status on the sampled model, a SteadyStateTargetResult.
 *
 * @par Options
 * - `InputDelay`: at a steady state each delay state holds u_t.
 * - `OutputDelay`: the model is design::kalman(sys, Ts, noise, …, OutputDelay<M>{θ})'s, so each of
 *   the readings' delay states holds the steady output, the state a law with that filter anchors
 *   on.
 * - `MeasuredDisturbance`: its channel is the one design::kalman's filter takes.
 *
 * @par Errors
 * - `invalid_sample_time`: sys is already discrete, or Ts is not finite and positive.
 * - `not_converged`: the model overflows within one period.
 * - `invalid_parameter`: an InputDelay or an OutputDelay that is negative, not finite or longer
 *   than its N·Ts.
 */
template<PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto steady_state_target(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Opts&... opts) {
    return detail::target_about<Opts...>(sys, detail::target_with<detail::Domain::sampled>(detail::plant_of(sys), Ts, detail::delays_of(opts...), opts...), opts...);
}

} // namespace detail

} // namespace design

namespace detail {

/**
 * @brief The stores of a target's offset and of its r at the operating point, from the target's
 *        store parameter @p S: the two @p S names (S::Offset and S::Reference, a `constexpr`
 *        design's constants of the type), else @p S itself for the offset and a column member
 *        for r
 */
template<typename S, size_t NZ, typename T>
struct TargetPointStores {
    using Offset = S;                ///< The offset's store
    using Reference = ColVec<NZ, T>; ///< The store of r at the point
};

/** @brief A store parameter that names both stores. */
template<typename S, size_t NZ, typename T>
    requires requires {
        typename S::Offset;
        typename S::Reference;
    }
struct TargetPointStores<S, NZ, T> {
    using Offset = S::Offset;       ///< The offset's store
    using Reference = S::Reference; ///< The store of r at the point
};

} // namespace detail

/** @brief A state and the input at it: a steady state (SteadyStateTarget), or a point of a reference trajectory (OutputInverse). */
template<size_t NX, size_t NU, typename T>
struct TargetPoint {
    ColVec<NX, T> x{}; ///< x_t
    ColVec<NU, T> u{}; ///< u_t
};

/**
 * @brief The steady-state target at run time: (x_t, u_t) from the reference and the estimated
 *        disturbance, two matrix–vector products, and the re-anchoring of a FixedGainObserver on it.
 *
 * Shared by the laws that track through a target (an LQR, LQG or MPC with TrackedOutputs or a
 * disturbance model): equilibrium() for a law on the absolute state, anchor() for one on the
 * estimator's deviation (ND > 0).
 *
 * About an operating point (OP: a law's design on a linearization, or with an OperatingPoint
 * option) the target is absolute: r is in y's units and equilibrium()
 * returns the state and input themselves, the offset added (SteadyStateTargetResult::offset).
 *
 * anchor() does not form that absolute target. The filter about the same point stores its anchor
 * less the point, so the anchor is the target's move from the point,
 * target_d·d̂ + target_r·(r − r_op), which anchor() forms with r − r_op first (reference_at) and
 * hands over as it is (FixedGainObserver::anchor_from_point). target_r·r + offset would round
 * that move at x_op's resolution, 2.4e-4 in float at x_op = 4096, and a law's gain multiplies the
 * filter's deviation from the anchor. r_op is @c reference, held where the target anchors a
 * filter.
 *
 * @tparam NX States of the filter's model before the disturbance; ND Disturbance states;
 *            NZ Controlled outputs (0: a regulator's target, TargetR then any empty type)
 * @tparam OP Whether the target is about an operating point (offset; false: none)
 * @tparam OffsetStore The offset's store: a column member, r at the point then a column member too; or a type that names
 *                     both stores, `Offset` and `Reference`, a `constexpr` design's constants of the type, their zeros no code
 *                     (detail::TargetPointStores)
 */
template<
    size_t NX, size_t NU, size_t ND, size_t NZ, typename T = float, typename TargetD = Matrix<NX + NU, ND, T>, typename TargetR = Matrix<NX + NU, NZ, T>, bool OP = false,
    typename OffsetStore = ColVec<NX + NU, T>>
struct SteadyStateTarget {
    using OffsetColumn = detail::TargetPointStores<OffsetStore, NZ, T>::Offset;       ///< The offset's store
    using ReferenceColumn = detail::TargetPointStores<OffsetStore, NZ, T>::Reference; ///< The store of r at the point
    using Offset = detail::maybe<OP, OffsetColumn, detail::OffSlot::target_offset>;
    static constexpr bool kReference = OP && NZ > 0 && ND > 0 && !damp::is_same_v<ReferenceColumn, detail::Off<detail::OffSlot::target_reference>>; ///< The target holds r at the point: about one, with a reference and a disturbance to anchor a filter under, where its store parameter keeps one (a law whose d is measured only reads none)
    using Reference = detail::maybe<kReference, ReferenceColumn, detail::OffSlot::target_reference>;

    [[no_unique_address]] TargetD   target_d{};  ///< [x_t; u_t] per unit d̂
    [[no_unique_address]] TargetR   target_r{};  ///< [x_t; u_t] per unit r
    [[no_unique_address]] Offset    offset{};    ///< [x_t; u_t] at r = 0 and d = 0 about an operating point (OP): the point less target_r·y_op, so the target is absolute
    [[no_unique_address]] Reference reference{}; ///< r at the operating point, the held outputs' y_op, where the target anchors a filter (OP, ND > 0): what anchor() takes off r

    constexpr SteadyStateTarget() = default;

    /**
     * @brief From a design's target, a law's res.target (any scalar), into the maps' stores: dense members,
     *        or the nonzeros of a `constexpr` design's (a constant store is the type's and takes
     *        none). A failed design does not compile when constant-evaluated.
     */
    template<typename U>
        requires(damp::constructible_from<TargetD, Matrix<NX + NU, ND, T>> && damp::constructible_from<TargetR, Matrix<NX + NU, NZ, T>>)
    constexpr SteadyStateTarget(const design::SteadyStateTargetResult<NX, NU, ND, NZ, U, OP>& result) // NOLINT
        : target_d(TargetD(result.target_d.template as<T>())), target_r(TargetR(result.target_r.template as<T>())) {
        if constexpr (OP) {
            offset = OffsetColumn(result.offset.template as<T>());
        }
        if constexpr (kReference) {
            reference = ReferenceColumn(result.reference.template as<T>());
        }
        if (!result.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(result.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
    }

    /**
     * @brief The steady state (x_t, u_t) that holds z = @p r under the disturbance @p d (a
     *        regulator's, NZ = 0: under d alone); absolute about an operating point, r in y's units
     */
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> equilibrium(const ColVec<NZ, T>& r, const ColVec<ND, T>& d = ColVec<ND, T>{}) const {
        if constexpr (OP) {
            return split(detail::plus_column(moved(r, d), offset)); // about the point: absolute
        } else {
            return split(moved(r, d));
        }
    }

    /**
     * @brief The steady state's move with @p r and @p d from where it is at r = 0 and d = 0:
     *        equilibrium(r, d) less the offset about an operating point, equilibrium(r, d) itself
     *        without one. What a law adds to a planned trajectory of its own, absolute, under a
     *        measured disturbance.
     */
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> shift(const ColVec<NZ, T>& r, const ColVec<ND, T>& d = ColVec<ND, T>{}) const { return split(moved(r, d)); }

    /**
     * @brief @p r less its value at the operating point, the difference formed before the maps
     *        multiply it (detail::formed): the reference anchor() runs the target's move on. @p r
     *        itself (no copy) where the target holds no reference.
     */
    [[nodiscard]] constexpr decltype(auto) reference_at(const ColVec<NZ, T>& r) const {
        if constexpr (kReference) {
            return detail::formed(detail::minus_column(r, reference));
        } else {
            return (r);
        }
    }

    /**
     * @brief Move @p estimator's anchor to the target for @p r about the reference point
     *        (@p x_ref, @p u_ref) under its d̂: x_a = x_t + x*, u_a = u_t + u*.
     *
     * @p r is in y's units, absolute about an operating point, and the estimator is one about the
     * same point; x* and u* are a difference from the target, no point in them. About a point the
     * anchor is the target's move from it with r − r_op (anchor_shift), handed over as it is: the
     * estimator's anchor, and the deviation a law's gain multiplies, are those of the same target
     * and filter on deviations by hand. anchor_state() and anchor_input() report
     * the anchor absolute. A target and an estimator of which one runs about a point and the other
     * not do not compile.
     */
    template<typename Estimator>
        requires(ND > 0)
    constexpr void anchor(
        Estimator&           estimator,
        const ColVec<NZ, T>& r,
        const ColVec<NX, T>& x_ref = ColVec<NX, T>{},
        const ColVec<NU, T>& u_ref = ColVec<NU, T>{}
    ) const {
        static_assert(same_point<Estimator>(), "The target and the estimator are about the same operating point: give it to both designs (the law's design, whose res.target this is, and design::kalman or design::observer), or to neither.");
        if constexpr (OP) {
            static_cast<void>(anchor_shift(estimator, reference_at(r), x_ref, u_ref));
        } else {
            const auto p = equilibrium(r, estimator.disturbance_estimate());
            estimator.anchor(ColVec<NX, T>(p.x + x_ref), ColVec<NU, T>(p.u + u_ref), x_ref, u_ref);
        }
    }

    /**
     * @brief anchor(estimator, r, x_ref, u_ref) under the measured disturbance @p d too: the target
     *        for @p r under [d̂; d], its last NM columns d's, and the estimator's anchor input [u_a; d],
     *        its measured inputs after u (design::kalman with a MeasuredDisturbance), so its next
     *        predict moves the deviation by B_d·(d⁺ − d) as d changes.
     */
    template<typename Estimator, size_t NM>
        requires(NM > 0 && NM < ND)
    constexpr void anchor(Estimator& estimator, const ColVec<NZ, T>& r, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d) const {
        static_assert(same_point<Estimator>(), "The target and the estimator are about the same operating point: give it to both designs (the law's design, whose res.target this is, and design::kalman or design::observer), or to neither.");
        if constexpr (OP) {
            static_cast<void>(anchor_shift(estimator, reference_at(r), x_ref, u_ref, d));
        } else {
            const auto               d_hat = estimator.disturbance_estimate();
            const auto               p = equilibrium(r, detail::stacked(d_hat, d));
            const ColVec<NU + NM, T> u_a = detail::stacked(ColVec<NU, T>(p.u + u_ref), d);
            estimator.anchor(ColVec<NX, T>(p.x + x_ref), u_a, x_ref, detail::stacked(u_ref, ColVec<NM, T>{}));
        }
    }

    /**
     * @brief Move @p estimator's anchor to the target's move from the operating point with
     *        @p r_move, a reference less its value at the point, about (@p x_ref, @p u_ref) under
     *        its d̂: anchor()'s work about a point, for a law that holds r at the point itself
     *        (an MPC, whose QP reads r − r_op too).
     *
     * x_a − x_op = x_t + x* and u_a − u_op = u_t + u*, with (x_t, u_t) = shift(r_move, d̂): no
     * point in the sum, and the estimator takes it as it is (anchor_from_point). Without a point
     * @p r_move is r and this is anchor().
     *
     * @return The anchor as a move from the point, x_ref and u_ref added: what a law about the
     *         point is posed about
     */
    template<typename Estimator>
        requires(ND > 0)
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> anchor_shift(
        Estimator&           estimator,
        const ColVec<NZ, T>& r_move,
        const ColVec<NX, T>& x_ref = ColVec<NX, T>{},
        const ColVec<NU, T>& u_ref = ColVec<NU, T>{}
    ) const {
        TargetPoint<NX, NU, T> p = shift(r_move, estimator.disturbance_estimate());
        p.x += x_ref;
        p.u += u_ref;
        estimator.anchor_from_point(p.x, p.u, x_ref, u_ref);
        return p;
    }

    /** @brief anchor_shift(estimator, r_move, x_ref, u_ref) under the measured disturbance @p d too, as anchor()'s form with d: the estimator's anchor input is [u_a − u_op; d]. */
    template<typename Estimator, size_t NM>
        requires(NM > 0 && NM < ND)
    [[nodiscard]] constexpr TargetPoint<NX, NU, T> anchor_shift(Estimator& estimator, const ColVec<NZ, T>& r_move, const ColVec<NX, T>& x_ref, const ColVec<NU, T>& u_ref, const ColVec<NM, T>& d) const {
        TargetPoint<NX, NU, T> p = shift(r_move, detail::stacked(estimator.disturbance_estimate(), d));
        p.x += x_ref;
        p.u += u_ref;
        estimator.anchor_from_point(p.x, detail::stacked(p.u, d), x_ref, detail::stacked(u_ref, ColVec<NM, T>{}));
        return p;
    }

private:
    /** @brief Whether @p Estimator runs about an operating point exactly when the target does: the anchor's units agree. */
    template<typename Estimator>
    [[nodiscard]] static constexpr bool same_point() {
        constexpr bool about = requires(const Estimator& e) { e.operating_point(); };
        return about == OP;
    }

    /** @brief target_d·@p d + target_r·@p r, stacked [x_t; u_t]: no offset. */
    [[nodiscard]] constexpr ColVec<NX + NU, T> moved(const ColVec<NZ, T>& r, const ColVec<ND, T>& d) const {
        ColVec<NX + NU, T> s{};
        if constexpr (ND > 0 && NZ > 0) {
            s = (target_d * d) + (target_r * r);
        } else if constexpr (ND > 0) {
            static_cast<void>(r);
            s = target_d * d; // no map of r: TargetR may hold nothing
        } else if constexpr (NZ > 0) {
            static_cast<void>(d);
            s = target_r * r;
        } else {
            static_cast<void>(r);
            static_cast<void>(d);
        }
        return s;
    }

    /** @brief [x_t; u_t] @p s as the state and the input. */
    [[nodiscard]] static constexpr TargetPoint<NX, NU, T> split(const ColVec<NX + NU, T>& s) {
        TargetPoint<NX, NU, T> p{};
        for (size_t i = 0; i < NX; ++i) {
            p.x(i) = s(i);
        }
        for (size_t i = 0; i < NU; ++i) {
            p.u(i) = s(NX + i);
        }
        return p;
    }
};

/** @brief Deduce the target from its design, keeping the result's scalar: SteadyStateTarget target{res.as<float>()}. */
template<size_t NX, size_t NU, size_t ND, size_t NZ, typename T, bool OP>
SteadyStateTarget(const design::SteadyStateTargetResult<NX, NU, ND, NZ, T, OP>&) -> SteadyStateTarget<NX, NU, ND, NZ, T, Matrix<NX + NU, ND, T>, Matrix<NX + NU, NZ, T>, OP>;

} // namespace damp
