// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file target_design.hpp
 * @brief The designs' solve for the steady-state target a law tracks through, SteadyStateTargetResult (controllers/detail/steady_state_target.hpp)
 *
 * The target holds the controlled outputs @f$ z = C_z x + D_z u + C_{d,z} \hat d @f$ (rows of
 * the measured outputs) at y_ref under the estimated disturbance:
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d\hat d \\ y_{\mathrm{ref}} - C_{d,z}\hat d \end{bmatrix},
 * @f]
 * solved once at design time for unit d and y_ref, so the runtime target is two matrix–vector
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
#include "damp/controllers/detail/lq_parts.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/matrix/svd.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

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
 * @brief The outputs a target under @p Aim (target_spec_of) holds at y_ref: those a disturbance model or
 *        a TrackedOutputs lists, every output when it lists none; none for a regulator
 *        (Absent), which takes no y_ref.
 */
template<typename Aim, size_t NY>
inline constexpr size_t reference_outputs = damp::is_same_v<Aim, detail::Absent> ? 0 : target_outputs<Aim, NY>;

/** @brief The disturbance model @p spec holding the outputs @p held lists (a TrackedOutputs; every output when it lists none), in place of the ones it lists itself. */
template<template<size_t, size_t, typename> class Model, size_t NL, size_t NDW, typename T, size_t NZ>
[[nodiscard]] constexpr Model<NZ, NDW, T> disturbance_on(const Model<NL, NDW, T>& spec, const TrackedOutputs<NZ>& held) {
    Model<NZ, NDW, T> out{};
    out.walk = spec.walk;
    if constexpr (NZ > 0) {
        for (size_t i = 0; i < NZ; ++i) {
            out.outputs[i] = held.outputs[i];
        }
    }
    return out;
}

/** @brief A CustomDisturbance's. */
template<size_t NX, size_t NY, size_t ND, size_t NL, typename T, size_t NDW, size_t NZ>
[[nodiscard]] constexpr CustomDisturbance<NX, NY, ND, NZ, T, NDW> disturbance_on(const CustomDisturbance<NX, NY, ND, NL, T, NDW>& spec, const TrackedOutputs<NZ>& held) {
    CustomDisturbance<NX, NY, ND, NZ, T, NDW> out{};
    out.Bd = spec.Bd;
    out.Cd = spec.Cd;
    out.walk = spec.walk;
    if constexpr (NZ > 0) {
        for (size_t i = 0; i < NZ; ++i) {
            out.outputs[i] = held.outputs[i];
        }
    }
    return out;
}

/** @brief No list beside the model: the model as given. */
template<typename Spec, typename Held>
[[nodiscard]] constexpr Spec disturbance_on(const Spec& spec, const Held& /*held*/) {
    return spec;
}

/**
 * @brief The option a target is designed on, from a design's disturbance model and TrackedOutputs, the
 *        one pick of every design: the disturbance model, on the outputs a TrackedOutputs beside it
 *        lists, else on its own, else the outputs a TrackedOutputs @p held lists (every output when it lists none), else
 *        Absent, a regulator, which holds nothing at y_ref. Anything else in either place (a
 *        Absent, an IntegralAction, an option left out) is neither.
 */
template<typename Spec, typename Held>
[[nodiscard]] constexpr auto target_spec_of(const Spec& spec, const Held& held) {
    static_cast<void>(spec);
    static_cast<void>(held);
    if constexpr (DisturbanceModel<Spec>) {
        return disturbance_on(spec, held);
    } else if constexpr (OptionOf<Held, kind::TrackedOutputs>) {
        return held;
    } else {
        return detail::Absent{};
    }
}

/** @brief The outputs an IntegralAction @p action lists, as the target's: the law's y_ref addresses them in feedforward too. */
template<typename Action>
[[nodiscard]] constexpr TrackedOutputs<outputs_listed<Action>> tracked_by(const Action& action) {
    TrackedOutputs<outputs_listed<Action>> out{};
    if constexpr (outputs_listed<Action> > 0) {
        for (size_t i = 0; i < outputs_listed<Action>; ++i) {
            out.outputs[i] = action.outputs[i];
        }
    }
    return out;
}

/**
 * @brief The outputs a call's options @p opts track, y_ref's, as a TrackedOutputs: the one given; without
 *        one every output beside both an IntegralAction and a disturbance model, whose lists then
 *        share them out, and the outputs an IntegralAction alone lists. Absent for none: a disturbance
 *        model alone lists its own, and a regulator tracks nothing.
 */
template<typename... Opts>
[[nodiscard]] constexpr auto tracked_of(const Opts&... opts) {
    if constexpr (option_count<kind::TrackedOutputs, Opts...> == 0 && option_count<kind::IntegralAction, Opts...> > 0) {
        if constexpr (option_count<kind::Disturbance, Opts...> > 0) {
            (static_cast<void>(opts), ...);
            return TrackedOutputs<0>{};
        } else {
            return tracked_by(the<kind::IntegralAction>(opts...));
        }
    } else {
        return option<kind::TrackedOutputs>(detail::Absent{}, opts...);
    }
}

/** @brief What a call's options @p opts hold at y_ref: target_spec_of's pick on the outputs they track (tracked_of). */
template<typename... Opts>
[[nodiscard]] constexpr auto target_aim(const Opts&... opts) {
    return target_spec_of(option<kind::Disturbance>(detail::Absent{}, opts...), tracked_of(opts...));
}

/**
 * @brief How many outputs the target of a design with @p Opts holds, at y_ref or at 0: the tracked ones
 *        (target_aim); with none the design is a regulator, whose target under a
 *        MeasuredDisturbance holds every output at 0, and which has none without one. An
 *        IntegralAction alone holds its @p NI integrated ones.
 */
template<size_t NU, size_t NY, size_t NI, typename... Opts>
consteval size_t held_count() {
    using Aim = damp::remove_cvref_t<decltype(target_aim(damp::declval<const Opts&>()...))>;
    if constexpr (NI > 0 && option_count<kind::TrackedOutputs, Opts...> == 0 && option_count<kind::Disturbance, Opts...> == 0) {
        return NI;
    } else if constexpr (!damp::is_same_v<Aim, detail::Absent>) {
        return target_outputs<Aim, NY>;
    } else if constexpr (option_count<kind::MeasuredDisturbance, Opts...> > 0) {
        return NY;
    } else {
        return 0;
    }
}

/** @brief An IntegralAction and a disturbance model among @p Opts each list their own tracked outputs: neither lists none, which would take them all. True with one of them or none. */
template<typename... Opts>
inline constexpr bool offset_shares_apart = option_count<kind::IntegralAction, Opts...> == 0 || option_count<kind::Disturbance, Opts...> == 0
                                         || (outputs_listed<option_t<kind::IntegralAction, detail::Absent, Opts...>> > 0
                                             && outputs_listed<option_t<kind::Disturbance, detail::Absent, Opts...>> > 0);

/** @brief How many tracked outputs an IntegralAction and a disturbance model among @p Opts list together: none for one that lists none, or is left out. */
template<typename... Opts>
inline constexpr size_t offset_listed = outputs_listed<option_t<kind::IntegralAction, detail::Absent, Opts...>> + outputs_listed<option_t<kind::Disturbance, detail::Absent, Opts...>>;

/** @brief The outputs an IntegralAction and a disturbance model among @p Opts list are at most as many as the target holds (held_count), or it holds none. */
template<size_t NU, size_t NY, size_t NI, typename... Opts>
inline constexpr bool offset_shares_fit = held_count<NU, NY, NI, Opts...>() == 0 || offset_listed<Opts...> <= held_count<NU, NY, NI, Opts...>();

/** @brief The target of a design with @p Opts, on a plant with @p NU inputs and @p NY outputs and a law with @p NI integrators, holds at most one output per input (held_count). */
template<size_t NU, size_t NY, size_t NI, typename... Opts>
inline constexpr bool target_holdable = held_count<NU, NY, NI, Opts...>() <= NU;

/**
 * @brief The compile-time check of the outputs a design's target holds, the same in every design
 *        with one (design::state_feedback, design::mpc, steady_state_target): at most NU of them,
 *        and an IntegralAction and a disturbance model each on a share of them, by their counts.
 *        Which ones they are is a value, checked by offset_free_share.
 *
 * A steady state holds at most one output per input: with more, none holds them all, and the
 * nearest one in least squares holds none of them, so a design that asks for more does not
 * compile and names the outputs it holds. A regulator (no disturbance model, no TrackedOutputs) has a target
 * only under a MeasuredDisturbance, which holds every output at 0, or, on an LQI, its @p NI
 * integrated outputs (0: no IntegralAction). Each condition is a predicate of its own
 * (offset_shares_apart, offset_shares_fit, target_holdable), which tests/test_refusals.cpp checks.
 */
template<size_t NU, size_t NY, size_t NI, typename... Opts>
constexpr void check_held_outputs() {
    static_assert(
        offset_shares_apart<Opts...>,
        "An IntegralAction and a disturbance model each remove the offset of their own tracked outputs, and one that lists none takes them all: "
        "list each one's, IntegralAction{.Q = ..., .outputs = {i, ...}} and InputDisturbance{{j, ...}}, no output in both."
    );
    static_assert(
        offset_shares_fit<NU, NY, NI, Opts...>,
        "An IntegralAction and a disturbance model list tracked outputs, the ones of the TrackedOutputs{{i, ...}} beside them (every output without one), and no output twice: "
        "together at most as many as are tracked."
    );
    static_assert(
        target_holdable<NU, NY, NI, Opts...>,
        "No steady state holds more outputs than the plant has inputs: list the ones the target holds, at most one per input, "
        "TrackedOutputs{{i, ...}} (y_ref = 0 for a regulator under a MeasuredDisturbance) or a disturbance model's .outputs = {i, ...}; "
        "an LQI holds its IntegralAction's .outputs."
    );
}

/** @brief How many of @p NZ tracked outputs an option @p Opt beside them acts on: those it lists, every one when it lists none, none for an option left out (Absent). */
template<typename Opt, size_t NZ>
inline constexpr size_t share_count = damp::is_same_v<Opt, detail::Absent> ? 0 : ((outputs_listed<Opt> > 0) ? outputs_listed<Opt> : NZ);

/**
 * @brief The shares of the NZ tracked outputs an IntegralAction (NI) and a disturbance model act on
 *        (offset_free_share). @p NS counts both where they leave a tracked output out of a
 *        disturbance model's correction, and is 0 where d̂ corrects every one.
 */
template<size_t NI, size_t NS, size_t NZ, size_t NY, typename T>
struct OffsetFreeShare {
    damp::array<size_t, NI> integrated{};             ///< The entry of y_ref integrator i reads: the tracked output it is on
    Matrix<NS, NY, T>       corrected{};              ///< The outputs the target holds under d̂, as a map of y (NS = 0: every tracked one)
    DesignStatus            status{DesignStatus::ok}; ///< bad_index_lists where a list is out of range or has an output twice, or the lists do not share the tracked outputs out
};

/**
 * @brief Places the outputs @p option lists among the @p tracked ones, entry i on tracked output z
 *        through @p place(i, z), every tracked one in order where it lists none. @p taken marks the
 *        tracked outputs an option already placed; @p status becomes bad_index_lists where a listed
 *        output is out of range, listed twice, not tracked, or the other option's, and nothing after
 *        it is placed.
 */
template<size_t NY, typename Option, typename Tracked, size_t NZ, typename Place>
constexpr void share_outputs(const Option& option, const Tracked& tracked, damp::array<bool, NZ>& taken, DesignStatus& status, const Place& place) {
    if constexpr (outputs_listed<Option> > 0) {
        const auto rows = selected_outputs<NY>(listed_outputs(option));
        if (!rows) {
            status = DesignStatus::bad_index_lists; // out of range or listed twice, as a TrackedOutputs'
            return;
        }
        for (size_t i = 0; i < rows->size(); ++i) {
            size_t z = 0;
            while (z < NZ && tracked[z] != (*rows)[i]) {
                ++z;
            }
            if (z == NZ || taken[z]) {
                status = DesignStatus::bad_index_lists; // not tracked, or the other option's
                return;
            }
            taken[z] = true;
            place(i, z);
        }
    } else {
        for (size_t z = 0; z < NZ; ++z) {
            place(z, z);
        }
    }
}

/**
 * @brief How an IntegralAction @p action and a disturbance model @p model (Absent: none) share the
 *        outputs @p aim tracks: each acts on the ones it lists, every one when it lists none
 *
 * An output both leave out is tracked in feedforward alone: the target then holds y_ref there under no
 * disturbance, so a load leaves an offset. The integrated outputs are held under d̂ with the model's
 * own, so a move of d̂ does not reach the integrators as an error.
 */
template<size_t NY, typename T, typename Aim, typename Action, typename Model>
[[nodiscard]] constexpr auto offset_free_share(const Aim& aim, const Action& action, const Model& model) {
    constexpr size_t                   NZ = reference_outputs<Aim, NY>;
    constexpr size_t                   NI = share_count<Action, NZ>;
    constexpr size_t                   ND = share_count<Model, NZ>;
    constexpr size_t                   NS = (ND > 0 && NI + ND < NZ) ? NI + ND : 0;
    OffsetFreeShare<NI, NS, NZ, NY, T> out{};
    if constexpr (NI + ND > 0) {
        const auto tracked = selected_outputs<NY>(listed_outputs(aim));
        if (!tracked) {
            return out; // the target refuses its own list
        }
        damp::array<bool, NZ> taken{};
        if constexpr (NI > 0) {
            share_outputs<NY>(action, *tracked, taken, out.status, [&](size_t i, size_t z) {
                out.integrated[i] = z;
                if constexpr (NS > 0) {
                    out.corrected(i, (*tracked)[z]) = T{1};
                }
                if (NI == NZ && i != z) {
                    out.status = DesignStatus::bad_index_lists; // every tracked output in another order: the integrators read y_ref as it is
                }
            });
        }
        if constexpr (ND > 0) {
            if (out.status == DesignStatus::ok) {
                share_outputs<NY>(model, *tracked, taken, out.status, [&](size_t i, size_t z) {
                    if constexpr (NS > 0) {
                        out.corrected(NI + i, (*tracked)[z]) = T{1};
                    } else {
                        static_cast<void>(i);
                        static_cast<void>(z);
                    }
                });
            }
        }
    }
    return out;
}

/**
 * @brief The kinds of option steady_state_target takes: every option of design::state_feedback and
 *        design::mpc, in their groups, so a law's pack fits its target. The model features (a
 *        disturbance model, TrackedOutputs, MeasuredDisturbance, the delays) make the target, and
 *        so does an IntegralAction's list of outputs, the ones an LQI's target holds at 0 under a
 *        measured d; the rest (a filter spec and its InitialEstimate, the limits, an AntiWindup,
 *        Handover, an MPC's terminal option, QP budget, integer inputs, held moves, and DisturbancePreview, a Require)
 *        leave it as it is and are ignored.
 */
using steady_state_target_kinds = option_set<
    kind::InputDelay,
    kind::OutputDelay,
    kind::IntegralAction,
    kind::IntegralLimits,
    kind::AntiWindup,
    kind::SetpointWeights,
    kind::Disturbance,
    kind::TrackedOutputs,
    kind::MeasuredDisturbance,
    one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>,
    kind::ActuatorLimits,
    kind::ActuatorRateLimits,
    kind::DisturbanceLimits,
    kind::Handover,
    kind::OutputLimits,
    kind::StateLimits,
    kind::CoupledLimits,
    kind::Terminal,
    kind::QPIterations,
    kind::IntegerInputs,
    kind::SlackWeight,
    kind::HoldSteps,
    kind::DisturbancePreview,
    kind::OperatingPoint,
    kind::InitialEstimate,
    kind::Require>;

/**
 * @brief The target maps of a model: [A − I, B; C_z, D_z]·[x_t; u_t] = [−B_d·d; y_ref − C_{d,z}·d]
 *        solved for unit d and y_ref, @p M the left side (see steady_state_target): square with
 *        NZ = NU, the minimum-norm solution with fewer. More (NZ > NU) does not reach it from a
 *        design: check_held_outputs refuses it at compile time.
 */
template<size_t NXE, size_t NU, size_t NZ, size_t ND, typename T>
constexpr SteadyStateTargetResult<NXE, NU, ND, NZ, T> target_solve(const Matrix<NXE + NZ, NXE + NU, T>& M, const Matrix<NXE, ND, T>& Bd, const Matrix<NZ, ND, T>& Cdz) {
    using Result = SteadyStateTargetResult<NXE, NU, ND, NZ, T>;
    //! d enters the state update through B_d and the controlled outputs through their C_d rows:
    //! z = C_z x + D_z u + C_{d,z} d is held at y_ref.
    Matrix<NXE + NZ, ND, T> rhs_d{};
    mat::block<NXE, ND>(rhs_d, 0, 0) = -Bd;
    for (size_t i = 0; i < NZ; ++i) {
        for (size_t j = 0; j < ND; ++j) {
            rhs_d(NXE + i, j) = -Cdz(i, j);
        }
    }
    Matrix<NXE + NZ, NZ, T> rhs_r{};
    mat::block<NZ, NZ>(rhs_r, NXE, 0) = Matrix<NZ, NZ, T>::identity();
    Result out{};
    if constexpr (NZ == NU) {
        const auto td = mat::solve(M, rhs_d);
        const auto tr = mat::solve(M, rhs_r);
        if (!td || !tr) {
            return refused<Result>(DesignStatus::singular); // no unique steady state for these outputs
        }
        out.target_d = td.value();
        out.target_y_ref = tr.value();
    } else {
        const auto Mp = mat::pseudo_inverse(M);
        if (!Mp) {
            return refused<Result>(DesignStatus::not_converged); // its sweeps ran out: M is finite here
        }
        out.target_d = *Mp * rhs_d;
        out.target_y_ref = *Mp * rhs_r;
        {
            //! NZ < NU: a steady state holds y_ref only if [A − I, B; C_z, D_z] has full row rank. The
            //! minimum-norm solution must then solve the system to roundoff (relative to ‖M‖·‖T‖,
            //! which carries the conditioning); a rank-deficient M leaves an O(1) residual.
            const T tol = static_cast<T>(NXE + NU) * T{64} * eps<T>();
            const T res_d = Matrix<NXE + NZ, ND, T>((M * out.target_d) - rhs_d).norm();
            const T res_r = Matrix<NXE + NZ, NZ, T>((M * out.target_y_ref) - rhs_r).norm();
            if (!(res_d <= tol * ((M.norm() * out.target_d.norm()) + rhs_d.norm())) || !(res_r <= tol * ((M.norm() * out.target_y_ref.norm()) + rhs_r.norm()))) {
                return refused<Result>(DesignStatus::singular); // no steady state holds every y_ref
            }
        }
    }
    return set_status(out, DesignStatus::ok);
}

/** @brief [A − I, B; C_z, D_z] of a model, C_z and D_z its outputs @p Cz, @p Dz held at y_ref. */
template<size_t NXE, size_t NU, size_t NZ, typename T>
constexpr Matrix<NXE + NZ, NXE + NU, T> target_system(
    const Matrix<NXE, NXE, T>& A,
    const Matrix<NXE, NU, T>&  B,
    const Matrix<NZ, NXE, T>&  Cz,
    const Matrix<NZ, NU, T>&   Dz
) {
    Matrix<NXE + NZ, NXE + NU, T> M{};
    mat::block<NXE, NXE>(M, 0, 0) = A - Matrix<NXE, NXE, T>::identity();
    mat::block<NXE, NU>(M, 0, NXE) = B;
    mat::block<NZ, NXE>(M, NXE, 0) = Cz;
    mat::block<NZ, NU>(M, NXE, NXE) = Dz;
    return M;
}

/**
 * @brief The target maps on the filter's model of @p sys under the options (see
 *        steady_state_target), in the plant's time domain (@p D plant) or sampled at @p Ts,
 *        with the delay states of @p delay. @p measured, a measured disturbance's channel on
 *        the same model (measured_channel), adds its NM columns after the disturbance model's: target_d is
 *        then [x_t; u_t] per unit [d̂; d], and the measured d reaches no reading directly.
 *        @p model is that model when the caller has sampled it already (sampled_model(sys, Ts,
 *        D, delay)), else null. With @p corrected rows (OffsetFreeShare), d̂ moves the target to hold
 *        those outputs alone, by the minimum-norm solution, and y_ref is held on every one.
 *        @p channels are the disturbance model's channels on that model when the caller has worked
 *        them out (model_channels, as for its filter), else null.
 */
template<Domain D, StateSpaceModel Sys, typename Spec, typename Delay = NoDelay, size_t NM = 0, size_t NS = 0>
[[nodiscard]] constexpr auto target_design(
    const Sys&                                                                                            sys,
    typename Sys::scalar                                                                                  Ts,
    const Spec&                                                                                           spec,
    const Delay&                                                                                          delay = Delay{},
    const Matrix<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, NM, typename Sys::scalar>& measured = {},
    const sampled_model_t<Sys, Delay>*                                                                    model = nullptr,
    const Matrix<NS, Sys::outputs, typename Sys::scalar>&                                                 corrected = {},
    const channels_t<Spec, Delay, Sys>*                                                                   channels = nullptr
) {
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr size_t NXE = Sys::states + delay_states<Delay, NU, NY>;
    constexpr size_t ND = disturbance_states<Spec, NU, NY, Sys::process_noises>;
    constexpr size_t NZ = target_outputs<Spec, NY>;
    using Result = SteadyStateTargetResult<NXE, NU, ND + NM, NZ, T>;
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const auto rows = selected_outputs<NY>(listed_outputs(spec));
    if (!rows) {
        return refused<Result>(DesignStatus::bad_index_lists); // a controlled output out of range or listed twice
    }
    const auto ch = (channels != nullptr) ? *channels : model_channels<D>(spec, sys, m, Ts, delay); // the filter's: d on a late reading as it was when taken
    if (ch.status != DesignStatus::ok) {
        return refused<Result>(ch.status); // a non-finite B_d or C_d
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
    Result out = target_solve<NXE, NU>(target_system(m.law.A, m.law.B, Cz, Dz), side_by_side(ch.Bd, measured), Cdz);
    if constexpr (NS > 0 && ND > 0) {
        if (out.success) {
            const auto under_d = target_solve<NXE, NU>(
                target_system(m.law.A, m.law.B, Matrix<NS, NXE, T>(corrected * m.law.C), Matrix<NS, NU, T>(corrected * m.law.D)), ch.Bd, Matrix<NS, ND, T>(corrected * ch.Cd)
            );
            if (!under_d.success) {
                return refused<Result>(under_d.status);
            }
            mat::block<NXE + NU, ND>(out.target_d, 0, 0) = under_d.target_d;
        }
    }
    out.outputs = *rows;
    return out;
}

/**
 * @brief The target of a regulator, a law with no y_ref, under a
 *        measured disturbance alone: the steady state that holds every output at 0 under d on the
 *        model of @p sys with @p delay, @p measured the disturbance's channel on it. Only its
 *        map of d is kept (target_y_ref has no columns).
 *        @p model is that model when the caller has sampled it already, else null.
 */
template<Domain D, StateSpaceModel Sys, typename Delay, size_t NM>
constexpr SteadyStateTargetResult<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, Sys::inputs, NM, 0, typename Sys::scalar> held_at_zero(
    const Sys&                                                                                            sys,
    typename Sys::scalar                                                                                  Ts,
    const Delay&                                                                                          delay,
    const Matrix<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, NM, typename Sys::scalar>& measured,
    const sampled_model_t<Sys, Delay>*                                                                    model = nullptr
) {
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    constexpr size_t NXE = Sys::states + delay_states<Delay, NU, NY>;
    using Result = SteadyStateTargetResult<NXE, NU, NM, 0, T>;
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const auto full = target_solve<NXE, NU>(target_system(m.law.A, m.law.B, m.law.C, m.law.D), measured, Matrix<NY, NM, T>{});
    Result     out{};
    out.target_d = full.target_d;
    return set_status(out, full.status);
}

/**
 * @brief The outputs a target under @p spec holds, as a map of y: a 1 in row i at the i-th held
 *        output, every output in order where it lists none. y_ref's map of y at an operating point
 *        (target_offset); zero for a list the target refuses.
 */
template<size_t NY, typename T, typename Spec>
constexpr Matrix<target_outputs<Spec, NY>, NY, T> held_selector(const Spec& spec) {
    Matrix<target_outputs<Spec, NY>, NY, T> S{};
    if (const auto rows = selected_outputs<NY>(listed_outputs(spec))) {
        for (size_t i = 0; i < target_outputs<Spec, NY>; ++i) {
            S(i, (*rows)[i]) = T{1};
        }
    }
    return S;
}

/**
 * @brief The outputs @p held picks, as a map of what a law reads: of y through a filter (@p Read held),
 *        @p held itself, or on a measured state of [x; u], from the plant @p sys's C and D
 */
template<LawFilter Read, size_t NZ, StateSpaceModel Sys>
[[nodiscard]] constexpr auto tracked_map_of(const Matrix<NZ, Sys::outputs, typename Sys::scalar>& held, const Sys& sys) {
    if constexpr (Read == LawFilter::held) {
        static_cast<void>(sys);
        return held;
    } else {
        constexpr size_t                          NX = Sys::states;
        constexpr size_t                          NU = Sys::inputs;
        Matrix<NZ, NX + NU, typename Sys::scalar> map{};
        mat::block<NZ, NX>(map, 0, 0) = held * sys.C;
        mat::block<NZ, NU>(map, 0, NX) = held * sys.D;
        return map;
    }
}

/**
 * @brief The target @p result about the operating point @p point: the same maps, carrying the offset
 *        that makes it absolute (target_offset), y_ref in y's units through @p map, the outputs it
 *        holds, and with a disturbance y_ref at the point, @p map·y_op, for its anchor.
 *        steady_state_target's and design::state_feedback's, on the target's model with
 *        @p NID input delay states per input.
 */
template<size_t NID, size_t NXE, size_t NU, size_t ND, size_t NZ, typename T, size_t NX, size_t NY>
constexpr SteadyStateTargetResult<NXE, NU, ND, NZ, T, TargetParts::point> target_at_point(
    const SteadyStateTargetResult<NXE, NU, ND, NZ, T>& result,
    const Matrix<NZ, NY, T>&                           map,
    const OperatingPoint<NX, NU, NY, T>&               point
) {
    SteadyStateTargetResult<NXE, NU, ND, NZ, T, TargetParts::point> out{result.target_d, result.target_y_ref, result.success, result.status};
    out.offset = target_offset<NID>(result.target_y_ref, map, point);
    if constexpr (NZ > 0 && ND > 0) {
        out.reference = ColVec<NZ, T>(map * point.y);
    }
    out.outputs = result.outputs;
    return out;
}

/**
 * @brief The target held_target returns for the pick @p Aim on the model of the plant @p Sys with @p Delay, under NM measured disturbances:
 *        [x_t; u_t] per unit [d̂; d] (the disturbance model's states, then NM), per unit y_ref on the outputs it holds.
 */
template<typename Aim, StateSpaceModel Sys, typename Delay, size_t NM>
using held_target_t = SteadyStateTargetResult<
    Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, Sys::inputs, disturbance_states<Aim, Sys::inputs, Sys::outputs, Sys::process_noises> + NM,
    reference_outputs<Aim, Sys::outputs>, typename Sys::scalar>;

/**
 * @brief The target a design holds on its pick @p aim (target_spec_of), @p measured a measured
 *        disturbance's channel on the model of @p sys with `delay`: target_design on a
 *        disturbance model or a TrackedOutputs; a regulator's (Absent) the steady state
 *        under d that holds every output at 0 (held_at_zero), or none without a measured d, the target x = 0,
 *        u = 0, with no map at all. design::mpc's, design::state_feedback's and
 *        steady_state_target's. @p model is the model when the caller has sampled it already
 *        (sampled_model(sys, Ts, D, delay), as design::mpc has for its own), else null.
 *        @p corrected and @p channels are target_design's.
 */
template<Domain D, StateSpaceModel Sys, typename Aim, typename Delay, size_t NM, size_t NS = 0>
[[nodiscard]] constexpr held_target_t<Aim, Sys, Delay, NM> held_target(
    const Sys&                                                                                            sys,
    typename Sys::scalar                                                                                  Ts,
    const Aim&                                                                                            aim,
    const Delay&                                                                                          delay,
    const Matrix<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, NM, typename Sys::scalar>& measured,
    const sampled_model_t<Sys, Delay>*                                                                    model = nullptr,
    const Matrix<NS, Sys::outputs, typename Sys::scalar>&                                                 corrected = {},
    const channels_t<Aim, Delay, Sys>*                                                                    channels = nullptr
) {
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    static_cast<void>(channels); // a regulator's target has no disturbance model
    if constexpr (!damp::is_same_v<Aim, detail::Absent>) {
        return target_design<D>(sys, Ts, aim, delay, measured, model, corrected, channels);
    } else if constexpr (NM > 0) {
        return held_at_zero<D>(sys, Ts, delay, measured, model);
    } else {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        static_cast<void>(measured);
        static_cast<void>(model);
        SteadyStateTargetResult<Sys::states + delay_states<Delay, NU, Sys::outputs>, NU, 0, 0, T> none{};
        return set_status(none, DesignStatus::ok);
    }
}

/**
 * @brief target_with once its options fit: held_target under the measured disturbance's channel on
 *        the model of @p sys with @p delay.
 */
template<Domain D, StateSpaceModel Sys, typename Spec, typename Delay, size_t NM, size_t NS>
[[nodiscard]] constexpr auto held_target_under(
    const Sys&                                                        sys,
    typename Sys::scalar                                              Ts,
    const Spec&                                                       spec,
    const Delay&                                                      delay,
    const MeasuredDisturbance<Sys::states, NM, typename Sys::scalar>& measured,
    const Matrix<NS, Sys::outputs, typename Sys::scalar>&             corrected
) {
    const auto channel = measured_channel<D>(sys, Ts, measured, delay);
    using Result = held_target_t<Spec, Sys, Delay, NM>;
    if (!channel) {
        const auto m = sampled_model(sys, Ts, D, delay);
        return refused<Result>((m.status != DesignStatus::ok) ? m.status : DesignStatus::non_finite_model); // the model's refusal first, as the designs'; else a non-finite B_d
    }
    using Model = sampled_model_t<Sys, Delay>;
    return held_target<D>(sys, Ts, spec, delay, *channel, static_cast<const Model*>(nullptr), corrected);
}

/**
 * @brief steady_state_target on its options, on the model of @p sys with `delay`: held_target on
 *        the outputs the laws hold (target_spec_of: the disturbance model's, else the
 *        TrackedOutputs' or an IntegralAction's, else a regulator's under a MeasuredDisturbance) and, after the disturbance model's
 *        columns, the MeasuredDisturbance's channel on that model (measured_channel), the target
 *        every design with the same options holds. Without one (NM = 0) the channel has no
 *        columns: the target without it. With neither a disturbance model nor a TrackedOutputs nor a
 *        MeasuredDisturbance there is nothing to hold, and it does not compile.
 * @return refused as the model is (a sample time, a delay), else with DesignStatus::non_finite_model
 *         for a non-finite B_d, or bad_index_lists (offset_free_share)
 */
template<Domain D, StateSpaceModel Sys, typename Delay, typename... Opts>
[[nodiscard]] constexpr auto target_with(const Sys& sys, typename Sys::scalar Ts, const Delay& delay, const Opts&... opts) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    steady_state_target_kinds::check<Opts...>();
    constexpr size_t NL = listed_by<kind::IntegralAction, Opts...>; // an LQI's integrated outputs, listed
    check_held_outputs<NU, NY, NL, Opts...>();
    constexpr bool   kModelFits = check_delays<D, Opts...>() && check_disturbance<Sys, Walk::unread, Opts...>() && steady_state_target_kinds::apart<Opts...>;
    const auto       spec = target_aim(opts...);
    const auto       measured = measured_of<NX, T>(opts...);
    constexpr size_t NM = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>::inputs;
    static_assert(
        !damp::is_same_v<damp::remove_cvref_t<decltype(spec)>, detail::Absent> || NM > 0,
        "steady_state_target holds the outputs a TrackedOutputs, an IntegralAction or a disturbance model lists: TrackedOutputs{} for every output, "
        "TrackedOutputs{{i, ...}} for some. With none it is a regulator's, which holds nothing at y_ref: give it a MeasuredDisturbance "
        "for the steady state under d."
    );
    if constexpr (!kModelFits) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        return SteadyStateTargetResult<NX, NU, 0, 0, T>{}; // the message says why: nothing further
    } else {
        const auto share = offset_free_share<NY, T>(spec, option<kind::IntegralAction>(detail::Absent{}, opts...), option<kind::Disturbance>(detail::Absent{}, opts...));
        auto       res = held_target_under<D>(sys, Ts, spec, delay, measured, share.corrected);
        if (share.status != DesignStatus::ok) {
            return refused<decltype(res)>(share.status);
        }
        return res;
    }
}

/**
 * @brief The target @p result about the point @p plant carries or an OperatingPoint among @p opts
 *        gives (point_of): its offset, the point on the target's model less target_y_ref·y_op on the
 *        outputs it holds at y_ref, so y_ref is in y's units (target_at_point); refused with a failed
 *        linearization's status, and with invalid_parameter for a point that is not finite. Itself
 *        without a point.
 */
template<typename... Opts, PlantModel P, size_t NXE, size_t NU, size_t ND, size_t NZ, typename T>
[[nodiscard]] constexpr auto target_about(const P& plant, const SteadyStateTargetResult<NXE, NU, ND, NZ, T>& result, const Opts&... opts) {
    static_cast<void>(check_point<P, Opts...>());
    const auto point = point_of(plant, opts...);
    if constexpr (has_point<decltype(point)>) {
        using Out = SteadyStateTargetResult<NXE, NU, ND, NZ, T, TargetParts::point>;
        const auto map = [&] {
            if constexpr (NZ > 0) {
                return held_selector<plant_outputs<P>, T>(target_aim(opts...));
            } else {
                return Matrix<0, plant_outputs<P>, T>{}; // a regulator's target: the point itself
            }
        }();
        const Out out = target_at_point<input_delay_states<decltype(delays_of(opts...))>>(result, map, point);
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            return refused<Out>(model);
        }
        return (out.success && !point_finite(point)) ? refused<Out>(DesignStatus::invalid_parameter) : out;
    } else if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
        return refused<SteadyStateTargetResult<NXE, NU, ND, NZ, T>>(model);
    } else {
        return result;
    }
}

/**
 * @brief The steady-state target of a law on a discrete plant, on its own: the maps from the
 *        disturbance and the reference to the steady state and input [x_t; u_t].
 *
 * The steady state (x_t, u_t) at which the outputs a law holds equal y_ref under the estimated and the
 * measured disturbance, as two linear maps of d and y_ref, solved once at design time so the runtime
 * target is two matrix–vector products. A law's design holds it as its result's `target`
 * (design::state_feedback, design::mpc: held_target, target_at_point), and this call solves it
 * alone, so the tests compare a design's target with its parts. It takes every option those
 * designs take, so a law's option pack fits it unchanged and gives the target that law holds. It
 * runs as SteadyStateTarget, `SteadyStateTarget target{res}`, as a law's `res.target` does.
 *
 * This form takes a discrete plant. It solves, for unit d and y_ref,
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d d \\ y_{\mathrm{ref}} - C_{d,z} d \end{bmatrix}
 * @f]
 * on the filter's model of design::kalman with the same options. C_z and D_z are the rows of the
 * measured outputs the laws hold at y_ref, those the disturbance model lists, else those a
 * TrackedOutputs lists, all of them when the one given lists none. B_d and C_d are the disturbance
 * model's channels and C_{d,z} the same rows of C_d, none without one: the target from y_ref alone.
 * With neither a disturbance model nor a TrackedOutputs it is a regulator's target, as
 * design::state_feedback and design::mpc then are: no map of y_ref, and the steady state under a
 * MeasuredDisturbance. Without a MeasuredDisturbance too it would hold nothing, and does not
 * compile: TrackedOutputs{} holds every output at y_ref.
 *
 * About an operating point, the linearization as the plant or an OperatingPoint option, the maps
 * are the deviation model's, y_ref is in y's units and the target is in absolute units, its offset
 * added (SteadyStateTargetResult::offset): the target of design::state_feedback on the same plant
 * and point, as its law's equilibrium() reports it. A linearization that failed is refused with its
 * own status.
 *
 * Offset-free control needs the steady state to exist and the augment detectable (design::kalman
 * checks it). An option of a kind given twice, an IntegralAction
 * beside a disturbance model with a list left out, two filter specs, more held outputs than inputs, or a delay on this form does not
 * compile, as in design::state_feedback and design::mpc.
 *
 * @param sys The discrete plant (Ts > 0): a StateSpace, or a linearization that carries its operating point.
 * @param opts A law's options, in any order, at most one of each kind: a disturbance model, a TrackedOutputs or a MeasuredDisturbance at least; the rest are accepted and ignored.
 * @return The target's maps and status, a SteadyStateTargetResult.
 *
 * @par Options
 * - `TrackedOutputs`: the outputs the target holds at y_ref, in that order, every measured output when
 *   it lists none: C_z and D_z are their rows. A disturbance model or an IntegralAction
 *   beside it acts on every one of them, or on the ones it lists.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: the target
 *   holds the outputs a TrackedOutputs lists, else the model's .outputs, every one when neither does, under the
 *   disturbance d̂. Beside a TrackedOutputs, a model that lists some of them has d̂ move the target
 *   to hold those alone (and an IntegralAction's), by the minimum-norm solution; B_d and C_d are its channels. The model needs no filter here; a law needs one
 *   beside it. Its .walk is not read here, only checked for its size when given.
 * - `MeasuredDisturbance`: a disturbance read each tick adds its own B_d to the state rows' right
 *   side, none to the outputs', its NM columns after the disturbance model's. target_d is then the
 *   steady state per unit [d̂; d], the target design::state_feedback and design::mpc hold with the
 *   same options, and a design without one is the type it was. With neither a disturbance model
 *   nor a TrackedOutputs the target is a regulator's: the steady state that holds every output at
 *   0 under d.
 * - `IntegralAction`: its list of outputs is the target's, as a TrackedOutputs', where neither a
 *   TrackedOutputs nor a disturbance model is beside it. A `SetpointWeights` beside it is the law's, read with
 *   its gain (integrators_share): the target here is the whole steady state.
 * - `KalmanNoise`, `ObserverPoles`, `ObserverGain`, `InitialEstimate`, `Handover`, `DareCost`,
 *   `InvariantSet`, `TerminalCost`, `QPIterations`, `IntegerInputs`, `HoldSteps`,
 *   `DisturbancePreview`: accepted and
 *   ignored, as it does not move the target.
 * - `OperatingPoint`: y_ref is in y's units and the target absolute.
 * - `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, `CoupledLimits`,
 *   `DisturbanceLimits`, `StateLimits`: accepted and ignored. A limit does not bound the target: the law clamps its
 *   command, or its QP its plan, about the target.
 *
 * @par Errors
 * - `singular`: NZ = NU and the steady state is not unique, or NZ < NU and no steady state holds
 *   every y_ref (the system is rank deficient).
 * - `not_converged`: the minimum-norm solve (NZ < NU) does not converge.
 * - `non_finite_model`: a non-finite entry of the plant, of B_d or C_d, or of a MeasuredDisturbance's B_d.
 * - `bad_index_lists`: a listed output out of range or listed twice, an IntegralAction or a disturbance model lists an output that is not
 *   tracked, or both list the same one.
 * - `invalid_sample_time`: a continuous plant on this form.
 * - `invalid_parameter`: an operating point with an entry that is not finite.
 *
 * @par Algorithm
 * With NZ = NU the system is square and solved. With NZ < NU the solution is the minimum-norm one,
 * which must solve the system to roundoff relative to the data: a rank-deficient system leaves a
 * residual of order one and is refused. With NZ > NU no steady state holds every y_ref, and the design
 * does not compile: a plant with more outputs than inputs lists the ones y_ref holds, at most NU, in a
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

} // namespace damp
