// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file disturbance_design.hpp
 * @brief What a design does with a disturbance model or a MeasuredDisturbance (disturbance.hpp): the checks
 *        of its options, the channels a disturbance enters through on the model the design is on, and the
 *        filter's model with d as states
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {
namespace detail {

/** @brief The measured disturbance among a call's options, on a plant of NX states in T: none (NM = 0) without one. */
template<size_t NX, typename T, typename... Opts>
[[nodiscard]] constexpr auto measured_of(const Opts&... opts) {
    using M = option_t<kind::MeasuredDisturbance, MeasuredDisturbance<NX, 0, T>, Opts...>;
    static_assert(
        damp::is_same_v<M, MeasuredDisturbance<NX, M::inputs, T>>,
        "The measured disturbance enters the plant's states: MeasuredDisturbance{.Bd = Matrix<NX, NM>{...}}, a row per plant state, in the plant's scalar."
    );
    return option<kind::MeasuredDisturbance>(MeasuredDisturbance<NX, 0, T>{}, opts...);
}

/** @brief Where a disturbance enters the model a design is on (NXE states: the plant's, then its delay states), and whether its channels were accepted. */
template<size_t NX, size_t NXE, size_t NY, size_t ND, typename T>
struct DisturbanceChannels {
    Matrix<NXE, ND, T> Bd{};                     ///< Into the discrete state update of the model
    Matrix<NY, ND, T>  Cd{};                     ///< Into the model's readings: none into a late one, whose delay states hold what d put in it
    Matrix<NX, ND, T>  Bd_c{};                   ///< Into the plant, as given (on a continuous one, for the Van Loan of the random walk)
    Matrix<NY, ND, T>  Cd_c{};                   ///< Into each reading when it is taken, as given
    DesignStatus       status{DesignStatus::ok}; ///< ok, the model's refusal, or non_finite_model for a channel that is not finite
};

/**
 * @brief Where a disturbance d held over the period enters the model a design is on, d entering
 *        the plant's states through @p Bd and the readings through `Cd`: B_d ZOH'd with a
 *        continuous plant at @p Ts, per step on a discrete one (@p D plant), on the plant's
 *        states; none on an input's delay states; and on a late reading's delay states what the
 *        plant moved under d and what C_d read of it when the reading was taken.
 *
 * The model is the delayed discretization of the plant with d as a state of no dynamics,
 * [A, B_d; 0, 0] read through [C, C_d]; its d columns are those of
 * discretize(StateSpace{A, B_d, C, C_d}, Ts, OutputDelay) on the delay states: a reading taken s
 * into the period loads (C·∫₀ˢ e^{Aη} dη·B_d + C_d)·d, whatever the input's delay, so a model
 * with both delays reads exactly the same d, and @c Cd keeps C_d on an output read at once, none
 * on a late one. Without an OutputDelay @c Cd is @p Cd.
 * @return The channels, @c Bd on the model's NX + delay_states rows; status non_finite_model for a
 *         non-finite entry, or one that overflows within the period
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Delay>
[[nodiscard]] constexpr DisturbanceChannels<NX, NX + delay_states<Delay, NU, NY>, NY, ND, T> held_channel(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const Matrix<NX, ND, T>&                 Bd,
    const Matrix<NY, ND, T>&                 Cd,
    const Delay&                             delay
) {
    constexpr size_t NOD = output_delay_states<Delay>;
    using Channels = DisturbanceChannels<NX, NX + delay_states<Delay, NU, NY>, NY, ND, T>;
    Channels   out{.Cd = Cd, .Bd_c = Bd, .Cd_c = Cd};
    const auto finite = [](T v) { return damp::isfinite(v); };
    if constexpr (ND == 0) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        static_cast<void>(finite);
        return out; // none: no exponential to take
    } else if (!mat::all_of(Bd, finite) || !mat::all_of(Cd, finite)) {
        return Channels{.status = DesignStatus::non_finite_model}; // the exponential would carry it
    } else if constexpr (D == Domain::plant) {
        static_cast<void>(Ts);
        static_cast<void>(delay);
        mat::block<NX, ND>(out.Bd, 0, 0) = Bd;
    } else if constexpr (NOD == 0) {
        static_cast<void>(delay);
        const auto d = ::damp::discretize(StateSpace<NX, ND, 1, T>{.A = sys.A, .B = Bd}, Ts);
        if (!d) {
            return Channels{.status = DesignStatus::non_finite_model};
        }
        mat::block<NX, ND>(out.Bd, 0, 0) = d->B;
    } else {
        const auto d = ::damp::discretize(StateSpace<NX, ND, NY, T>{.A = sys.A, .B = Bd, .C = sys.C, .D = Cd}, Ts, delay.output);
        if (!d) {
            return Channels{.status = DesignStatus::non_finite_model};
        }
        constexpr size_t first = NX + (input_delay_states<Delay> * NU); // the late readings' delay states, after the input's
        mat::block<NX, ND>(out.Bd, 0, 0) = mat::block<NX, ND>(d->B, 0, 0);
        mat::block<NOD * NY, ND>(out.Bd, first, 0) = mat::block<NOD * NY, ND>(d->B, NX, 0);
        out.Cd = d->D;
    }
    return out;
}

/**
 * @brief Where a measured disturbance enters the model a design is on (held_channel, C_d = 0): its
 *        B_d on the plant's states, ZOH'd with a continuous plant at @p Ts (d held over the
 *        period), per step on a discrete one (@p D plant); none on an input's delay states; and
 *        on a late reading's delay states what the plant moved under it until the reading was
 *        taken, C·∫₀ˢ e^{Aη} dη·B_d·d.
 * @return The channel on the model's NX + delay_states rows; nullopt on a non-finite entry
 */
template<Domain D, StateSpaceModel Sys, size_t NM, typename Delay>
[[nodiscard]] constexpr damp::optional<Matrix<Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, NM, typename Sys::scalar>> measured_channel(
    const Sys&                                                        sys,
    typename Sys::scalar                                              Ts,
    const MeasuredDisturbance<Sys::states, NM, typename Sys::scalar>& measured,
    const Delay&                                                      delay
) {
    using T = Sys::scalar;
    const auto channel = held_channel<D>(sys, Ts, measured.Bd, Matrix<Sys::outputs, NM, T>{}, delay);
    if (channel.status != DesignStatus::ok) {
        return damp::nullopt;
    }
    return channel.Bd;
}

/** @brief @p left then @p right, side by side: the channels of an estimated disturbance, then a measured one's. */
template<size_t R, size_t CL, size_t CR, typename T>
constexpr Matrix<R, CL + CR, T> side_by_side(const Matrix<R, CL, T>& left, const Matrix<R, CR, T>& right) {
    Matrix<R, CL + CR, T> out{};
    if constexpr (CL > 0) {
        mat::block<R, CL>(out, 0, 0) = left;
    }
    if constexpr (CR > 0) {
        mat::block<R, CR>(out, 0, CL) = right;
    }
    return out;
}

/** @brief Whether @p S is the disturbance model @p Tmpl of some list and walk: InputDisturbance<NZ, NDW, T>, OutputDisturbance<…>, PlantDisturbance<…>. */
template<typename S, template<size_t, size_t, typename> class Tmpl>
inline constexpr bool instance_of = false;

/** @brief @p Tmpl<NZ, NDW, T>. */
template<size_t NZ, size_t NDW, typename T, template<size_t, size_t, typename> class Tmpl>
inline constexpr bool instance_of<Tmpl<NZ, NDW, T>, Tmpl> = true;

/** @brief An option that lists outputs: a disturbance model or TrackedOutputs with an .outputs list (none: every output). */
template<typename S>
concept ListsOutputs = requires(const S& spec) { spec.outputs; };

/** @brief How many outputs @p Spec lists in its .outputs: 0 when it lists none (every output). */
template<typename Spec>
inline constexpr size_t outputs_listed = [] {
    if constexpr (ListsOutputs<Spec>) {
        return sizeof(Spec::outputs) / sizeof(size_t);
    } else {
        return size_t{0};
    }
}();

/**
 * @brief The disturbance states of @p Spec on a plant with NU inputs, NY outputs, and NW columns of
 *        G: one per input (InputDisturbance), per output (OutputDisturbance), per column of G
 *        (PlantDisturbance), or the model's own (CustomDisturbance); none for Absent and
 *        TrackedOutputs.
 */
template<typename Spec, size_t NU, size_t NY, size_t NW>
inline constexpr size_t disturbance_states = [] {
    if constexpr (instance_of<Spec, InputDisturbance>) {
        return NU;
    } else if constexpr (instance_of<Spec, OutputDisturbance>) {
        return NY;
    } else if constexpr (instance_of<Spec, PlantDisturbance>) {
        return NW;
    } else if constexpr (DisturbanceModel<Spec>) {
        return Spec::nd;
    } else {
        return size_t{0};
    }
}();

/** @brief The disturbances a disturbance model's .walk is sized for: 0 for one that gives none, and for Absent and TrackedOutputs. */
template<typename Spec>
inline constexpr size_t walk_states = [] {
    if constexpr (requires(const Spec& spec) { spec.walk; }) {
        return decltype(Spec::walk)::rows();
    } else {
        return size_t{0};
    }
}();

/** @brief Whether a disturbance model's walk fits its ND disturbances in T: none given, or ND × ND in T. */
template<typename Spec, size_t ND, typename T>
inline constexpr bool walk_fits = [] {
    if constexpr (walk_states<Spec> == 0) {
        return true;
    } else {
        return walk_states<Spec> == ND && damp::is_same_v<typename decltype(Spec::walk)::value_type, T>;
    }
}();

/** @brief Whether a design's filter reads a disturbance model's random walk: a Kalman filter's covariance does, a gain placed or given does not. */
enum class Walk : uint8_t {
    unread, ///< No Kalman filter reads it: a walk may be left out
    read,   ///< A Kalman filter on [x; d] reads it: the walk is required
};

/**
 * @brief The compile-time check of a disturbance model's walk, on a model that fits its plant: given
 *        where a Kalman filter reads it (@p W read), and ND × ND in T wherever it is given.
 * @return It is
 */
template<typename Spec, size_t ND, typename T, Walk W>
consteval bool check_walk() {
    constexpr bool given = W == Walk::unread || walk_states<Spec> > 0;
    constexpr bool sized = walk_fits<Spec, ND, T>;
    static_assert(
        given,
        "A Kalman filter on [x; d] reads d's random walk from the disturbance model: InputDisturbance{.walk = q}, and so on OutputDisturbance, PlantDisturbance "
        "and CustomDisturbance. q is ND x ND, a density in (units of d)^2/s on a continuous plant (d drifts sqrt(q*tau) in tau seconds), a covariance per step on a discrete one."
    );
    static_assert(
        sized,
        "A disturbance model's .walk is ND x ND in the plant's scalar, ND its disturbances: one per input (InputDisturbance), per output (OutputDisturbance), "
        "per column of G (PlantDisturbance), per column of B_d (CustomDisturbance). A scalar is one disturbance's: diag(q1, q2) for two."
    );
    return given && sized;
}

/**
 * @brief The compile-time check of the disturbance model among @p Opts, the same in every design:
 *        none, or one on the plant of NX states and NY outputs in T (DisturbanceModelFor), a
 *        PlantDisturbance on a plant that names its G and H (NW > 0 columns of each), and its walk
 *        (check_walk): given where a Kalman filter reads it (@p W read: a KalmanNoise among
 *        design::state_feedback's or design::mpc's options, design::kalman, design::mhe), and
 *        sized wherever it is given. A plant that names no G has its noise read on every state
 *        (G = I) by a filter's design and none at all by steady_state_target's, so the channel would
 *        be NX disturbances in one and none in the other.
 * @return It is
 */
template<StateSpaceModel Sys, Walk W, typename... Opts>
consteval bool check_disturbance() {
    constexpr size_t NW = Sys::process_noises;
    using T = Sys::scalar;
    using Spec = option_t<kind::Disturbance, detail::Absent, Opts...>;
    constexpr bool fits = !DisturbanceModel<Spec> || DisturbanceModelFor<Spec, Sys::states, Sys::outputs, T>;
    constexpr bool named = !instance_of<Spec, PlantDisturbance> || (NW > 0 && Sys::measurement_noises == NW);
    static_assert(fits, "A CustomDisturbance is on the plant's states and outputs (or leaves C_d out), in the plant's scalar.");
    static_assert(
        named,
        "PlantDisturbance is the plant's own channel, B_d = G and C_d = H: a plant that names both, StateSpace<NX, NU, NY, T, NW, NV> with NV = NW > 0. "
        "On a plant that names neither, give the channel: CustomDisturbance{.Bd = ..., .Cd = ...}."
    );
    if constexpr (fits && named && DisturbanceModel<Spec>) {
        return check_walk<Spec, disturbance_states<Spec, Sys::inputs, Sys::outputs, NW>, T, W>(); // NW > 0 where a PlantDisturbance reads it
    } else {
        return fits && named;
    }
}

/** @brief The compile-time check that a filter's @p NY readings can tell its @p ND disturbances apart. @return They can */
template<size_t ND, size_t NY>
consteval bool check_disturbance_count() {
    static_assert(ND <= NY, "Estimating ND disturbances needs at least ND independent readings (ND <= NY).");
    return ND <= NY;
}

/**
 * @brief The listed measured outputs, checked (in range, each once), or every output when none
 *        is listed.
 */
template<size_t NY, size_t NS>
[[nodiscard]] constexpr damp::optional<damp::array<size_t, (NS == 0) ? NY : NS>> selected_outputs(const damp::array<size_t, NS>& listed) {
    constexpr size_t        NZ = (NS == 0) ? NY : NS;
    damp::array<size_t, NZ> rows{};
    for (size_t i = 0; i < NZ; ++i) {
        if constexpr (NS == 0) {
            rows[i] = i;
        } else {
            rows[i] = listed[i];
        }
        if (rows[i] >= NY) {
            return damp::nullopt;
        }
        for (size_t j = 0; j < i; ++j) {
            if (rows[j] == rows[i]) {
                return damp::nullopt;
            }
        }
    }
    return rows;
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

/** @brief The channels of the disturbance model @p Spec on the model of the plant @p Sys with the delays @p Delay. */
template<typename Spec, typename Delay, StateSpaceModel Sys>
using channels_t = DisturbanceChannels<
    Sys::states, Sys::states + delay_states<Delay, Sys::inputs, Sys::outputs>, Sys::outputs, disturbance_states<Spec, Sys::inputs, Sys::outputs, Sys::process_noises>,
    typename Sys::scalar>;

/**
 * @brief The channels the disturbance model @p spec enters through on @p m, the model of @p sys with
 *        @p delay (sampled_model), which its filter and its target both read; none without one
 *        (Absent, TrackedOutputs).
 *
 * | Disturbance model | B_d | C_d |
 * | --- | --- | --- |
 * | InputDisturbance | the model's B: d adds to u, through the input's delay states where it has any, and then none of its walk acts on the plant within the period (B_d,c = 0, C_d,c = 0) | the model's D |
 * | OutputDisturbance | 0 | I: a bias on each reading |
 * | PlantDisturbance | the plant's G | the plant's H |
 * | CustomDisturbance | its B_d on the plant's states | its C_d (zero left out) |
 *
 * All but the first are held over the period (held_channel): B_d ZOH'd on a continuous plant, off
 * the input's delay states, and d reaching a late reading as it was when the reading was taken.
 * @return status the model's, or held_channel's
 */
template<Domain D, typename Spec, StateSpaceModel Sys, typename Delay>
[[nodiscard]] constexpr channels_t<Spec, Delay, Sys> model_channels(
    const Spec&                        spec,
    const Sys&                         sys,
    const sampled_model_t<Sys, Delay>& m,
    typename Sys::scalar               Ts,
    const Delay&                       delay
) {
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NW = Sys::process_noises;
    constexpr size_t NV = Sys::measurement_noises;
    using T = Sys::scalar;
    using Channels = channels_t<Spec, Delay, Sys>;
    if (m.status != DesignStatus::ok) {
        return Channels{.status = m.status};
    }
    if constexpr (instance_of<Spec, InputDisturbance>) {
        Channels out{.Bd = m.law.B, .Cd = m.law.D};
        if constexpr (input_delay_states<Delay> == 0) { // a late reading holds nothing back from the plant
            out.Bd_c = sys.B;
            out.Cd_c = sys.D;
        }
        return out;
    } else if constexpr (instance_of<Spec, OutputDisturbance>) {
        const auto each = Matrix<NY, NY, T>::identity();
        if constexpr (output_delay_states<Delay> == 0) {
            return Channels{.Cd = each, .Cd_c = each}; // no state moves under it: no exponential to take
        } else {
            return held_channel<D>(sys, Ts, Matrix<Sys::states, NY, T>{}, each, delay);
        }
    } else if constexpr (instance_of<Spec, PlantDisturbance>) {
        static_assert(NV == NW, "PlantDisturbance takes C_d = H: H needs one column per column of G.");
        if constexpr (NV == NW) {
            return held_channel<D>(sys, Ts, sys.G, sys.H, delay);
        } else {
            return Channels{}; // the message says why: nothing further
        }
    } else if constexpr (DisturbanceModel<Spec>) {
        Matrix<NY, Spec::nd, T> Cd{};
        if constexpr (Spec::ny > 0) {
            Cd = spec.Cd;
        }
        return held_channel<D>(sys, Ts, spec.Bd, Cd, delay);
    } else {
        return Channels{};
    }
}

/**
 * @brief Whether the disturbance augment is detectable from the readings: rank
 *        [A − I, B_d; C, C_d] = NX + ND (with (A, C) detectable, which the filter DARE checks).
 *        On a continuous model @p mode is 0, d's pole there, and the test's corner is A itself.
 *
 * The rank is counted by Gaussian elimination, one pivot a column, each entry with an estimate of its rounding error,
 * the errors of a sum added as independent ones: a pivot is one that is above its own error, the farthest above it in
 * its column. Entry and error scale alike with the units of a state, a reading, or d, so the answer does not depend on
 * them. A tolerance relative to the largest singular value does: B_d is T_s/m beside a C of 1 for a force on a mass m,
 * and in float at 1 kHz it was lost under that at 10 tonnes (#819). A diagonal entry of A − I starts at an error of ε
 * or more, however small it is, as A's has it, so a plant with a zero at DC, whose B_d is a combination of the other
 * columns with coefficients of 1/T_s, still leaves no pivot: of 90 000 such plants in float, from 1 to 100 kHz, the
 * last pivot's largest was 0.7 of its error.
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Accuracy and Stability of Numerical Algorithms" (Higham, 2002), §3.3: running error analysis
 */
template<size_t NX, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr bool augment_detectable(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C, const Matrix<NX, ND, T>& Bd, const Matrix<NY, ND, T>& Cd, T mode = T{1}) {
    constexpr size_t  NR = NX + NY;
    constexpr size_t  NC = NX + ND;
    constexpr T       kRoom = T{2} * eps<T>(); // how far above its error, which is held over ε, a pivot is
    Matrix<NR, NC, T> m{};
    mat::block<NX, NX>(m, 0, 0) = A;
    mat::block<NX, ND>(m, 0, NX) = Bd;
    mat::block<NY, NX>(m, NX, 0) = C;
    mat::block<NY, ND>(m, NX, NX) = Cd;
    Matrix<NR, NC, T> error{}; // of each entry, over ε
    for (size_t i = 0; i < NR; ++i) {
        for (size_t j = 0; j < NC; ++j) {
            const T held = (i == j && i < NX) ? mode : T{0};
            error(i, j) = damp::max(damp::abs(m(i, j)), held);
            m(i, j) -= held;
        }
    }
    for (size_t k = 0; k < NC; ++k) {
        size_t p = NR; // the pivot's row, and how far above its error it is
        T      best{1};
        for (size_t i = k; i < NR; ++i) {
            const T size = damp::abs(m(i, k));
            if (size > kRoom * error(i, k) && (p == NR || size > best * error(i, k))) {
                p = i;
                best = size / error(i, k);
            }
        }
        if (p == NR) {
            return false; // a combination of the columns before it, to rounding
        }
        for (size_t j = k; j < NC; ++j) {
            damp::swap(m(k, j), m(p, j));
            damp::swap(error(k, j), error(p, j));
        }
        for (size_t i = k + 1; i < NR; ++i) {
            const T ratio = m(i, k) / m(k, k);
            const T ratio_error = damp::hypot(error(i, k), ratio * error(k, k)) / m(k, k);
            for (size_t j = k + 1; j < NC; ++j) {
                m(i, j) -= ratio * m(k, j);
                error(i, j) = damp::hypot(error(i, j), damp::hypot(ratio * error(k, j), ratio_error * m(k, j)));
            }
        }
    }
    return true;
}

/** @brief The filter's model with the disturbance states last: [A B_d; 0 I], [B; 0], [C C_d], D, and the plant's @p H. On a continuous @p model, where d holds as ḋ = 0, the I is 0. */
template<size_t NWK, size_t NXE, size_t NU, size_t NY, size_t ND, typename T, size_t NV>
[[nodiscard]] constexpr StateSpace<NXE + ND, NU, NY, T, NWK, NV> disturbance_augment(
    const StateSpace<NXE, NU, NY, T>& model,
    const Matrix<NXE, ND, T>&         Bd,
    const Matrix<NY, ND, T>&          Cd,
    const Matrix<NY, NV, T>&          H
) {
    StateSpace<NXE + ND, NU, NY, T, NWK, NV> aug{.D = model.D, .H = H, .Ts = model.Ts};
    mat::block<NXE, NXE>(aug.A, 0, 0) = model.A;
    mat::block<NXE, ND>(aug.A, 0, NXE) = Bd;
    if (!model.is_continuous()) {
        mat::block<ND, ND>(aug.A, NXE, NXE) = Matrix<ND, ND, T>::identity();
    }
    mat::block<NXE, NU>(aug.B, 0, 0) = model.B;
    mat::block<NY, NXE>(aug.C, 0, 0) = model.C;
    mat::block<NY, ND>(aug.C, 0, NXE) = Cd;
    return aug;
}

/** @brief A filter's model on [x; d] before its noise, and what it is built from (augmented_filter_model). */
template<size_t NX, size_t NXE, size_t NU, size_t NY, size_t ND, typename T, size_t NW, size_t NV, size_t NWK>
struct AugmentedFilterModel {
    StateSpace<NXE + ND, NU, NY, T, NWK, NV> law{};                    ///< The plant, its delay states, then d, with G on it
    StateSpace<NXE, NU, NY, T>               plant{};                  ///< The model before d: the plant and its delay states (sampled_model)
    DisturbanceChannels<NX, NXE, NY, ND, T>  channels{};               ///< d's on it (model_channels)
    DesignStatus                             status{DesignStatus::ok}; ///< ok, or why the plant, Ts, the delay, or a channel was refused
};

/**
 * @brief The filter's model a disturbance model @p spec adds to @p sys, before its noise: the plant
 *        in its own time domain (@p D plant) or sampled at @p Ts, with the delay states of
 *        @p delay, then d's states, d reaching a late reading as it was when the reading was taken
 *        (model_channels). G is the plant's with I on d in the plant's domain, and I on every
 *        state sampled, where the process noise is one period of the continuous noise.
 *
 * The one builder of the model on [x; d]: kalman_design adds the noise to it
 * (disturbance_filter_model), and the placed and given filters place or check a gain on it
 * (placed_filter_model), so the three estimate on one model.
 *
 * @p model is the model of @p sys with @p delay when the caller has sampled it already
 * (sampled_model(sys, Ts, D, delay), as a law's design has for its own), else null: it is sampled here.
 * @p channels are the disturbance's channels on that model when the caller has worked them out
 * already (model_channels, as a law's design has for its target), else null; they are read only
 * once the model is sampled.
 *
 * @return The model and what it is built from; status sampled_model()'s refusal of the plant, Ts, or
 *         the delay, else non_finite_model for a channel that is not finite (a CustomDisturbance's B_d
 *         or C_d), before anything reads it
 */
template<Domain D, StateSpaceModel Sys, typename Spec, typename Delay>
[[nodiscard]] constexpr auto augmented_filter_model(
    const Sys&                          sys,
    typename Sys::scalar                Ts,
    const Spec&                         spec,
    const Delay&                        delay,
    const sampled_model_t<Sys, Delay>*  model = nullptr,
    const channels_t<Spec, Delay, Sys>* channels = nullptr
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    constexpr size_t NW = Sys::process_noises;
    using T = Sys::scalar;
    constexpr size_t                                                               NXE = NX + delay_states<Delay, NU, NY>;
    constexpr size_t                                                               ND = disturbance_states<Spec, NU, NY, NW>;
    constexpr size_t                                                               NWK = (D == Domain::plant) ? (NW + ND) : (NXE + ND);
    AugmentedFilterModel<NX, NXE, NU, NY, ND, T, NW, Sys::measurement_noises, NWK> out{};
    const auto                                                                     m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    out.status = m.status;
    if (m.status != DesignStatus::ok) {
        return out;
    }
    out.plant = m.law;
    out.channels = (channels != nullptr) ? *channels : model_channels<D>(spec, sys, m, Ts, delay);
    out.status = out.channels.status;
    if (out.status != DesignStatus::ok) {
        return out;
    }
    out.law = disturbance_augment<NWK>(m.law, out.channels.Bd, out.channels.Cd, sys.H);
    if constexpr (D == Domain::plant) {
        mat::block<NXE, NW>(out.law.G, 0, 0) = sys.G; // the plant's noise inputs, then d's walk
        mat::block<ND, ND>(out.law.G, NXE, NW) = Matrix<ND, ND, T>::identity();
    } else {
        out.law.G = Matrix<NXE + ND, NXE + ND, T>::identity(); // on every state: the noise is one period of the continuous noise
    }
    return out;
}

} // namespace detail
} // namespace design
} // namespace damp
