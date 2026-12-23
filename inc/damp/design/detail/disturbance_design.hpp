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

/**
 * @brief Where a disturbance enters: @c Bd on the filter's model before the disturbance (NXE
 *        states), @c Cd on the readings, and @c Bd_c on the continuous plant (the Van Loan noise
 *        of a continuous design).
 */
template<size_t NX, size_t NXE, size_t NY, size_t ND, typename T>
struct DisturbanceChannels {
    Matrix<NXE, ND, T> Bd{};   ///< Into the discrete state update of the filter's model
    Matrix<NY, ND, T>  Cd{};   ///< Into the readings
    Matrix<NX, ND, T>  Bd_c{}; ///< Into the continuous plant (Van Loan of the random walk)
};

/** @brief Whether a disturbance's channels are finite: B_d on the model and on the continuous plant, and C_d. A filter design refuses one that is not with DesignStatus::non_finite_model, as the target's design does. */
template<size_t NX, size_t NXE, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr bool finite_channels(const DisturbanceChannels<NX, NXE, NY, ND, T>& ch) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return mat::all_of(ch.Bd, finite) && mat::all_of(ch.Cd, finite) && mat::all_of(ch.Bd_c, finite);
}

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
 * @return The channels, @c Bd on the model's NX + delay_states rows and @c Bd_c = @p Bd; nullopt
 *         on a non-finite entry
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t ND, typename Delay>
[[nodiscard]] constexpr damp::optional<DisturbanceChannels<NX, NX + delay_states<Delay, NU, NY>, NY, ND, T>> held_channel(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const Matrix<NX, ND, T>&                 Bd,
    const Matrix<NY, ND, T>&                 Cd,
    const Delay&                             delay
) {
    constexpr size_t                                                     NOD = output_delay_states<Delay>;
    DisturbanceChannels<NX, NX + delay_states<Delay, NU, NY>, NY, ND, T> out{.Cd = Cd, .Bd_c = Bd};
    const auto                                                           finite = [](T v) { return damp::isfinite(v); };
    if constexpr (ND == 0) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        static_cast<void>(finite);
        return out; // none: no exponential to take
    } else if (!mat::all_of(Bd, finite) || !mat::all_of(Cd, finite)) {
        return damp::nullopt; // the exponential would carry it; refused before
    } else if constexpr (D == Domain::plant) {
        static_cast<void>(Ts);
        static_cast<void>(delay);
        mat::block<NX, ND>(out.Bd, 0, 0) = Bd;
    } else if constexpr (NOD == 0) {
        static_cast<void>(delay);
        const auto d = ::damp::discretize(StateSpace<NX, ND, 1, T>{.A = sys.A, .B = Bd}, Ts);
        if (!d) {
            return damp::nullopt;
        }
        mat::block<NX, ND>(out.Bd, 0, 0) = d->B;
    } else {
        const auto d = ::damp::discretize(StateSpace<NX, ND, NY, T>{.A = sys.A, .B = Bd, .C = sys.C, .D = Cd}, Ts, delay.output);
        if (!d) {
            return damp::nullopt;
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
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NM, typename Delay>
[[nodiscard]] constexpr damp::optional<Matrix<NX + delay_states<Delay, NU, NY>, NM, T>> measured_channel(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const MeasuredDisturbance<NX, NM, T>&    measured,
    const Delay&                             delay
) {
    const auto channel = held_channel<D>(sys, Ts, measured.Bd, Matrix<NY, NM, T>{}, delay);
    if (!channel) {
        return damp::nullopt;
    }
    return channel->Bd;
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
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, Walk W, typename... Opts>
consteval bool check_disturbance() {
    using Spec = option_t<kind::Disturbance, detail::Absent, Opts...>;
    constexpr bool fits = !DisturbanceModel<Spec> || DisturbanceModelFor<Spec, NX, NY, T>;
    constexpr bool named = !instance_of<Spec, PlantDisturbance> || (NW > 0 && NV == NW);
    static_assert(fits, "A CustomDisturbance is on the plant's states and outputs (or leaves C_d out), in the plant's scalar.");
    static_assert(
        named,
        "PlantDisturbance is the plant's own channel, B_d = G and C_d = H: a plant that names both, StateSpace<NX, NU, NY, T, NW, NV> with NV = NW > 0. "
        "On a plant that names neither, give the channel: CustomDisturbance{.Bd = ..., .Cd = ...}."
    );
    if constexpr (fits && named && DisturbanceModel<Spec>) {
        return check_walk<Spec, disturbance_states<Spec, NU, NY, NW>, T, W>(); // NW > 0 where a PlantDisturbance reads it
    } else {
        return fits && named;
    }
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

/**
 * @brief The channels a disturbance model enters through: into the discrete state update of the
 *        filter's @p model (the plant, then its delay states), into the readings, and into the
 *        continuous @p plant (Van Loan of the walk); none without a disturbance model
 *        (Absent, TrackedOutputs).
 *
 * | Disturbance model | B_d | C_d |
 * | --- | --- | --- |
 * | InputDisturbance | the model's B: d adds to u, through any delay states, so on a model with them none of its walk acts within the period (B_d,c = 0) | the model's D |
 * | OutputDisturbance | 0 | I: a bias on each reading |
 * | PlantDisturbance | the model's G, off the delay states | the plant's H |
 * | CustomDisturbance | its B_d on the plant's states, ZOH'd on a continuous plant | its C_d (zero left out) |
 */
template<typename Spec, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NXE, size_t NWE, size_t NVE>
[[nodiscard]] constexpr DisturbanceChannels<NX, NXE, NY, disturbance_states<Spec, NU, NY, NW>, T> disturbance_channels(
    const Spec&                                 spec,
    const StateSpace<NX, NU, NY, T, NW, NV>&    plant,
    const StateSpace<NXE, NU, NY, T, NWE, NVE>& model,
    T                                           Ts
) {
    constexpr size_t ND = disturbance_states<Spec, NU, NY, NW>;
    using Channels = DisturbanceChannels<NX, NXE, NY, ND, T>;
    if constexpr (instance_of<Spec, InputDisturbance>) {
        if constexpr (NXE == NX) {
            return Channels{.Bd = model.B, .Cd = model.D, .Bd_c = plant.B};
        } else {
            return Channels{.Bd = model.B, .Cd = model.D};
        }
    } else if constexpr (instance_of<Spec, OutputDisturbance>) {
        return Channels{.Cd = Matrix<NY, NY, T>::identity()};
    } else if constexpr (instance_of<Spec, PlantDisturbance>) {
        static_assert(NV == NW && NWE == NW, "PlantDisturbance takes C_d = H: H needs one column per column of G.");
        if constexpr (NV == NW && NWE == NW) {
            return Channels{.Bd = model.G, .Cd = plant.H, .Bd_c = plant.G};
        } else {
            return Channels{}; // the message says why: nothing further
        }
    } else if constexpr (DisturbanceModel<Spec>) {
        Channels out{.Bd_c = spec.Bd};
        if constexpr (Spec::ny > 0) {
            out.Cd = spec.Cd;
        }
        if (plant.Ts == T{0}) {
            // plant.A has already been sampled, so the exponential fails only on a non-finite B_d; it is
            // carried into Bd, which every design refuses with non_finite_model (finite_channels; the
            // target's measured and held channels).
            const auto d = discretize_zoh_impl(StateSpace<NX, ND, 1, T>{.A = plant.A, .B = spec.Bd}, Ts);
            mat::block<NX, ND>(out.Bd, 0, 0) = d ? d->B : spec.Bd;
        } else {
            mat::block<NX, ND>(out.Bd, 0, 0) = spec.Bd;
        }
        return out;
    } else {
        return Channels{};
    }
}

/**
 * @brief Whether a disturbance model's d reaches a late reading as it was when the reading was taken, a state of
 *        the plant held over the period (held_channel): with an OutputDelay in @p Delay, every one
 *        with states but InputDisturbance, whose d adds to u and so rides the model's own B and D.
 */
template<typename Spec, typename Delay>
inline constexpr bool held_on_late_readings = DisturbanceModel<Spec> && !instance_of<Spec, InputDisturbance> && (output_delay_states<Delay> > 0);

/**
 * @brief A disturbance's channels @p ch (disturbance_channels) on the filter's model with the
 *        delays `delay`: on readings that arrive late, the held_channel of its continuous B_d and
 *        its C_d, d reaching each reading as it was when the reading was taken. Without an
 *        OutputDelay, and for an InputDisturbance, @p ch itself.
 *
 * A non-finite B_d or C_d keeps @p ch, which carries it to the design's refusal; @p sys.A has
 * already been sampled, so the exponential fails on nothing else.
 */
template<typename Spec, size_t NX, size_t NXE, size_t NY, size_t ND, typename T, size_t NU, size_t NW, size_t NV, typename Delay>
[[nodiscard]] constexpr DisturbanceChannels<NX, NXE, NY, ND, T> on_late_readings(
    const Spec&                                    spec,
    const DisturbanceChannels<NX, NXE, NY, ND, T>& ch,
    const StateSpace<NX, NU, NY, T, NW, NV>&       sys,
    T                                              Ts,
    const Delay&                                   delay
) {
    static_cast<void>(spec);
    if constexpr (held_on_late_readings<Spec, Delay>) {
        static_assert(NXE == NX + delay_states<Delay, NU, NY>, "The channels are on the filter's model, with its delay states.");
        const auto held = held_channel<Domain::sampled>(sys, Ts, ch.Bd_c, ch.Cd, delay); // a late reading needs the continuous plant
        return held ? *held : ch;
    } else {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(delay);
        return ch;
    }
}

/** @brief A disturbance model's channels on a filter's model, which its filter and its target both read (model_channels). */
template<size_t NX, size_t NXE, size_t NY, size_t ND, typename T>
struct ModelChannels {
    DisturbanceChannels<NX, NXE, NY, ND, T> given{}; ///< As the disturbance model gives them (disturbance_channels)
    DisturbanceChannels<NX, NXE, NY, ND, T> held{};  ///< As they reach the readings, a late one's as d was when it was taken (on_late_readings)
};

/** @brief The channels of the disturbance model @p Spec on the model of a plant with the delays @p Delay. */
template<typename Spec, typename Delay, size_t NX, size_t NU, size_t NY, typename T, size_t NW>
using channels_t = ModelChannels<NX, NX + delay_states<Delay, NU, NY>, NY, disturbance_states<Spec, NU, NY, NW>, T>;

/** @brief The channels of the disturbance model @p spec on @p m, the model of @p sys with @p delay (sampled_model); empty when that was refused. */
template<typename Spec, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Delay>
[[nodiscard]] constexpr channels_t<Spec, Delay, NX, NU, NY, T, NW> model_channels(
    const Spec&                                                              spec,
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>& m,
    T                                                                        Ts,
    const Delay&                                                             delay
) {
    if (m.status != DesignStatus::ok) {
        return {};
    }
    const auto given = disturbance_channels(spec, sys, m.law, Ts);
    return {.given = given, .held = on_late_readings(spec, given, sys, Ts, delay)};
}

/**
 * @brief Whether the disturbance augment is detectable from the readings: rank
 *        [A − I, B_d; C, C_d] = NX + ND (with (A, C) detectable, which the filter DARE checks).
 *
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 */
template<size_t NX, size_t NY, size_t ND, typename T>
[[nodiscard]] constexpr bool augment_detectable(const Matrix<NX, NX, T>& A, const Matrix<NY, NX, T>& C, const Matrix<NX, ND, T>& Bd, const Matrix<NY, ND, T>& Cd) {
    Matrix<NX + NY, NX + ND, T> test{};
    mat::block<NX, NX>(test, 0, 0) = A - Matrix<NX, NX, T>::identity();
    mat::block<NX, ND>(test, 0, NX) = Bd;
    mat::block<NY, NX>(test, NX, 0) = C;
    mat::block<NY, ND>(test, NX, NX) = Cd;
    return mat::rank(test) == NX + ND;
}

/** @brief The filter's model with the disturbance states last: [A B_d; 0 I], [B; 0], [C C_d], D. */
template<size_t NWK, size_t NXE, size_t NU, size_t NY, size_t ND, typename T, size_t NWE, size_t NVE>
[[nodiscard]] constexpr StateSpace<NXE + ND, NU, NY, T, NWK, NVE> disturbance_augment(
    const StateSpace<NXE, NU, NY, T, NWE, NVE>& model,
    const Matrix<NXE, ND, T>&                   Bd,
    const Matrix<NY, ND, T>&                    Cd,
    T                                           Ts
) {
    StateSpace<NXE + ND, NU, NY, T, NWK, NVE> aug{.D = model.D, .H = model.H, .Ts = Ts};
    mat::block<NXE, NXE>(aug.A, 0, 0) = model.A;
    mat::block<NXE, ND>(aug.A, 0, NXE) = Bd;
    mat::block<ND, ND>(aug.A, NXE, NXE) = Matrix<ND, ND, T>::identity();
    mat::block<NXE, NU>(aug.B, 0, 0) = model.B;
    mat::block<NY, NXE>(aug.C, 0, 0) = model.C;
    mat::block<NY, ND>(aug.C, 0, NXE) = Cd;
    return aug;
}

/** @brief A filter's model on [x; d] before its noise, and what it is built from (augmented_filter_model). */
template<size_t NX, size_t NXE, size_t NU, size_t NY, size_t ND, typename T, size_t NW, size_t NV, size_t NWK>
struct AugmentedFilterModel {
    StateSpace<NXE + ND, NU, NY, T, NWK, NV> law{};                    ///< The plant, its delay states, then d, with G on it
    StateSpace<NXE, NU, NY, T, NW, NV>       plant{};                  ///< The model before d: the plant and its delay states (sampled_model)
    DisturbanceChannels<NX, NXE, NY, ND, T>  given{};                  ///< d's channels as the disturbance model gives them
    DisturbanceChannels<NX, NXE, NY, ND, T>  channels{};               ///< As they reach the readings, a late one's as d was when it was taken
    DesignStatus                             status{DesignStatus::ok}; ///< ok, or why the plant, Ts, the delay, or a channel was refused
};

/**
 * @brief The filter's model a disturbance model @p spec adds to @p sys, before its noise: the plant
 *        in its own time domain (@p D plant) or sampled at @p Ts, with the delay states of
 *        @p delay, then d's states, d reaching a late reading as it was when the reading was taken
 *        (on_late_readings). G is the plant's with I on d in the plant's domain, and I on every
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
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename Delay>
[[nodiscard]] constexpr auto augmented_filter_model(
    const StateSpace<NX, NU, NY, T, NW, NV>&                                 sys,
    T                                                                        Ts,
    const Spec&                                                              spec,
    const Delay&                                                             delay,
    const SampledModel<NX + delay_states<Delay, NU, NY>, NU, NY, T, NW, NV>* model = nullptr,
    const channels_t<Spec, Delay, NX, NU, NY, T, NW>*                        channels = nullptr
) {
    constexpr size_t                                          NXE = NX + delay_states<Delay, NU, NY>;
    constexpr size_t                                          ND = disturbance_states<Spec, NU, NY, NW>;
    constexpr size_t                                          NWK = (D == Domain::plant) ? (NW + ND) : (NXE + ND);
    AugmentedFilterModel<NX, NXE, NU, NY, ND, T, NW, NV, NWK> out{};
    const auto                                                m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    out.status = m.status;
    if (m.status != DesignStatus::ok) {
        return out;
    }
    out.plant = m.law;
    const auto ch = (channels != nullptr) ? *channels : model_channels(spec, sys, m, Ts, delay);
    out.given = ch.given;
    out.channels = ch.held;
    if (!finite_channels(out.given) || !finite_channels(out.channels)) {
        out.status = DesignStatus::non_finite_model;
        return out;
    }
    out.law = disturbance_augment<NWK>(m.law, out.channels.Bd, out.channels.Cd, (D == Domain::plant) ? sys.Ts : Ts);
    if constexpr (D == Domain::plant) {
        mat::block<NXE, NW>(out.law.G, 0, 0) = m.law.G; // the plant's noise inputs, then d's walk
        mat::block<ND, ND>(out.law.G, NXE, NW) = Matrix<ND, ND, T>::identity();
    } else {
        out.law.G = Matrix<NXE + ND, NXE + ND, T>::identity(); // on every state: the noise is one period of the continuous noise
    }
    return out;
}

} // namespace detail
} // namespace design
} // namespace damp
