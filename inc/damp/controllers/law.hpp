// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file law.hpp
 * @brief Law<kRes, T>: the runtime a design result deploys as, named by the result
 *
 * Law is written once, here. Each runtime's header registers the results it runs
 * (detail::law_family, detail/law_family.hpp) and exports this header.
 */

#include "damp/controllers/detail/law_detail.hpp" // IWYU pragma: export
#include "damp/controllers/detail/law_family.hpp" // IWYU pragma: export

namespace damp {

/**
 * @brief The runtime a design result deploys as, named by the result: `Law<kRes, float> law;`
 *
 * A struct member's type cannot be deduced, so it is named by its design instead of its sizes.
 * kRes is a named result with static storage (namespace scope, or a `static` member or local).
 *
 * A `constexpr` kRes's Law has three spellings, the same ticks on each:
 * - `Law<kRes, T>`, the default: the structure is the design's (which terms exist, the sizes,
 *   which entries of each matrix are exactly 0, which limits it gives), and the values, the gains
 *   and the limits, are constants of the type, in flash and folded into the tick: no RAM for them,
 *   and no set_gains or set_limits. A term or a limit the design does not have costs no code and
 *   no RAM. For
 *   deploying a fixed design; where flash has wait states and no cache, keep the tick in RAM or
 *   tightly coupled memory.
 * - `Law<kRes, T>::Tunable`: the same structure with the values members, which set_gains and
 *   set_limits retune at run time within that structure, refusing (false, nothing changed) a gain
 *   that needs a term or a nonzero, or a limit, the design does not have. A limit the design left
 *   out reads back unbounded from limits(), and set_limits takes it unbounded again. For gains or
 *   limits that move at run time.
 * - `Law<kRes, T>::Dense`: the family's runtime class on dense members, which any design of the
 *   same shape fits: a retune that changes the structure (a PI becoming a PID, a new nonzero in
 *   K, a limit the design left out), a member a redesign assigns, `Law<kRes, T>::Dense
 *   law{kRes.as<T>()};`.
 *
 * Nothing is assigned to the Law or to its ::Tunable: assigning is a compile error that names
 * set_gains and ::Dense. Their design is checked where they are declared, a failed one a compile
 * error, so their valid() is true with no flag and no branch in the tick. An MPC on the measured
 * state and an MHE are the exceptions: their Law is their runtime, which keeps the flag.
 *
 * Every product with a matrix of a `constexpr` design's Law or ::Tunable goes through one masked
 * product (matrix/pattern_matrix.hpp: sparse_mul), expanded at compile time over the
 * entries of the design's matrix that are not exactly 0: the Law holds those entries' values as
 * constants of the type, ::Tunable as members, and ::Dense holds every entry, its product the
 * dense one. A zero entry is never written into the code, so it costs nothing under any
 * floating-point flags: no -ffinite-math-only or -fno-signed-zeros is needed to drop 0·x, which
 * IEEE rules make NaN for an infinite x. That removes the sparse work of a delay state, a plant
 * with an integrator, decoupled axes, a block-diagonal plant or a measurement of a single state. A
 * zero that comes from the model stays a zero on any redesign on that model; one that a weight
 * happened to produce may not, and a gain that needs it is ::Dense's.
 *
 * On a kRes initialized at start-up, from values measured or identified at init, there is no
 * structure from the design and nothing to hold as constants of a type, so its Law is refused where
 * it is constructed, with a message naming `::Dense` (detail::StartUpLaw): such a design deploys as
 * the family's runtime on dense members, `Law<kRes, T>::Dense law{kRes.as<T>()};`, which a runtime
 * of the same shape assigned replaces. A repetitive design's buffer is its period, so a start-up one
 * names the buffer its ::Dense runs on in its call, design::repetitive<MaxPeriod>(spec, Ts). A
 * start-up design::mhe's Law is not refused: an MHE's data are members on every spelling, so it is
 * the ::Dense itself.
 *
 * @code
 * inline constexpr auto kRes = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::KalmanNoise{.Q = Qn, .R = Rn});
 *
 * struct Axis {
 *     Law<kRes, float> law; // the design's law, in float, on its nonzeros as constants
 *     float            offset{0.0f};
 * };
 * @endcode
 *
 * A design and its law belong in the file that ticks them, both `static`
 * (`static constexpr auto kRes = design::…;`, `static constinit Law<kRes, T> law;`), and other
 * files call that file's functions. A design several files must name sits in a header as
 * `inline constexpr`, as above, and one file defines the law (`constinit Law<kRes, T> law;`). Law
 * names its design by reference, and a plain `constexpr` at namespace scope has internal linkage,
 * one kRes per file, so each file's Law is a different type. Clang then gives the law internal
 * linkage and does not emit it for the other files: it warns that the law is not defined
 * (-Wundefined-internal), and the link fails with an undefined symbol. GCC links it.
 *
 * The runtime's header defines it for the results that runtime is built from, each with the three
 * spellings and what set_gains retunes on ::Tunable:
 * - StateFeedback, the LQ runtime (controllers/state_feedback_runtime.hpp, which lqr.hpp, lqi.hpp,
 *   lqg.hpp and lqgi.hpp include): K, the integrated outputs, the target's maps and
 *   the filter on the design's nonzeros; set_gains(K) retunes the gain (the integrators'
 *   back-calculation map recomputed), set_gains(res) installs a redesign of the same shape.
 * - The observers (estimation/fixed_gain_observer.hpp), design::observer's of any kind:
 *   FixedGainObserver's A, B, C, D and M, set_gains(M) and set_gains(res). A filter designed from a
 *   noise (design::kalman's) also names its recursive filter, `Law<kRes, float>::Recursive` (and
 *   `::Tunable::Recursive`, the same type): the KalmanFilter of the same model and noise, on the
 *   design's constants, as it has no gain to set. On a gain placed or given, `::Recursive` does not
 *   compile and says why.
 * - design::eso's ESO (estimation/eso.hpp): Φ, Γ and L, set_gains(res).
 * - The model inverses (design/model_inverse.hpp: StateFeedforward, OutputInverse): their maps,
 *   set_gains(res).
 * - MPC (controllers/mpc.hpp): its QP data is dense, members that set_limits rewrites on every
 *   spelling, and its filter, when it has one, is on the design's nonzeros, constants on the Law
 *   and members on ::Tunable, retuned through `law.estimator`. A Law or
 *   ::Tunable has u rows in its QP only where the design bounds u.
 * - design::mhe's MHE (estimation/mhe.hpp): its QP data in members, with rows on d̂ only where the
 *   design bounds it. Its ::Tunable is its Law.
 *
 * Each SISO law's structure, when kRes is `constexpr`: PIDController (controllers/pid.hpp:
 * design::pid, the narrowest mode its gains need and the terms they hold: K_p, b, c, T_f and T_t
 * at an exact 0 or 1 are no member and no code; `::Dense` the full PID), PRController
 * (controllers/pr.hpp: design::pr, the bank's resonators), LeadLagController
 * (controllers/lead_lag.hpp: the sections), RepetitiveController (controllers/repetitive.hpp: its
 * buffer the design's period, no set_gains), SMCController and STSMCController
 * (controllers/smc.hpp, controllers/stsmc.hpp), ADRCController (controllers/adrc.hpp: the order,
 * its ESO's maps constants on the Law and members on `::Tunable`), ExtremumSeekingController
 * (controllers/esc.hpp: its low-pass at lp_omega = 0 none) and SmithPredictor
 * (controllers/smith_predictor.hpp: the delay states and its primary the PID's narrowest mode and
 * terms, no stale gain for a delay of whole samples; `::Dense` a full PID primary); the SMC's
 * boundary layer, the STSMC's k_lin and φ and the PR's tracking time likewise, where the design
 * leaves them at 0. On the Law the gains, T_s, the coefficients the tick computes from them and the
 * limits fold into it.
 *
 * The scalar estimators, their gains and limits constants of the type as a SISO law's are:
 * - design::pll's PLL (filters/pll.hpp), of the input its design names: the phase loop, its loop
 *   filter's PI and its band, which set_limits(lim) moves.
 * - design::encoder_tracker's EncoderTracker (encoder/tracker.hpp).
 * - design::sogi_fll's SOGIFLL (filters/sogi.hpp), and set_limits(lim) for its band;
 *   design::exact_differentiator's RobustExactDifferentiator (filters/differentiator.hpp).
 * - design::dob's DOB and design::classical_dob's ClassicalDOB (estimation/dob.hpp): a box on d̂ the
 *   design leaves out is none.
 * - design::madgwick's, design::mahony's and design::complementary's filters
 *   (estimation/sensor_fusion.hpp). A Mahony filter at Kᵢ = 0 holds no integral.
 * - design::rls's RLS (estimation/rls.hpp), design::first_order_plant_estimator's and
 *   design::parameter_drift_monitor's (estimation/parameter_estimation.hpp): θ, P and the averages
 *   are memory, members on every spelling.
 * Each retunes with set_gains(g), its spec or gains, and takes a redesign with set_gains(res).
 *
 * - The filter designs (filters/): FirstOrderSection, Biquad, BiquadCascade, LowPass and FirFilter,
 *   their coefficients constants, a FIR's delay line the design's own taps; set_gains(res).
 * - design::input_shaper's trajectory::InputShaper (trajectory/input_shaper.hpp, opt-in): its delay line the
 *   design's longest delay; set_gains(res).
 *
 * The ESKFs and INS, whose noise and gates are no gain, and the relay test, an experiment, have no
 * Law: each deploys as its runtime built from the result
 * (`ErrorStateKalmanFilter<9, float> eskf{kRes.as<float>()};`), and a Law of one does not compile and
 * says so. Nor has design::state_variable_filter's: its StateVariableFilter runs the one design on
 * as many signals as the caller names, which the design does not hold.
 *
 * @tparam Res The design result
 * @tparam T   The runtime scalar
 */
template<const auto& Res, typename T>
struct Law {
    static_assert(sizeof(T) == 0, "Law<kRes, T>: kRes is not a design with a Law. An ESKF's, INS's or relay test's deploys as its runtime built from the result: ErrorStateKalmanFilter<9, float> eskf{kRes.as<float>()};. A law's or a filter's design has a Law with its runtime's header, which damp/control.hpp includes.");
};

/**
 * @brief Law<kRes, T> of a design made at start-up: refused where it is constructed, with a message
 *        that names `Law<kRes, T>::Dense`, the runtime it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires detail::law_design<Res, T>
struct Law<Res, T> : detail::StartUpLaw<Res, typename detail::law_dense<Res, T>::type>, detail::law_extras<Res, T>::type {};

/**
 * @brief Law<kRes, T> of a `constexpr` design: its family's runtime on the design's structure, its
 *        gains and limits constants of the type, in flash and folded into the tick
 *
 * What the structure is, and what set_gains and set_limits retune on `::Tunable`, is the family's
 * (detail::law_family). A failed or continuous design, one with a gain outside its domain in T or
 * with a limit that is not a box, does not compile wherever the Law is declared, and the error says
 * which. Nothing is assigned to it.
 */
template<const auto& Res, typename T>
    requires(detail::law_design<Res, T> && detail::constant_design<Res> && !detail::member_law_design<Res>)
struct Law<Res, T> : detail::ConstantLaw<Res, typename detail::law_runtime<Res, T, true>::type, T>, detail::law_extras<Res, T>::type {
    using Tunable = detail::TunableLaw<Res, typename detail::law_runtime<Res, T, false>::type, T, typename detail::law_extras<Res, T>::type>; ///< The same structure, its values members: set_gains and set_limits within it
    using Dense = detail::law_dense<Res, T>::type;                                                                                            ///< The runtime on dense members, every term held: the type of a member a redesign assigns

    static_assert(detail::law_runs<Res, T>()); // the error names what does not run

    using detail::ConstantLaw<Res, typename detail::law_runtime<Res, T, true>::type, T>::operator=;
};

/**
 * @brief Law<kRes, T> of a design whose data stay members on every spelling (an MPC on the measured
 *        state, an MHE): its runtime, which one of the same type assigned replaces. A failed
 *        `constexpr` design does not compile, and the error names its status.
 *
 * Its QP data are members that set_limits rewrites, so its ::Tunable is this Law. Its one structure
 * is its limits: a `constexpr` design that leaves out the limit on u (an MPC's ActuatorLimits) or on
 * d̂ (an MHE's DisturbanceLimits) gives a Law without its rows, whose set_limits refuses to add it
 * and which is then not its ::Dense.
 */
template<const auto& Res, typename T>
    requires(detail::law_design<Res, T> && detail::member_law_design<Res>)
struct Law<Res, T> : detail::law_runtime<Res, T, false>::type {
    using Runtime = detail::law_runtime<Res, T, false>::type; ///< The runtime it is: ::Dense, or that without the rows of a limit the design leaves out
    using Dense = detail::law_dense<Res, T>::type;            ///< The runtime the design runs as, every limit's rows held
    using Tunable = Law;                                      ///< The Law itself: its data are members, which set_limits rewrites
    static_assert(detail::member_law_runs<Res>());            // a failed constexpr design does not compile: the error names its status

    /** @brief The design's law. */
    constexpr Law() : Runtime{detail::design_for<Runtime, T>(Res)} {}

    using Runtime::operator=;
};

} // namespace damp
