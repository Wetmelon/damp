// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file law.hpp
 * @brief Names the runtime a design deploys as, from the design's result: Law<kRes, T>.
 *
 * Law is written once, here. Each runtime's header registers the results it runs
 * (detail::law_family, detail/law_family.hpp) and exports this header.
 */

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"        // IWYU pragma: export
#include "damp/detail/law_family.hpp" // IWYU pragma: export

// A product with a matrix of a constexpr design goes through detail::sparse_mul (matrix/pattern_matrix.hpp),
// expanded at compile time over the entries that are not exactly 0. A design made at start-up is
// detail::StartUpLaw, which refuses its construction. Each runtime's header registers its results and
// says in their law_family what the structure is.

namespace damp {

/**
 * @brief Names the runtime a design deploys as: `Law<kRes, float> law;`.
 *
 * `kRes` is a design result with a name and static storage: at namespace scope, or a `static`
 * member or local. The type is named by the design instead of its sizes, so it can be written where
 * C++ deduces no type, such as a struct member. Every law and filter design deploys this way, from
 * a PID to an MPC, and getting started shows a first one (docs/getting_started.md, "A first law").
 *
 * @code
 * constexpr double kTs = 0.01; // [s]
 * // A PI from gains you have, its command inside 0 to 100 %
 * constexpr auto kPi = design::pid(
 *     design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = 0.0, .upper = 100.0});
 *
 * static constinit Law<kPi, float> law; // the design's law, in float: each tick, u = law.step(r, y);
 *
 * struct Axis {
 *     Law<kPi, float> law; // as a member, where C++ deduces no type
 *     float           offset{0.0f};
 * };
 * @endcode
 *
 * @par Choosing a spelling
 * A `constexpr` design has three spellings, which run the same law. They differ in where the gains
 * and the limits live, and in what can change at run time.
 *
 * | Spelling | Gains and limits | What can change at run time | Use it for |
 * | --- | --- | --- | --- |
 * | `Law<kRes, T>` | constants of the type, in flash and folded into the tick, with no RAM | nothing: it has no `set_gains` and no `set_limits` | a fixed design |
 * | `Law<kRes, T>::Tunable` | members, on the design's structure | their values, within that structure, with `set_gains` and `set_limits` | gains or limits that move at run time |
 * | `Law<kRes, T>::Dense` | members, every term and every entry held | anything a design of the same shape has, with `set_gains` and `set_limits`, or by assigning a redesign | a retune that changes the structure, and a design made at start-up |
 *
 * Where flash has wait states and no cache, keep the tick of a `Law<kRes, T>` in RAM or in tightly
 * coupled memory.
 *
 * @par Structure
 * The structure of a design is which terms it has, its sizes, which limits it gives, and which
 * entries of each matrix are exactly 0. `Law<kRes, T>` and `::Tunable` keep it, so a term, a
 * limit, or an entry that the design does not have costs no code and no RAM.
 *
 * `::Tunable` refuses a gain that needs a term or a nonzero the design does not have: the setter
 * returns false and nothing changes. A limit the design left out reads back unbounded, and setting it
 * does not compile. `::Dense` takes them all, but for the limits an MPC or an MHE has as rows of its QP: a
 * PI can become a PID, `K` can gain a nonzero, and a limit left out can be set.
 *
 * A zero that comes from the model stays a zero in any redesign on that model. A zero that a weight
 * happened to produce may not, and a gain that needs that entry needs `::Dense`.
 *
 * The tick multiplies only by the entries that are not exactly 0. This removes the work of a delay
 * state, a plant with an integrator, decoupled axes, a block-diagonal plant, or a measurement of a
 * single state. It needs no floating-point flag: the zeros are not in the code, where a compiler
 * has to keep `0·x` unless `-ffinite-math-only` and `-fno-signed-zeros` let it drop the product.
 *
 * @par Checks and assignment
 * A `Law<kRes, T>` and its `::Tunable` are checked where they are declared. A failed design does
 * not compile, so `valid()` is always true, with no flag and no branch in the tick. An MPC on the
 * measured state and an MHE are the exceptions: their `Law` is their runtime, which keeps the flag.
 *
 * Assigning a design or another runtime to either is a compile error, whose message names
 * `set_gains` and `::Dense`. For a member that a redesign replaces, declare
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 *
 * @par A design made at start-up
 * A design made when the program starts, from values measured or identified then, has no structure
 * to keep and no constants to fold. Its `Law<kRes, T>` does not compile, and the message names
 * `::Dense`: deploy it as `Law<kRes, T>::Dense law{kRes.as<T>()};`. Two designs need a note:
 * - A repetitive design's buffer is its period, so one made at start-up names the size of its
 *   buffer in the design call, `design::repetitive<MaxPeriod>(spec, Ts)`.
 * - An MHE holds its data as members on every spelling, so the `Law` of a `design::mhe` made at
 *   start-up compiles. It is the `::Dense` itself.
 *
 * @par Where the design and the law go
 * Put the design and its law in the file that ticks them, both `static`, as above, and let other
 * files call that file's functions. Two files may each name their design `kRes`: each law runs its
 * own file's. A design that several files must name goes in a header as
 * `inline constexpr`, and one file defines the law, `constinit Law<kRes, T> law;` (docs/guide.md,
 * "Sharing a design between files").
 *
 * Do not share a plain `constexpr` design through a header. It has internal linkage, so each file
 * has its own `kRes` and its own `Law` type. GCC links such a law. Clang warns that it is not
 * defined (`-Wundefined-internal`), and the link fails with an undefined symbol.
 *
 * @par What each design deploys as
 * `set_gains(g)` takes the gains or the spec, and `set_gains(res)` a redesign of the same shape.
 * `set_limits(opts...)` takes the options that limit the law, one or more, and keeps the others.
 *
 * | Design | Runtime | Retuned on `::Tunable` with |
 * | --- | --- | --- |
 * | `design::state_feedback` | `StateFeedback`, with its gain, its target's maps, and its estimator on the design's nonzeros | `set_gains(K)` for the gain alone, `set_gains(res)`, `set_limits(opts...)` |
 * | `design::mpc` | `MPC`, with rows on `u` only where the design bounds `u`, and its estimator on the design's nonzeros. The `Law` holds the QP's data as constants of the type and the limits in force as members; `::Tunable` holds both as members | `set_limits(opts...)`, which the `Law` has too, and `law.estimator.set_gains(M)` |
 * | `design::explicit_mpc` | `MPC` with its `PiecewiseAffineLaw` in place of the QP solver. The `Law` holds the table and the limits as constants of the type, sized on the design's own regions, facets, and hyperplanes, and its estimator on the design's nonzeros; `::Tunable` holds both as members, and `::Dense` the table with its room | `law.estimator.set_gains(M)`: the limits are the regions', fixed |
 * | `design::observer`, `design::kalman` | `FixedGainObserver`. With a `KalmanNoise`, `Law<kRes, T>::Recursive` is the `KalmanFilter` of the same model and noise, and does not compile for a gain placed or given | `set_gains(M)`, `set_gains(res)` |
 * | `design::mhe` | `MHE`. Its QP data are members, with rows on d̂ only where the design bounds it. Its `::Tunable` is its `Law` | `set_limits(opts...)` |
 * | `design::eso` | `ESO` | `set_gains(res)` |
 * | `design::state_feedforward`, `design::output_inverse` | `StateFeedforward`, `OutputInverse` | `set_gains(res)` |
 * | `design::pid` | `PIDController`, in the narrowest mode its gains need. `Kp`, `Tf`, and `tracking_time` at 0, and `b` and `c` at 0 or 1, are no member and no code. `::Dense` is the full PID | `set_gains(g)`, `set_limits(opts...)` |
 * | `design::pr` | `PRController`, with the design's resonators, and no tracking time where it is 0 | `set_gains(g)`, `set_frequency(f)`, `set_limits(opts...)` |
 * | `design::lead_lag`, `design::lead`, `design::lag` | `LeadLagController`, with the design's sections | `set_gains(g)`, `set_limits(opts...)` |
 * | `design::smc`, `design::stsmc` | `SMCController`, `STSMCController`, without the boundary layer or the linear terms a design leaves at 0 | `set_gains(g)`, `set_limits(opts...)` |
 * | `design::adrc` | `StateFeedback` under the name `ADRC`, as `design::state_feedback`'s with a placed filter and an `InputDisturbance` | `set_gains(res)`, `set_limits(opts...)` |
 * | `design::smith_predictor` | `SmithPredictor`, its primary the design's PID in its narrowest mode. `::Dense` has a full PID | `primary().set_gains(g)`, `set_limits(opts...)` |
 * | `design::repetitive` | `RepetitiveController`, on a buffer of the design's period, or the larger one it names | `set_gains(g)`, `set_frequency(f)`, within the buffer |
 * | `design::esc`, `design::esc_mppt` | `ExtremumSeekingController`, without a low-pass at `lowpass_omega = 0` | `set_gains(g)`, `set_limits(opts...)` |
 * | `design::pll` | `PLL` of the input the design names | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
 * | `design::sogi_fll` | `SOGIFLL` | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
 * | `design::encoder_tracker`, `design::exact_differentiator` | `EncoderTracker`, `ExactDifferentiator` | `set_gains(g)`, `set_gains(res)` |
 * | `design::dob`, `design::innovation_dob` | `DOB`, `InnovationDOB` | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
 * | `design::complementary`, `design::madgwick`, `design::mahony` | `ComplementaryFilter`, `MadgwickFilter`, `MahonyFilter`, the last without an integral at `Ki = 0` | `set_gains(g)`, `set_gains(res)` |
 * | `design::rls`, `design::first_order_plant_estimator` | `RLS`, `FirstOrderPlantEstimator`, their estimates members on every spelling | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
 * | `design::parameter_drift_monitor` | `ParameterDriftMonitor`, its averages members on every spelling | `set_gains(g)`, `set_gains(res)` |
 * | the filter designs (`design::lowpass`, `design::notch`, `design::fir`, …) | `FirstOrderSection`, `Biquad`, `BiquadCascade`, `LowPass`, or `FirFilter` | `set_gains(res)` |
 * | `design::input_shaper` (`damp/trajectory/input_shaper.hpp`, outside `control.hpp`) | `trajectory::InputShaper` | `set_gains(res)` |
 * | a planned move (`design::trajectory`, `design::topp`, and `design::cartesian_move`, in `damp/trajectory/`, outside `control.hpp`) | `trajectory::Trajectory`, its clock a member on every spelling | `set_profile(res)` |
 * | `design::cam_profile` (`damp/trajectory/cam.hpp`, outside `control.hpp`) | `trajectory::CamFollower`, its leader and follower maps members on every spelling | nothing. A `::Dense` takes another cam by assigning a new `CamFollower` |
 *
 * A few designs have no `Law`, and naming one does not compile. The ESKFs and the INS have a noise
 * and gates but no gain, and the relay test is an experiment: each deploys as its runtime built
 * from the result, `ErrorStateKalmanFilter<9, float> eskf{kRes.as<float>()};`.
 * `design::state_variable_filter` deploys as a `StateVariableFilter`, which runs the one design on
 * as many signals as you name.
 *
 * @tparam Res The design's result: a named object with static storage
 * @tparam T   The scalar the runtime ticks in, such as `float`
 * @tparam Design Left out: `kRes` under a name that holds its numbers, so that two files that each
 *                have a `static constexpr auto kRes` run each its own on every compiler
 */
template<const auto& Res, typename T, const auto& Design = detail::law_named<Res, T>()>
struct Law {
    static_assert(sizeof(T) == 0,
                  "Law<kRes, T>: kRes is not a design with a Law. An ESKF's, INS's or relay test's deploys as its runtime built from the result: "
                  "ErrorStateKalmanFilter<9, float> eskf{kRes.as<float>()};. A law's or a filter's design has a Law with its runtime's header, which damp/control.hpp includes.");
};

/**
 * @brief Refuses a design made at start-up where the Law is constructed, with a message that names
 *        `Law<kRes, T>::Dense`, the runtime it runs as.
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T, const auto& Design>
    requires detail::law_design<Design, T>
struct Law<Res, T, Design> : detail::StartUpLaw<Design, typename detail::law_dense<Design, T>::type>, detail::law_extras<Design, T>::type {};

/**
 * @brief Runs a `constexpr` design as its family's runtime on the design's structure, its gains and
 *        limits constants of the type, in flash and folded into the tick.
 *
 * What the structure is, and what set_gains and set_limits retune on `::Tunable`, is the family's
 * (detail::law_family). A failed or continuous design, one with a gain outside its domain in T or
 * with a limit that is not a box, does not compile wherever the Law is declared, and the error says
 * which. Nothing is assigned to it.
 */
template<const auto& Res, typename T, const auto& Design>
    requires(detail::law_design<Design, T> && detail::constant_design<Design> && !detail::member_law_design<Design>)
struct Law<Res, T, Design> : detail::ConstantLaw<Design, typename detail::law_runtime<Design, T, detail::Storage::constants>::type, T>, detail::law_extras<Design, T>::type {
    /** @brief Holds the values of the same structure as members, which set_gains and set_limits change within it. */
    using Tunable = detail::TunableLaw<Design, typename detail::law_runtime<Design, T, detail::Storage::members>::type, T, typename detail::law_extras<Design, T>::type>;

    using Dense = detail::law_dense<Design, T>::type; ///< The runtime on dense members, every term held: the type of a member a redesign assigns

    static_assert(detail::law_runs<Design, T>()); // the error names what does not run

    using detail::ConstantLaw<Design, typename detail::law_runtime<Design, T, detail::Storage::constants>::type, T>::operator=;
};

/**
 * @brief Runs a design whose data stay members on every spelling (an MHE): one of the same type assigned replaces it. A `constexpr` design that failed, or that
 *        `.as<T>()` refuses, does not compile, and the error names its status.
 *
 * Its QP data are members that set_limits rewrites, so its ::Tunable is this Law. Its one structure
 * is its limits: a `constexpr` design that leaves out the limit on d̂ (a DisturbanceLimits) gives a Law
 * without its rows, whose set_limits does not compile with it and which is then not its ::Dense.
 */
template<const auto& Res, typename T, const auto& Design>
    requires(detail::law_design<Design, T> && detail::member_law_design<Design>)
struct Law<Res, T, Design> : detail::law_runtime<Design, T, detail::Storage::members>::type {
    /** @brief Names the runtime that this Law is: ::Dense, or that without the rows of a limit the design leaves out. */
    using Runtime = detail::law_runtime<Design, T, detail::Storage::members>::type;

    using Dense = detail::law_dense<Design, T>::type;    ///< The runtime the design runs as, every limit's rows held
    using Tunable = Law;                                 ///< The Law itself: its data are members, which set_limits rewrites
    static_assert(detail::member_law_runs<Design, T>()); // a constexpr design that failed, or that T cannot hold, does not compile: the error names its status

    /** @brief The design's law. */
    constexpr Law() : Runtime{detail::design_for<Runtime, T>(Design)} {}

    using Runtime::operator=;
};

/**
 * @brief Names the runtime a design of type @p Result runs as on dense members: `Law<kRes, T>::Dense`,
 *        from the result's type where there is no `constexpr` design to name.
 *
 * For a member that holds a law designed at start-up, or one a redesign assigns:
 *
 * @code
 * struct Axis {
 *     damp::runtime_t<decltype(design::state_feedback(kPlant, kTs, kCost)), float> law{};
 * };
 * @endcode
 *
 * @tparam Result The design's result type, `decltype(res)`
 * @tparam T      The scalar the runtime ticks in
 */
template<typename Result, typename T = float>
using runtime_t = detail::law_dense<detail::design_type<damp::remove_cvref_t<Result>>, T>::type;

} // namespace damp
