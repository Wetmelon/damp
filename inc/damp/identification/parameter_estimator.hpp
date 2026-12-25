// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file parameter_estimator.hpp
 * @brief Estimates the physical parameters of a state-space plant while its loop runs, from the function that makes the
 *        model of them: design::parameter_estimator → design::ParameterEstimatorResult → PlantParameterEstimator.
 *
 * The function is the one a `design::adaptive` law makes its design on, so the estimate goes to
 * `law.set_plant(fit.parameters())` as it is.
 *
 * A first-order plant with one input and one output has `FirstOrderPlantEstimator`, and a regression of your own
 * `RLS`. An `AdaptationGate` (parameter_estimation.hpp) decides when an estimate is good enough to use.
 */

#include "damp/backend.hpp"
#include "damp/controllers/adaptive.hpp"   // design_function_holds_nothing
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/estimate_box.hpp"
#include "damp/estimation/detail/kalman_design.hpp" // check_noise_size
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/kalman_filter.hpp"   // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/identification/rls.hpp"         // IWYU pragma: export
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @brief Says how fast each estimated parameter may drift, as the density of a random walk.
 *
 * A parameter with a walk q is expected to move by @f$\sigma = \sqrt{q \tau}@f$ in @f$\tau@f$ seconds, so choose
 * @f$q = \sigma^2 / \tau@f$ from how far it may move in a given time. A larger walk lets the estimate follow a change
 * sooner, and passes more of the readings' noise into it. Left out, or 0 on a parameter, the parameter is taken as
 * constant, and its estimate settles for good. Give one to a parameter that starts far from its value too: the filter is
 * linear about its estimate, and without a walk it can grow sure of a wrong value on the way.
 *
 * Write it as a list with one entry per parameter, `ParameterWalk{.walk = {1e-2, 1e-4}}`, as a number for one
 * parameter, or as a matrix, `ParameterWalk{.walk = diag(1e-2, 1e-4)}`, as a disturbance model's `.walk` is written.
 * A count other than the number of parameters does not compile, and a walk that is negative or not finite is refused
 * with `DesignStatus::bad_weights`.
 *
 * @tparam NP   The parameters
 * @tparam T    The scalar, which the design converts to its own
 * @tparam Walk What the walk is written as, a list or a matrix (deduced)
 */
template<size_t NP = 1, typename T = double, typename Walk = detail::ListField<NP, T>>
struct ParameterWalk {
    static constexpr size_t parameters = NP; ///< Number of parameters
    using option_kind = kind::ParameterWalk; ///< Design option kind
    Walk walk{};                             ///< The walk of each parameter, a density in (units of the parameter)²/s (default 0)
};

/** @brief ParameterWalk{.walk = q}: one parameter, the scalar from the number. */
template<detail::FieldNumber W>
ParameterWalk(W) -> ParameterWalk<1, detail::field_scalar_t<W>>;
/** @brief ParameterWalk{.walk = {q1, q2}}: NP and the scalar from the braces. */
template<size_t NP, typename T>
ParameterWalk(T (&&)[NP]) -> ParameterWalk<NP, T>;
/** @brief ParameterWalk{.walk = diag(q1, q2)}: NP and the scalar from the matrix. */
template<size_t NP, typename T>
ParameterWalk(Matrix<NP, NP, T>) -> ParameterWalk<NP, T, Matrix<NP, NP, T>>;

} // namespace design

namespace detail {

/** @brief What the model function @p F gives on NP parameters in the scalar @p T. */
template<typename F, size_t NP, typename T>
using parameter_model_t = damp::remove_cvref_t<decltype(damp::declval<const F&>()(damp::declval<const ColVec<NP, T>&>()))>;

/** @brief Whether @p F is a model function on NP parameters in the scalar @p T: it takes them as a ColVec and returns a StateSpace in that scalar. */
template<typename F, size_t NP, typename T>
inline constexpr bool models_parameters = [] {
    if constexpr (requires { typename parameter_model_t<F, NP, T>; }) {
        if constexpr (StateSpaceModel<parameter_model_t<F, NP, T>>) {
            return damp::is_same_v<typename parameter_model_t<F, NP, T>::scalar, T>;
        } else {
            return false;
        }
    } else {
        return false;
    }
}();

/** @brief The compile-time check of a model function (models_parameters). @return It is one */
template<typename F, size_t NP, typename T>
consteval bool check_parameter_model() {
    constexpr bool kModels = models_parameters<F, NP, T>;
    static_assert(
        kModels,
        "A parameter estimator's model function takes the parameters, a ColVec<NP, T>, and returns a StateSpace in the same scalar T. A Law in float calls it with "
        "floats: take a const auto&, and return a StateSpace<NX, NU, NY, T>, T being the parameters' value_type."
    );
    return kModels;
}

/** @brief The user's own function in a parameter estimator's model function @p F: F itself, or the one that a design put a disturbance model's states on (plant_function). */
template<typename F>
struct PlantFunction {
    using type = F; ///< The function
};
/** @brief The function under a disturbance model's states. */
template<typename F>
    requires requires { typename F::plant_function; }
struct PlantFunction<F> {
    using type = F::plant_function; ///< The function
};
/** @brief The function from the parameters to the plant alone in the model function @p F (PlantFunction). */
template<typename F>
using plant_function_t = PlantFunction<F>::type;

/** @brief The limits of a parameter estimator as it holds them, unbounded by default: the box θ is clamped into, and the box of its ND disturbances. */
template<size_t NP, size_t ND, typename T = double>
struct ParameterEstimatorLimits {
    Bounds<NP, T> parameters{};  ///< On the parameters (from ParameterLimits)
    Bounds<ND, T> disturbance{}; ///< On the disturbance estimate d̂, in d's units (from DisturbanceLimits)

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return parameters.valid() && disturbance.valid(); }

    /** @brief Returns the limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr ParameterEstimatorLimits<NP, ND, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief The model of a parameter estimator's filter, ẋ = A(θ)x + B(θ)u and θ̇ = 0 on z = [x; θ], and its
 *        Jacobian: A(θ) and B(θ) as the model function gives them, and ∂ẋ/∂θ by central differences.
 *
 * With a disturbance model, F is the function that the design put d's states on, after the plant's
 * (design::detail::DisturbedModel): x is then [x; d] here.
 *
 * The covariance of θ decays at `leak`, which the estimate does not: with a walk q, @f$\dot P = q - 2\,\ell P@f$ stops
 * at the prior where @f$\ell = q/(2 P_0)@f$. Without it a θ that nothing excites would wind its covariance up for as
 * long as the loop runs, and the first motion after that would throw the estimate.
 *
 * @see "Modified least squares algorithm incorporating exponential resetting and forgetting" (Salgado, Goodwin &
 *      Middleton, 1988), International Journal of Control 47(2): a covariance held under a bound between excitations
 */
template<typename F, size_t NP, typename T>
struct ParameterModel {
    using Plant = parameter_model_t<F, NP, T>;  ///< The model function's model at one θ
    static constexpr size_t NX = Plant::states; ///< Its states: the plant's, then the disturbances'
    static constexpr size_t NU = Plant::inputs; ///< Its inputs
    static constexpr size_t NZ = NX + NP;       ///< The filter's states

    ColVec<NP, T> size{}; ///< The size of each parameter, which its step is scaled to
    ColVec<NP, T> leak{}; ///< [1/s] What holds each one's variance under its prior

    /** @brief The parameters θ of z = [x; θ]. */
    static constexpr ColVec<NP, T> parameters(const ColVec<NZ, T>& z) { return ColVec<NP, T>(mat::tail<NP>(z)); }

    /**
     * @brief Returns ∂g/∂θ at @p theta, of the @p NR values that @p g reads from a plant: 2·NP plants.
     *
     * The step is ∛ε·|θᵢ|, so that it suits a parameter of any size and never crosses 0 from a θ that is not small.
     * On a θᵢ under a hundredth of the parameter's size, it is ∛ε of that.
     */
    template<size_t NR, typename G>
    static constexpr Matrix<NR, NP, T> by_parameters(const ColVec<NP, T>& theta, const ColVec<NP, T>& size, const G& g) {
        Matrix<NR, NP, T> J{};
        for (size_t i = 0; i < NP; ++i) {
            const T       h = default_jacobian_step<T>() * damp::max(damp::abs(theta[i]), static_cast<T>(0.01) * size[i]);
            ColVec<NP, T> plus = theta;
            ColVec<NP, T> minus = theta;
            plus[i] += h;
            minus[i] -= h;
            const ColVec<NR, T> slope = (g(F{}(plus)) - g(F{}(minus))) * (T{1} / (plus[i] - minus[i]));
            for (size_t r = 0; r < NR; ++r) {
                J(r, i) = slope[r];
            }
        }
        return J;
    }

    /** @brief ż at (z, u). */
    constexpr ColVec<NZ, T> operator()(const ColVec<NZ, T>& z, const ColVec<NU, T>& u) const {
        const Plant   plant = F{}(parameters(z));
        ColVec<NZ, T> dz{};
        mat::block<NX, 1>(dz, 0, 0) = (plant.A * leading<NX>(z)) + (plant.B * u);
        return dz;
    }

    /** @brief ∂ż/∂z and ∂ż/∂u at (z, u). */
    [[nodiscard]] constexpr DynamicsJacobian<NZ, NU, T> jacobian(const ColVec<NZ, T>& z, const ColVec<NU, T>& u) const {
        const ColVec<NP, T>         theta = parameters(z);
        const ColVec<NX, T>         x = leading<NX>(z);
        const Plant                 plant = F{}(theta);
        DynamicsJacobian<NZ, NU, T> J{};
        mat::block<NX, NX>(J.A, 0, 0) = plant.A;
        mat::block<NX, NU>(J.B, 0, 0) = plant.B;
        mat::block<NX, NP>(J.A, 0, NX) = by_parameters<NX>(theta, size, [&](const Plant& p) { return ColVec<NX, T>((p.A * x) + (p.B * u)); });
        for (size_t i = 0; i < NP; ++i) {
            J.A(NX + i, NX + i) = -leak[i];
        }
        return J;
    }
};

/** @brief The reading of a parameter estimator's filter, y = C(θ)x + D(θ)u on z = [x; θ], and its Jacobian. */
template<typename F, size_t NP, typename T>
struct ParameterReading {
    using Model = ParameterModel<F, NP, T>;      ///< The filter's model
    using Plant = Model::Plant;                  ///< The model function's model at one θ
    static constexpr size_t NX = Model::NX;      ///< Its states
    static constexpr size_t NU = Model::NU;      ///< Its inputs
    static constexpr size_t NY = Plant::outputs; ///< Its outputs
    static constexpr size_t NZ = Model::NZ;      ///< The filter's states

    ColVec<NP, T> size{}; ///< The size of each parameter, as the model's

    /** @brief ŷ at (z, u). */
    constexpr ColVec<NY, T> operator()(const ColVec<NZ, T>& z, const ColVec<NU, T>& u) const {
        const Plant plant = F{}(Model::parameters(z));
        return ColVec<NY, T>((plant.C * leading<NX>(z)) + (plant.D * u));
    }

    /** @brief ∂y/∂z and ∂y/∂u at (z, u). */
    [[nodiscard]] constexpr MeasurementJacobian<NZ, NU, NY, T> jacobian(const ColVec<NZ, T>& z, const ColVec<NU, T>& u) const {
        const ColVec<NP, T>                theta = Model::parameters(z);
        const ColVec<NX, T>                x = leading<NX>(z);
        const Plant                        plant = F{}(theta);
        MeasurementJacobian<NZ, NU, NY, T> J{};
        mat::block<NY, NX>(J.C, 0, 0) = plant.C;
        mat::block<NY, NP>(J.C, 0, NX) = Model::template by_parameters<NY>(theta, size, [&](const Plant& p) { return ColVec<NY, T>((p.C * x) + (p.D * u)); });
        J.D = plant.D;
        return J;
    }
};

} // namespace detail

namespace design {

namespace detail {

using ::damp::detail::check_parameter_model;
using ::damp::detail::models_parameters;
using ::damp::detail::parameter_model_t;
using ::damp::detail::ParameterEstimatorLimits;
using ::damp::detail::plant_function_t;

/** @brief The options design::parameter_estimator takes: how θ drifts, a disturbance model, the boxes that both stay in, and where the estimate starts. */
using parameter_estimator_options = option_set<
    kind::ParameterWalk, kind::ParameterLimits, kind::Disturbance, needs<kind::DisturbanceLimits, kind::Disturbance>, kind::InitialEstimate, kind::InitialCovariance>;

/** @brief The kinds design::parameter_estimator's noise takes: a KalmanNoise, by its type. */
using parameter_estimator_spec = spec_set<kind::KalmanNoise>;

/**
 * @brief The model function of a parameter estimator with the disturbance model @p Spec: the plant that @p F makes of the
 *        parameters, with the disturbances d as states after its own.
 *
 * Its channels are Spec's on the plant at θ (model_channels), so an InputDisturbance's B_d is B(θ), and moves with the
 * parameters. It holds nothing, as F does: Spec's walk goes in the design's process noise.
 */
template<typename F, typename Spec>
struct DisturbedModel {
    using plant_function = F; ///< The function from the parameters to the plant alone

    /** @brief Returns [A(θ), B_d(θ); 0, 0], [B(θ); 0], [C(θ), C_d(θ)], and D(θ). */
    template<size_t NP, typename T>
    constexpr auto operator()(const ColVec<NP, T>& theta) const {
        const auto plant = F{}(theta);
        using Sys = damp::remove_cvref_t<decltype(plant)>;
        const sampled_model_t<Sys, NoDelay> model{.law = without_noise(plant)};
        const auto                          channels = model_channels<Domain::plant>(Spec{}, plant, model, T{0}, NoDelay{});
        return disturbance_augment<0>(model.law, channels.Bd, channels.Cd, Matrix<Sys::outputs, 0, T>{});
    }
};

/**
 * @brief Whether a parameter estimator takes the disturbance model @p Spec (or Absent): one whose channel is the model
 *        function's own at each θ, as DisturbedModel reads it. A CustomDisturbance's is a value that the parameters do
 *        not move.
 */
template<typename Spec>
inline constexpr bool channel_of_model = !DisturbanceModel<Spec> || instance_of<Spec, InputDisturbance> || instance_of<Spec, OutputDisturbance> || instance_of<Spec, PlantDisturbance>;

/** @brief The compile-time check of the disturbance model among @p Opts on the plant @p Sys of a parameter estimator. @return It takes it, or there is none */
template<StateSpaceModel Sys, typename... Opts>
consteval bool check_parameter_disturbance() {
    using Spec = option_t<kind::Disturbance, Absent, Opts...>;
    constexpr bool kChannel = channel_of_model<Spec>;
    static_assert(
        kChannel,
        "design::parameter_estimator reads where a disturbance enters from your model function, at each value of the parameters: InputDisturbance{.walk = q} for a load that adds to "
        "u, OutputDisturbance for an offset on each reading, and in place of a CustomDisturbance a PlantDisturbance, with the function's model naming the channel as its G and H."
    );
    if constexpr (kChannel) {
        if constexpr (check_disturbance<Sys, Walk::read, Opts...>()) {
            return check_disturbance_count<disturbance_states<Spec, Sys::inputs, Sys::outputs, Sys::process_noises>, Sys::outputs>();
        } else {
            return false;
        }
    } else {
        return false;
    }
}

} // namespace detail

/**
 * @brief Holds a parameter estimator's design: its model function, and its filter's noise and start on [x; θ].
 *
 * @tparam T  The design's scalar
 * @tparam NP The parameters
 * @tparam F  The model function's type, a function object that holds nothing: yours, with a disturbance model's states put
 *            on it where the design has one
 */
template<typename T, size_t NP, typename F>
struct [[nodiscard]] ParameterEstimatorResult {
    static_assert(detail::check_parameter_model<F, NP, T>());

    using Plant = detail::parameter_model_t<detail::plant_function_t<F>, NP, T>;   ///< The plant at one θ
    static constexpr size_t NX = Plant::states;                                    ///< The plant's states
    static constexpr size_t NU = Plant::inputs;                                    ///< Its inputs
    static constexpr size_t NY = Plant::outputs;                                   ///< Its outputs
    static constexpr size_t ND = detail::parameter_model_t<F, NP, T>::states - NX; ///< The disturbances estimated with them, 0 without a disturbance model
    static constexpr size_t NZ = NX + ND + NP;                                     ///< The filter's states: the plant's, the disturbances, then the parameters

    using Limits = detail::ParameterEstimatorLimits<NP, ND, T>; ///< The boxes on θ and on d

    ColVec<NZ, T>     x0{};                                    ///< The estimate it starts from: the plant's state, the disturbances, then the nominal parameters inside their limits
    Matrix<NZ, NZ, T> P0{};                                    ///< The covariance of its error
    Matrix<NZ, NZ, T> Q{};                                     ///< The process noise, a density: the plant's, the disturbances' walk, then the parameters'
    Matrix<NY, NY, T> R{};                                     ///< Each reading's covariance
    ColVec<NP, T>     size{};                                  ///< The size of each parameter, which the steps of the differences and confidence() are scaled to
    ColVec<NP, T>     leak{};                                  ///< [1/s] What holds each parameter's variance under its prior
    Limits            limits{};                                ///< The boxes on θ (from ParameterLimits) and on d̂ (from DisturbanceLimits), unbounded if omitted
    T                 Ts{};                                    ///< [s] The period between ticks
    bool              success{false};                          ///< status == DesignStatus::ok
    DesignStatus      status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the plant at the parameters @p theta, in any scalar the function takes: your model function's, without a disturbance model's states. */
    template<typename U>
    [[nodiscard]] static constexpr auto model(const ColVec<NP, U>& theta) {
        return detail::plant_function_t<F>{}(theta);
    }

    /** @brief Returns the same design in another scalar; refused with bad_weights where a covariance does not factor in it. */
    template<typename U>
    constexpr ParameterEstimatorResult<damp::remove_const_t<U>, NP, F> as() const {
        static_assert(detail::member_count<ParameterEstimatorResult> == 10, "ParameterEstimatorResult: a member added here needs a line in as<U>()");
        using out_t = damp::remove_const_t<U>;
        ParameterEstimatorResult<out_t, NP, F> out{
            .x0 = damp::as<out_t>(x0),
            .P0 = damp::as<out_t>(P0),
            .Q = damp::as<out_t>(Q),
            .R = damp::as<out_t>(R),
            .size = damp::as<out_t>(size),
            .leak = damp::as<out_t>(leak),
            .limits = damp::as<out_t>(limits),
            .Ts = static_cast<out_t>(Ts),
        };
        const bool runs = !success || (detail::factorable_covariance(out.P0) && detail::factorable_covariance(out.Q) && detail::factorable_covariance(out.R));
        return detail::set_status(out, runs ? status : DesignStatus::bad_weights);
    }
};

namespace detail {

/** @brief The walk of the ParameterWalk among @p opts on NP parameters, in T: 0 without one. */
template<size_t NP, typename T, typename... Opts>
constexpr Matrix<NP, NP, T> parameter_walk_of(const Opts&... opts) {
    using Given = option_t<kind::ParameterWalk, ParameterWalk<NP, T>, Opts...>;
    static_assert(Given::parameters == NP, "ParameterWalk gives each parameter its walk: one entry per parameter, .walk = {q1, q2} or diag(q1, q2) for two, a bare number for one alone.");
    Matrix<NP, NP, T> out{};
    if constexpr (Given::parameters == NP) {
        const auto given = option<kind::ParameterWalk>(ParameterWalk<NP, T>{}, opts...);
        if constexpr (MatrixLike<damp::remove_cvref_t<decltype(given.walk)>>) {
            out = damp::as<T>(given.walk);
        } else {
            for (size_t i = 0; i < NP; ++i) {
                out(i, i) = static_cast<T>(given.walk[i]);
            }
        }
    }
    return out;
}

/** @brief Whether the start among @p Opts fits an estimator of NX states, ND disturbances, and NP parameters: an InitialEstimate of x or of [x; d], and an InitialCovariance on [x; d; θ]. */
template<size_t NX, size_t ND, size_t NP, typename... Opts>
inline constexpr bool parameter_start_fits = [] {
    constexpr size_t given = option_t<kind::InitialEstimate, InitialEstimate<NX>, Opts...>::parameters;
    return (given == NX || given == NX + ND) && option_t<kind::InitialCovariance, InitialCovariance<NX + ND + NP>, Opts...>::states == NX + ND + NP;
}();

/** @brief Whether an RK4 step of @p Ts follows every mode of @p A: |λ|·Ts at most 2.5, inside the step's region of stability. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool rk4_follows(const Matrix<N, N, T>& A, T Ts) {
    const auto poles = mat::compute_eigenvalues(A);
    if (!poles.success) {
        return false;
    }
    const T most = static_cast<T>(2.5) / Ts;
    for (size_t i = 0; i < N; ++i) {
        const T re = poles.values[i].real();
        const T im = poles.values[i].imag();
        if ((re * re) + (im * im) > most * most) {
            return false;
        }
    }
    return true;
}

/** @brief design::parameter_estimator, its arguments checked. */
template<typename F, size_t NP, typename T, typename Noise, typename... Opts>
constexpr ParameterEstimatorResult<T, NP, F> parameter_estimator_design(const ColVec<NP, T>& nominal, T Ts, const Noise& noise, const Opts&... opts) {
    using Result = ParameterEstimatorResult<T, NP, F>;
    using Plant = Result::Plant;
    constexpr size_t NX = Result::NX;
    constexpr size_t ND = Result::ND;
    constexpr size_t NZ = Result::NZ;
    constexpr size_t NXD = NX + ND;                                                                  // where the parameters start
    constexpr size_t NS = option_t<kind::InitialEstimate, InitialEstimate<NX>, Opts...>::parameters; // x̂₀ alone, or with d̂₀

    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    const typename Result::Limits limits{
        .parameters = parameter_box_of<NP, T>(opts...),
        .disturbance = disturbance_limits_of<ND, T>(option<kind::DisturbanceLimits>(Unset{}, opts...)),
    };
    const ColVec<NS, T> start = initial_estimate_of<NS, T>(opts...);
    if (!entries_finite(nominal) || !limits.valid() || !entries_finite(start)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }

    // the start: the plant's state, d, then the nominal parameters, and by default half of each one's size as its 1σ
    Result              out{.limits = limits, .Ts = Ts};
    const ColVec<NP, T> theta = limits.parameters.saturate(nominal);
    mat::block<NS, 1>(out.x0, 0, 0) = start;
    if constexpr (ND > 0) {
        mat::block<ND, 1>(out.x0, NX, 0) = limits.disturbance.saturate(ColVec<ND, T>(mat::block<ND, 1>(out.x0, NX, 0)));
    }
    out.P0 = Matrix<NZ, NZ, T>::identity();
    for (size_t i = 0; i < NP; ++i) {
        const T sigma = T{0.5} * theta[i];
        out.x0[NXD + i] = theta[i];
        out.P0(NXD + i, NXD + i) = sigma * sigma;
    }
    if constexpr (option_count<kind::InitialCovariance, Opts...> > 0) {
        out.P0 = damp::as<T>(the<kind::InitialCovariance>(opts...).P0);
    }
    if (!factorable_covariance(out.P0)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }

    // the model at the start, and the noise on ẋ through its G
    const Plant plant = Result::model(theta);
    if (!plant.is_continuous() || !finite_model(plant)) {
        return refused<Result>(plant.is_continuous() ? DesignStatus::non_finite_model : DesignStatus::invalid_sample_time);
    }
    if (!rk4_follows(plant.A, Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    const auto model = noise_model(plant);
    const auto given = damp::as<T>(noise);
    const auto walk = parameter_walk_of<NP, T>(opts...);
    mat::block<NX, NX>(out.Q, 0, 0) = quadratic_form(model.G, given.Q);
    mat::block<NP, NP>(out.Q, NXD, NXD) = walk;
    out.R = quadratic_form(model.H, given.R);
    if constexpr (ND > 0) { // d's walk, and whether the readings tell d from x, as design::kalman asks
        const auto drift = the<kind::Disturbance>(opts...).walk;
        if (!mat::all_of(drift, [](T v) { return damp::isfinite(v); }) || !mat::cholesky(drift)) {
            return refused<Result>(DesignStatus::bad_weights);
        }
        mat::block<ND, ND>(out.Q, NX, NX) = drift;
        const auto     disturbed = F{}(theta);
        constexpr auto NY = Result::NY;
        if (!augment_detectable<NX, NY, ND, T>(plant.A, plant.C, mat::block<NX, ND>(disturbed.A, 0, NX), mat::block<NY, ND>(disturbed.C, 0, NX), T{0})) {
            return refused<Result>(DesignStatus::not_detectable);
        }
    }
    if (!factorable_covariance(given.Q) || !factorable_covariance(given.R) || !factorable_covariance(out.Q) || !factorable_covariance(out.R)) {
        return refused<Result>(DesignStatus::bad_weights);
    }

    // each parameter's size, and the leak that holds its variance at its prior, or at its size where it starts as known
    for (size_t i = 0; i < NP; ++i) {
        const T prior = out.P0(NXD + i, NXD + i);
        out.size[i] = damp::max(damp::abs(theta[i]), damp::sqrt(prior));
        if (!damp::finite_positive(out.size[i] * out.size[i])) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
        out.leak[i] = walk(i, i) / (T{2} * ((prior > T{0}) ? prior : (out.size[i] * out.size[i])));
    }
    return set_status(out, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Designs an estimator of a plant's physical parameters, such as a mass and a friction, that runs beside its
 *        loop on the inputs and the readings.
 *
 * Estimates a plant's masses, frictions, and other physical parameters while its loop runs, and the plant's state with
 * them. You give the function that makes the plant's model from the parameters, the one that a
 * `design::adaptive` law makes its design on, so that the estimator and the law cannot disagree about what a
 * parameter means. You write no Jacobian. It takes any number of states, inputs, outputs, and parameters.
 *
 * @code
 * constexpr double kTs = 0.01; // [s]
 * // p = [mass, friction], the force to the position, in the scalar of p
 * constexpr auto cart = [](const auto& p) {
 *     using T = damp::remove_cvref_t<decltype(p)>::value_type;
 *     return StateSpace<2, 1, 1, T>{.A = {{T{0}, T{1}}, {T{0}, -p[1] / p[0]}}, .B = {{T{0}}, {T{1} / p[0]}}, .C = {{T{1}, T{0}}}};
 * };
 * constexpr ColVec kNominal{1.0, 0.5}; // [kg, N·s/m]
 *
 * static constexpr auto kLoop = design::adaptive(kNominal, [](const auto& p) { return my_design(cart(p)); });
 * static constexpr auto kFit = design::parameter_estimator(cart, kNominal, kTs, design::KalmanNoise{.Q = diag(0.0, 1e-3), .R = 1e-8},
 *                                                          design::ParameterWalk{.walk = {1e-2, 1e-3}},
 *                                                          design::ParameterLimits{.lower = {0.2, 0.0}, .upper = {10.0, 5.0}});
 * static constinit Law<kLoop, float> law;
 * static constinit Law<kFit, float>  fit;
 * // settled for 0.2 s, 10 % off the parameters that the law is designed on, and known to 12 %
 * constexpr AdaptationGateSpec kWhen{.size = {1.0, 1.0}, .min_confidence = 0.4, .settled_count = 20, .worthwhile_share = 0.1};
 * static constinit AdaptationGate<2, float> gate{kWhen, kNominal};
 *
 * float tick(float r, float y) {
 *     fit.update(y);
 *     if (gate.evaluate(fit.valid(), fit.confidence(), fit.parameters()).allow_update) {
 *         if (!law.set_plant(gate.accepted_parameters())) { } // refused: the last design runs on
 *     }
 *     const float u = law.step(r, y);
 *     fit.predict(u);
 *     return u;
 * }
 * @endcode
 *
 * The plant has to move for its parameters to show. A mass shows where the force changes, and a friction where the
 * speed does. At rest nothing shows them. The estimate can then drift inside its limits, above all where the command
 * feeds the readings' noise back and `.Q` is larger than the noise that is there, while its covariance grows with the
 * walk and `confidence()` falls. An AdaptationGate keeps such an estimate out of the law by its `.min_confidence`. After a
 * rest, or after a step of a parameter, the estimate takes a moment to arrive while `confidence()` already rises, so give
 * the gate a `.settled_count` too. Two parameters that enter the model only as a ratio, such as a motor's constant and its
 * inertia, are never told apart: estimate the ratio.
 *
 * What the model leaves out goes into the parameters: a slope or a dry friction reads as mass, and no less confidently
 * than the right mass would. An `InputDisturbance{.walk = q}` estimates such a load beside them, a force d that adds to
 * u, and `disturbance_estimate()` reads it. The law keeps the plain model, as its integrator takes the load up.
 * `examples/control/adaptive_cart/` does it on a cart whose mass triples.
 *
 * The model is linear in x at each θ. For one that is not, write an ExtendedKalmanFilter on your own [x; θ], as
 * `examples/estimation/joint_inertia/` does.
 *
 * @param model   The function from the parameters to the plant: it takes a `ColVec<NP, T>` and returns a continuous
 *                StateSpace in the same T. It is a lambda without a capture, or another function object that holds
 *                nothing.
 * @param nominal The parameters that it starts from, in the units that the function takes, NP entries. Their sizes
 *                also scale the default covariance, the steps of the differences, and `confidence()`.
 * @param Ts      The period between ticks [s].
 * @param noise   The plant's noise, a KalmanNoise as `design::kalman` takes one: `.Q` a density on ẋ, or on the inputs
 *                of the model's G at the nominal parameters, and `.R` each reading's variance.
 * @param opts    Trailing options, in any order, at most one of each kind.
 * @return The design (@ref ParameterEstimatorResult), whose `model(p)` is the plant at the parameters p.
 *
 * @par Options
 * - `ParameterWalk`: how fast each parameter drifts. Left out, they are taken as constant: the estimator identifies
 *   them once, and then follows a change ever more slowly.
 * - `ParameterLimits`: the box that θ is clamped into after each reading taken, and at the start. Keep a parameter that
 *   the model divides by above 0, such as a mass.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`: the filter estimates [x; d; θ], with the disturbances d
 *   between the plant's state and the parameters. Where d enters comes from your function at each θ, so an
 *   InputDisturbance is a force on whatever mass the estimate has. The `walk`, a density in (units of d)²/s, says how
 *   fast d may move. Keep it as small as the load allows: at a steady speed a load and a viscous friction look alike, and
 *   a d that may move fast takes the friction's share. The readings must detect d, so ND ≤ NY, else it does not compile.
 * - `CustomDisturbance`: does not compile here, as its B_d would not move with the parameters. Name the channel as the
 *   model's G and H in your function, and give a PlantDisturbance.
 * - `DisturbanceLimits`: the box that d̂ is clamped into after each reading taken, and at the start.
 * - `InitialEstimate`: the plant's state that the estimate starts from, NX entries, or NX + ND with d̂₀ last (left out,
 *   0). The parameters start from `nominal`.
 * - `InitialCovariance`: the covariance of the start's error on [x; d; θ], NX + ND + NP rows, or NX + NP without a
 *   disturbance model. Left out, it is 1 on each state and on each disturbance, and a 1σ of half of its nominal value on
 *   each parameter. A nominal of 0 has no size, so it needs one.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive, the function returns a discrete model, or a pole at the
 *   nominal parameters is faster than 2.5/Ts, which the filter's RK4 step does not follow.
 * - `invalid_parameter`: a nominal parameter is not finite, or is 0 without an `InitialCovariance` that gives its 1σ, a
 *   `ParameterLimits` or a `DisturbanceLimits` is not a box, an `InitialEstimate` entry is not finite, or an
 *   `InitialCovariance` is not positive semidefinite and finite.
 * - `non_finite_model`: the model at the nominal parameters has an entry that is not finite.
 * - `bad_weights`: `.Q`, `.R`, or the parameters' walk is not positive semidefinite and finite, or a disturbance model's
 *   `walk` is not positive definite.
 * - `not_detectable`: the readings do not tell the disturbance from the plant's state at the nominal parameters, such as an
 *   OutputDisturbance on a position that integrates.
 *
 * @par Algorithm
 * An ExtendedKalmanFilter runs on @f$z = [x; \theta]@f$ with
 * @f[
 *   \dot x = A(\theta) x + B(\theta) u, \qquad \dot \theta = w_\theta, \qquad y = C(\theta) x + D(\theta) u .
 * @f]
 * Its Jacobian takes A(θ) and C(θ) from your function, and the derivatives by θ from central differences with a step
 * of ∛ε of each parameter, about 0.5 % in float. A parameter of any size is then differenced as well as one near 1.
 *
 * With a disturbance model x is [x; d] there, with @f$\dot d = w_d@f$, and d enters through @f$B_d(\theta)@f$ and
 * @f$C_d(\theta)@f$: B and D of your function's model for an InputDisturbance.
 *
 * With a walk q, the variance of a parameter that nothing excites grows toward its prior and stops there,
 * @f$\dot P = q\,(1 - P/P_0)@f$, as RLS caps its covariance. A walk alone would grow it for as long as the plant
 * rests, and the first motion would then throw the estimate.
 *
 * @see "Optimal State Estimation" (Simon, 2006), §13.4 (parameter estimation)
 * @see "Asymptotic behavior of the extended Kalman filter as a parameter estimator for linear systems" (Ljung, 1979),
 *      IEEE Transactions on Automatic Control 24(1)
 * @note Compare with MATLAB®'s Extended Kalman Filter block with the parameters among its states, whose model and
 *       Jacobian you write. Its Recursive Polynomial Model Estimator fits a black-box model instead, whose
 *       coefficients are no physical parameters.
 */
template<typename F, size_t NP, typename T, typename Noise = detail::Unspelled, typename... Opts>
    requires damp::floating_point<T>
constexpr auto parameter_estimator(const F& model, const ColVec<NP, T>& nominal, damp::type_identity_t<T> Ts, const Noise& noise = Noise{}, const Opts&... opts) {
    static_cast<void>(model); // it holds nothing: its type is the function
    constexpr bool kEmpty = detail::design_function_holds_nothing<F>;
    static_assert(
        kEmpty,
        "design::parameter_estimator(model, nominal, Ts, noise) takes a model function that holds nothing, a lambda without a capture: what it needs is a constexpr it "
        "names. Wrap a function by its name, [](const auto& p) { return my_model(p); }."
    );
    if constexpr (kEmpty) {
        if constexpr (detail::check_parameter_model<F, NP, T>()) {
            using Plant = detail::parameter_model_t<F, NP, T>;
            using Spec = detail::option_t<kind::Disturbance, detail::Absent, Opts...>;
            detail::parameter_estimator_options::check<Opts...>();
            if constexpr (detail::check_parameter_disturbance<Plant, Opts...>()) {
                using Function = damp::conditional_t<DisturbanceModel<Spec>, detail::DisturbedModel<F, Spec>, F>;
                using Result = ParameterEstimatorResult<T, NP, Function>;
                constexpr bool kStart = detail::parameter_start_fits<Result::NX, Result::ND, NP, Opts...>;
                static_assert(
                    kStart,
                    "A parameter estimator's InitialEstimate is the plant's state, one entry per state, then optionally one per disturbance, as the parameters start from the nominal "
                    "ones, and its InitialCovariance's .P0 is on [x; d; theta], a row and a column per state, then per disturbance where it has a model of one, and then per parameter."
                );
                if constexpr (detail::parameter_estimator_spec::check<Noise>() && kStart) {
                    if constexpr (detail::check_noise_size<Plant, Noise>()) {
                        return detail::parameter_estimator_design<Function>(nominal, Ts, noise, opts...);
                    } else {
                        return Result{};
                    }
                } else {
                    return Result{};
                }
            } else {
                return ParameterEstimatorResult<T, NP, F>{};
            }
        } else {
            return false; // the message says why: nothing further
        }
    } else {
        return false;
    }
}

} // namespace design

/**
 * @brief Runs the estimator of `design::parameter_estimator`: a plant's physical parameters, and its state, from the
 *        input applied and the readings.
 *
 * Each tick, `update(y)` takes the reading, and `predict(u)` the input that the plant holds until the next one, or
 * `step(y, u)` does both, as the Kalman filters order them. `parameters()` is the estimate, for a `design::adaptive` law's
 * `set_plant(plant)` once an AdaptationGate allows it.
 *
 * @code
 * static constexpr auto kFit = design::parameter_estimator(cart, kNominal, kTs, design::KalmanNoise{.Q = diag(0.0, 1e-3), .R = 1e-8});
 * static constinit Law<kFit, float> fit; // or PlantParameterEstimator fit{kFit.as<float>()};
 *
 * void tick(float y, float u) {
 *     fit.update(y);   // the reading
 *     fit.predict(u);  // the force held to the next one
 *     if (fit.confidence() > 0.9F) { … fit.parameters() … }
 * }
 * @endcode
 *
 * A design with a disturbance model estimates the load beside them, `disturbance_estimate()`.
 *
 * A reading that is not finite is refused (`last_status()`), and the parameters stay while the state moves on with
 * the next `predict`. `valid()` is false on a failed design, and after a prediction that is not finite, until a `reset()`.
 *
 * It has no `set_gains`, as the other filters that are built on a noise have none: assign another estimator to change
 * its noise or its walk.
 *
 * @par Cost
 * Each tick calls your model function 7 + 4·NP times: 5 + 2·NP times in `predict` and 2 + 2·NP in `update`. The rest
 * is the ExtendedKalmanFilter's work on NX + NP states, and one more per disturbance. `Law<kFit, T>` holds its numbers in
 * RAM, as the filter does, and so do its `::Tunable` and `::Dense`. A `Law` holds a box, and has a clamp, only for a
 * ParameterLimits or a DisturbanceLimits that its design has.
 *
 * @tparam T     Scalar type, float or double
 * @tparam NP    The parameters
 * @tparam F     The model function's type, with a disturbance model's states put on it where the design has one
 * @tparam Parts Whether it holds a box on the parameters, and one on the disturbances
 *
 * @see design::parameter_estimator
 */
template<typename T, size_t NP, typename F, detail::EstimateParts Parts = detail::EstimateParts::box | detail::EstimateParts::disturbance_box>
class PlantParameterEstimator {
    // ---- preamble -----------------------------------------------------------------------

    static_assert(detail::check_parameter_model<F, NP, T>());

    using Model = detail::ParameterModel<F, NP, T>;     ///< The filter's model on [x; θ]
    using Reading = detail::ParameterReading<F, NP, T>; ///< Its reading
    using Filter = ExtendedKalmanFilter<Model, T>;      ///< The filter

public:
    static constexpr size_t NX = detail::parameter_model_t<detail::plant_function_t<F>, NP, T>::states; ///< The plant's states
    static constexpr size_t NU = Reading::NU;                                                           ///< Its inputs
    static constexpr size_t NY = Reading::NY;                                                           ///< Its outputs
    static constexpr size_t ND = Reading::NX - NX;                                                      ///< The disturbances, 0 without a disturbance model
    static constexpr size_t NZ = Reading::NZ;                                                           ///< The estimate's entries: the plant's states, the disturbances, then the parameters

private:
    static constexpr size_t NXD = NX + ND; ///< Where the parameters start

    using Limits = detail::ParameterEstimatorLimits<NP, ND, T>;                                                    ///< The limits
    static constexpr bool kBox = has(Parts, detail::EstimateParts::box);                                           ///< A box on θ is held
    static constexpr bool kDisturbanceBox = ND > 0 && has(Parts, detail::EstimateParts::disturbance_box);          ///< A box on d̂ is held
    using DisturbanceBox = detail::maybe<kDisturbanceBox, Bounds<ND, T>, detail::EstimateSlot::disturbance_limit>; ///< The box on d̂, where one is held

    // ---- members ------------------------------------------------------------------------

    Filter            ekf_{}; ///< The filter on [x; θ], or [x; d; θ]
    Matrix<NY, NY, T> R_{};   ///< Each reading's covariance

    [[no_unique_address]] detail::estimate_box_t<NP, T, Parts> limits_{};       ///< The box on θ, where one is held
    [[no_unique_address]] DisturbanceBox                       disturbances_{}; ///< The box on d̂, where one is held

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an estimator with no design to run: not valid() until it is assigned one. */
    constexpr PlantParameterEstimator() = default;

    /** @brief Constructs the estimator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr PlantParameterEstimator(const design::ParameterEstimatorResult<U, NP, F>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : PlantParameterEstimator(damp::as<T>(result)) {}

    /** @brief Constructs the estimator from its design: a failed one does not compile when constant-evaluated, and at run time leaves it not valid(). */
    constexpr PlantParameterEstimator(const design::ParameterEstimatorResult<T, NP, F>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : ekf_(filter_of(result)), R_(result.R) {
        static_cast<void>(take_limits(result.limits)); // a design's boxes are ones
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Moves the estimate over one period with the input @p u, which the plant holds to the next reading.
     *
     * The parameters stay, and their covariance grows by their walk. A u that is not finite leaves the estimator not
     * valid() until a `reset()`, as the ExtendedKalmanFilter's.
     */
    constexpr void predict(const ColVec<NU, T>& u) { ekf_.predict(u); }

    /**
     * @brief Corrects the state and the parameters with a reading, and clamps the parameters into their limits.
     *
     * A refused reading changes nothing, and `last_status()` says so.
     *
     * @param y The reading, one entry per output: C·x + D·u at the input of the last `predict`.
     */
    constexpr void update(const ColVec<NY, T>& y) {
        ekf_.update(reading(), y, R_);
        hold_limits();
    }

    /** @brief Corrects the estimate with a reading unless its NIS passes the gate's threshold: `last_status()` is then `rejected`, and nothing changes. */
    constexpr void update(const ColVec<NY, T>& y, const design::InnovationGate<T>& gate) {
        ekf_.update(reading(), y, R_, gate);
        hold_limits();
    }

    /**
     * @brief Runs one tick: `predict(u)` with the input applied over the period before the reading, then `update(y)`.
     * @return The parameters, as `parameters()` gives them.
     */
    constexpr ColVec<NP, T> step(const ColVec<NY, T>& y, const ColVec<NU, T>& u) {
        predict(u);
        update(y);
        return parameters();
    }

    /** @brief Runs one tick with the reading behind a gate: `predict(u)`, then `update(y, gate)`. */
    constexpr ColVec<NP, T> step(const ColVec<NY, T>& y, const ColVec<NU, T>& u, const design::InnovationGate<T>& gate) {
        predict(u);
        update(y, gate);
        return parameters();
    }

    // ---- the estimate -------------------------------------------------------------------

    /** @brief Returns the estimate of the parameters, inside their limits, in the units of the nominal ones. */
    constexpr ColVec<NP, T> parameters() const { return Model::parameters(ekf_.state()); }

    /** @brief Returns the estimate of the plant's state. */
    constexpr ColVec<NX, T> state_estimate() const { return detail::leading<NX>(ekf_.state()); }

    /**
     * @brief Returns the estimate of a disturbance model's d: a number for one disturbance, else a ColVec.
     *
     * With an `InputDisturbance` it is in the units of u and adds to u.
     */
    [[nodiscard]] constexpr detail::reported_t<ND, T> disturbance_estimate() const
        requires(ND > 0)
    {
        if constexpr (ND == 1) {
            return ekf_.state()[NX];
        } else {
            return disturbances(ekf_.state());
        }
    }

    /** @brief Returns the whole estimate: the plant's state, the disturbances of a disturbance model, and then the parameters. */
    [[nodiscard]] constexpr const ColVec<NZ, T>& state() const { return ekf_.state(); }

    /** @brief Returns the covariance of the parameters' error, in their units squared. */
    constexpr Matrix<NP, NP, T> parameter_covariance() const { return Matrix<NP, NP, T>(mat::block<NP, NP>(ekf_.covariance(), NXD, NXD)); }

    /** @brief Returns the covariance of the whole estimate's error, in the order of `state()`. */
    constexpr Matrix<NZ, NZ, T> covariance() const { return ekf_.covariance(); }

    /**
     * @brief Returns how far the data has shrunk the parameters' covariance, from 0 up to 1, for an AdaptationGate.
     *
     * It is 10⁻²/(10⁻² + Σᵢ σᵢ²/sᵢ²), with σᵢ a parameter's 1σ and sᵢ its size, the larger of its nominal value and of its
     * 1σ at the start: `FirstOrderPlantEstimator::confidence()` on parameters of any units. It reads 0.5 where they are
     * known to 10 % of their sizes, all together, 0.8 at 5 %, and 0.99 at 1 %. It takes the model as true, so a
     * parameter that a load has biased reads as well known as a right one.
     */
    [[nodiscard]] constexpr T confidence() const {
        const Matrix<NZ, NZ, T>& S = ekf_.covariance_factor();
        T                        trace{0};
        for (size_t i = 0; i < NP; ++i) {
            T variance{0};
            for (size_t j = 0; j < NZ; ++j) {
                variance += S(NXD + i, j) * S(NXD + i, j);
            }
            trace += variance / (ekf_.model().size[i] * ekf_.model().size[i]);
        }
        constexpr T kScale = static_cast<T>(1e-2); // the trace at which it reads 0.5
        return valid() ? (kScale / (kScale + trace)) : T{0};
    }

    // ---- status -------------------------------------------------------------------------

    /** @brief Returns true when the estimator runs: its design succeeded, and every `predict` since the last reset gave a finite state. It does not say that the data has shown the parameters: see confidence(). */
    [[nodiscard]] constexpr bool valid() const { return ekf_.valid(); }
    /** @brief Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`). */
    constexpr UpdateStatus last_status() const { return ekf_.last_status(); }
    /** @brief Returns the normalized innovation squared of the last reading taken or rejected: NY on average where the model and the noise are right. */
    [[nodiscard]] constexpr T nis() const { return ekf_.nis(); }
    /** @brief Returns the period between ticks that it was designed for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return ekf_.sample_time(); }

    // ---- start and state ----------------------------------------------------------------

    /** @brief Restarts from the design's start, the nominal parameters and the InitialEstimate, with its covariance. */
    constexpr void reset() { ekf_.reset(); }

    /**
     * @brief Restarts from an estimate, with the covariance of the design's start.
     * @param z0 The plant's state, the disturbances of a disturbance model, and then the parameters, as `state()` gives them.
     *           The parameters and the disturbances are clamped into their limits.
     * @return True when it restarted. False, with nothing changed, for an entry that is not finite, or on a failed design.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NZ, T>& z0) { return detail::entries_finite(z0) && ekf_.reset(limited(z0)); }

    /**
     * @brief Restarts from an estimate and its covariance.
     * @param z0 The estimate, as `reset(z0)` takes it.
     * @param P0 The covariance of its error, positive semidefinite, in the order of `state()`.
     * @return True when it restarted. False, with nothing changed, for an entry that is not finite or a P0 that is not a covariance.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NZ, T>& z0, const Matrix<NZ, NZ, T>& P0) { return detail::entries_finite(z0) && ekf_.reset(limited(z0), P0); }

    /**
     * @brief Overwrites the estimate, with the covariance and the last input kept.
     * @param z The estimate, as `reset(z0)` takes it.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_state(const ColVec<NZ, T>& z) { return detail::entries_finite(z) && ekf_.set_state(limited(z)); }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits on the parameters in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓max(). */
    [[nodiscard]] constexpr design::ParameterLimits<NP, T> parameter_limits() const { return detail::limit_option<design::ParameterLimits<NP, T>>(limits()); }

    /** @brief Returns the limits on the disturbance estimate in force, as `parameter_limits()` those on the parameters. */
    [[nodiscard]] constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const
        requires(ND > 0)
    {
        return detail::limit_option<design::DisturbanceLimits<ND, T>>(limits());
    }

    /**
     * @brief Changes the limits, from the next reading taken (the estimate is not moved now).
     *
     * It takes `ParameterLimits` and, with a disturbance model, `DisturbanceLimits`, one or both, as the design does, and
     * keeps the kind left out. An end left out is unbounded. Refused (false, nothing changed) for an end that is NaN or
     * ±Inf, or a lower end above its upper one. A limit that the design of a `Law` left out does not compile, and
     * `::Dense` takes it.
     *
     * @param opts The new limits
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires(sizeof...(Opts) > 0)
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return detail::set_limit_options<detail::option_set<design::kind::ParameterLimits, design::kind::DisturbanceLimits>>(*this, opts...);
    }

private:
    friend struct detail::Access; // set_limits, on the limits as stored

    /** @brief The filter of a design, or none for a failed one, which does not compile when constant-evaluated. */
    static constexpr Filter filter_of(const design::ParameterEstimatorResult<T, NP, F>& r) {
        if (!detail::design_runs(r.success, r.status)) {
            return Filter{};
        }
        return Filter{
            Model{.size = r.size, .leak = r.leak}, r.Ts, typename Filter::Noise{.Q = r.Q}, design::InitialEstimate{r.x0}, design::InitialCovariance<NZ, T>{.P0 = r.P0}
        };
    }

    /** @brief The function that predicts a reading. */
    constexpr Reading reading() const { return Reading{.size = ekf_.model().size}; }

    /** @brief The disturbances of the estimate @p z. */
    static constexpr ColVec<ND, T> disturbances(const ColVec<NZ, T>& z) { return ColVec<ND, T>(mat::block<ND, 1>(z, NX, 0)); }

    /** @brief @p z with its parameters and its disturbances clamped into their limits. */
    constexpr ColVec<NZ, T> limited(const ColVec<NZ, T>& z) const {
        ColVec<NZ, T> out = z;
        if constexpr (kBox) {
            mat::block<NP, 1>(out, NXD, 0) = limits_.saturate(Model::parameters(z));
        }
        if constexpr (kDisturbanceBox) {
            mat::block<ND, 1>(out, NX, 0) = disturbances_.saturate(disturbances(z));
        }
        return out;
    }

    /** @brief Clamps the parameters and the disturbances into their limits after a reading taken: a refused or a rejected one changes nothing. */
    constexpr void hold_limits() {
        if constexpr (kBox || kDisturbanceBox) {
            if (last_status() == UpdateStatus::ok) {
                static_cast<void>(ekf_.set_state(limited(ekf_.state()))); // refused only where an entry is not finite, and then valid() is false
            }
        }
    }

    // ---- limit helpers ------------------------------------------------------------------

    /** @brief Whether the box of a kind is held: a `constexpr` design's Law and its ::Tunable only where the design gives it (set_limits). */
    template<typename Kind>
    static constexpr bool holds_limit = damp::is_same_v<Kind, design::kind::DisturbanceLimits> ? kDisturbanceBox : kBox;

    /** @brief Returns the limits as the estimator stores them (detail::Access). */
    [[nodiscard]] constexpr Limits limits() const { return {.parameters = detail::estimate_box<NP, T>(limits_), .disturbance = detail::estimate_box<ND, T>(disturbances_)}; }

    /** @brief Puts @p lim in force, or refuses it: false, nothing changed (set_limits). */
    [[nodiscard]] constexpr bool take_limits(const Limits& lim) {
        return lim.valid() && detail::take_estimate_box(limits_, lim.parameters) && detail::take_estimate_box(disturbances_, lim.disturbance);
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, size_t NP, typename F>
PlantParameterEstimator(const design::ParameterEstimatorResult<T, NP, F>&) -> PlantParameterEstimator<T, NP, F>;

namespace detail {

/** @brief design::parameter_estimator's deploys as PlantParameterEstimator on members, on every spelling, as its filter's matrices move with θ: a box that the design leaves out is no clamp but on ::Dense. */
template<typename U, size_t NP, typename F>
struct law_family<design::ParameterEstimatorResult<U, NP, F>> {
    static constexpr bool refused_by_scalar = true; ///< `.as<T>()` refuses a covariance that does not factor in T

    template<const auto& Res, typename T>
    using dense = PlantParameterEstimator<T, NP, F>; ///< The estimator, its boxes held
    template<const auto& Res, typename T>
    using tunable = PlantParameterEstimator<
        T, NP, F, part_if(bounds_anything(Res.limits.parameters), EstimateParts::box) | part_if(bounds_anything(Res.limits.disturbance), EstimateParts::disturbance_box)>; ///< The same, with a box where the design gives one
    template<const auto& Res, typename T>
    using constant = tunable<Res, T>; ///< The same
};

} // namespace detail

} // namespace damp
