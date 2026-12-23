// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/estimation/eso.hpp"

/**
 * @file eso_design.hpp
 * @brief The design behind design::eso, which design::adrc shares: the discrete observer from its
 *        bandwidth and b₀, and the order and the b₀ it reads of a plant
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp {
namespace design {

// the result, which eso.hpp defines
template<size_t NX, typename T>
struct [[nodiscard]] ESOResult;

namespace detail {

/**
 * @brief Fill the discrete ESO of @p r (Φ, Γ, L) from its b0, bandwidth, and Ts > 0: the ZOH model of
 *        the chain of integrators and the current-estimator gain with every pole at e^{−ω_o T_s}.
 *
 * Refuses (invalid_parameter) an ω_o T_s below eps of T, where λ is within an ulp of 1 and L ≈ 0
 * would never correct, and gains that do not fit in T.
 *
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC
 */
template<size_t NX, typename T>
constexpr void discrete_eso(ESOResult<NX, T>& r) {
    constexpr size_t       n = NX + 1;
    StateSpace<n, 1, 1, T> eso{};
    for (size_t i = 0; i < NX; ++i) {
        eso.A(i, i + 1) = T{1}; // ż_i = ẑ_{i+1}; f̂ enters the highest derivative
    }
    eso.B(NX - 1, 0) = r.b0;
    eso.C(0, 0) = T{1};
    const auto d_opt = discretize_zoh_impl(eso, r.Ts); // exact: A is nilpotent
    if (!d_opt) {
        set_status(r, DesignStatus::invalid_parameter); // b0 and Ts are checked finite first
        return;
    }
    const auto& d = *d_opt;

    const T h = r.Ts;
    const T wo_h = r.bandwidth * h;
    // Decided on ω_o T_s itself: under -ffast-math GCC 15 folds 1 − e^{−x} > 0 into x > 0, so a
    // test on m would pass while m rounds to 0.
    if (!(wo_h >= eps<T>())) {
        set_status(r, DesignStatus::invalid_parameter);
        return;
    }
    const T lambda = damp::exp(-wo_h);
    const T m = T{1} - lambda;
    if constexpr (NX == 1) {
        r.L(0) = m * (T{1} + lambda);
        r.L(1) = (m * m) / h;
    } else {
        r.L(0) = m * (T{1} + lambda + (lambda * lambda));
        r.L(1) = (T{3} * m * m * (T{1} + lambda)) / (T{2} * h);
        r.L(2) = (m * m * m) / (h * h);
    }

    r.Phi = d.A;
    for (size_t i = 0; i < n; ++i) {
        r.Gamma(i) = d.B(i, 0);
        bool finite = damp::isfinite(r.L(i)) && damp::isfinite(r.Gamma(i));
        for (size_t j = 0; j < n; ++j) {
            finite = finite && damp::isfinite(r.Phi(i, j));
        }
        if (!finite) {
            set_status(r, DesignStatus::invalid_parameter);
            return;
        }
    }
}

/** @brief The options design::eso takes: none. */
using eso_options = option_set<>;

/** @brief The spec design::eso takes after a plant and Ts. */
using eso_spec = spec_set<kind::ESOSpec>;

/**
 * @brief What an ESO or an ADRC reads of its plant @p P, the chain y⁽ⁿ⁾ = f + b₀u it is taken as:
 *        its scalar and its order n, a StateSpace's states or a TransferFunction's relative degree
 */
template<typename P>
struct chain_plant {};
/** @brief A continuous SISO StateSpace: n its states. */
template<size_t NX, typename T, size_t NW, size_t NV>
struct chain_plant<StateSpace<NX, 1, 1, T, NW, NV>> {
    using scalar = T;                   ///< The plant's scalar
    static constexpr size_t order = NX; ///< n
};
/** @brief A TransferFunction: n its relative degree, the denominator's degree less the numerator's. */
template<size_t NN, size_t ND, typename T>
struct chain_plant<TransferFunction<NN, ND, T>> {
    using scalar = T;                                        ///< The plant's scalar
    static constexpr size_t order = (ND > NN) ? ND - NN : 0; ///< n
};

/** @brief A plant an ESO or an ADRC takes (chain_plant). */
template<typename P>
concept ChainPlant = requires { typename chain_plant<P>::scalar; };

/** @brief The scalar of the plant @p P of an ESO or an ADRC. */
template<typename P>
using chain_plant_scalar_t = chain_plant<P>::scalar;

/** @brief The order of the plant @p P of an ESO, 1 or 2; another does not compile. */
template<typename P>
consteval bool chain_order_fits() {
    constexpr size_t n = chain_plant<P>::order;
    static_assert(
        n == 1 || n == 2,
        "An ESO's order is its plant's, 1 or 2: a StateSpace of one or two states, "
        "or a TransferFunction whose denominator's degree is one or two above its numerator's, "
        "y⁽ⁿ⁾ = f + b₀u with the rest of the plant in f. Reduce a plant of higher order to the chain it acts as at the bandwidth."
    );
    return n == 1 || n == 2;
}

/**
 * @brief The plant's high-frequency gain b₀ = C·Aⁿ⁻¹·B, or 0 where its relative degree is below its
 *        n states: a D that is not 0, or a Markov parameter C·Aᵏ·B, k < n − 1, above its operands'
 *        roundoff
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr T chain_gain(const StateSpace<NX, 1, 1, T, NW, NV>& sys) {
    if (sys.D(0, 0) != T{0}) {
        return T{0};
    }
    Matrix<NX, 1, T> v = sys.B; // Aᵏ·B
    for (size_t k = 0; k + 1 < NX; ++k) {
        T m = T{0};
        T scale = T{0};
        for (size_t i = 0; i < NX; ++i) {
            m += sys.C(0, i) * v(i, 0);
            scale += damp::abs(sys.C(0, i) * v(i, 0));
        }
        if (damp::abs(m) > static_cast<T>(64 * NX) * eps<T>() * scale) {
            return T{0};
        }
        v = sys.A * v;
    }
    return (sys.C * v)(0, 0);
}

/** @brief b₀ of a TransferFunction, num[0]/den[0], or 0 where den[0] is. */
template<size_t NN, size_t ND, typename T>
[[nodiscard]] constexpr T chain_gain(const TransferFunction<NN, ND, T>& tf) {
    return (tf.den[0] != T{0}) ? (tf.num[0] / tf.den[0]) : T{0};
}

/** @brief The plant @p P's realization as a StateSpace: itself, or a TransferFunction's controllable form (nullopt where den[0] = 0). */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<StateSpace<NX, 1, 1, T, NW, NV>> chain_realization(const StateSpace<NX, 1, 1, T, NW, NV>& sys) {
    return sys;
}
/** @brief A TransferFunction's. */
template<size_t NN, size_t ND, typename T>
[[nodiscard]] constexpr auto chain_realization(const TransferFunction<NN, ND, T>& tf) {
    return tf.to_state_space();
}

/**
 * @brief Readies the spec @p g of an ESO or an ADRC on @p plant at @p Ts: its `b0` the plant's
 *        where left at 0
 * @return plant_status's for the plant's realization at Ts (invalid_sample_time for a discrete one
 *         or a Ts that is not finite and positive, bad_weights for an entry that is not finite);
 *         invalid_parameter for a `b0` that is not finite, a TransferFunction with den[0] = 0, or a
 *         plant whose relative degree is not its order, so that no b₀ is the plant's; else ok
 */
template<typename P, typename Spec>
[[nodiscard]] constexpr DesignStatus chain_spec(const P& plant, chain_plant_scalar_t<P> Ts, Spec& g) {
    using T = chain_plant_scalar_t<P>;
    const auto sys = chain_realization(plant);
    if (!sys) {
        return DesignStatus::invalid_parameter; // den[0] = 0
    }
    if (const DesignStatus st = plant_status(*sys, Ts, Domain::sampled); st != DesignStatus::ok) {
        return st;
    }
    if (!damp::isfinite(g.b0)) {
        return DesignStatus::invalid_parameter; // before the test for 0, which a NaN may pass under -ffinite-math-only
    }
    if (g.b0 == T{0}) {
        g.b0 = chain_gain(plant);
    }
    return (damp::isfinite(g.b0) && g.b0 != T{0}) ? DesignStatus::ok : DesignStatus::invalid_parameter;
}

} // namespace detail
} // namespace design
} // namespace damp
