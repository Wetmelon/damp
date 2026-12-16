// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file junction.hpp
 * @brief Junction-temperature estimate from a case reading, a loss model and a thermal network
 *
 * The network is one of network.hpp's, discretized, and the estimate goes to
 * ThermalLimits::evaluate (derating.hpp). The loss models of an inverter's FETs are in
 * @ref damp/power/fet_loss.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp" // IWYU pragma: export

namespace damp::thermal {

namespace detail {
using ::damp::detail::refuse_failed_design; ///< The core's refusal, named once in the thermal pack
} // namespace detail

/**
 * @brief A loss model usable by @ref damp::thermal::JunctionEstimator "JunctionEstimator": loss(i_rms, v_dc, tj) → [W].
 */
template<typename M, typename T>
concept ThermalLossModel = requires(const M& m, T x) {
    { m.loss(x, x, x) } -> damp::convertible_to<T>;
};

/**
 * @brief Junction temperature: the case reading plus the rise of a discrete thermal network under a loss model's heat
 *
 * An estimator that cannot run (@ref valid) reads numeric_limits<T>::max(), the hottest temperature
 * there is, before and after every step and reset: ThermalLimits::evaluate derates it fully and
 * reports a fault, and so does any comparison with a limit.
 *
 * @code
 * constexpr auto network = thermal::foster_network(damp::array{0.4, 0.2}, damp::array{0.01, 0.1}); // datasheet R, τ
 * constexpr auto sampled = *discretize(*network, kTs, DiscretizationMethod::ZOH);
 * constexpr power::FetLossModel<float> loss{.rds_on = 5e-3f, .sw_energy = 1e-4f, .v_ref = 48.0f, .i_ref = 10.0f, .f_sw = 20e3f};
 * static constinit thermal::JunctionEstimator tj{loss, sampled.as<float>()};
 * // tick: limits.evaluate(tj.step(i_rms, v_dc, t_case))
 * @endcode
 *
 * @tparam N    Thermal model order
 * @tparam T    Scalar type
 * @tparam Loss Loss model, power::FetLossModel or your own
 */
template<size_t N, typename T, ThermalLossModel<T> Loss>
class JunctionEstimator {
public:
    /** @brief No network: not valid(). */
    constexpr JunctionEstimator() = default;

    /**
     * @brief Estimator stepping @p discrete_sys. A continuous network (Ts ≤ 0, straight from
     * foster_network), or one with an entry that is not finite, does not compile under
     * constant evaluation and is not valid() at run time; discretize it first.
     * @param loss         Loss model
     * @param discrete_sys Discrete thermal network, input loss [W] → rise over case [K]
     */
    constexpr JunctionEstimator(const Loss& loss, const StateSpace<N, 1, 1, T>& discrete_sys)
        : loss_(loss), sys_(discrete_sys), valid_(usable(discrete_sys)) {
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(
                damp::finite_positive(discrete_sys.Ts) ? ::damp::design::DesignStatus::invalid_parameter : ::damp::design::DesignStatus::invalid_sample_time
            );
        }
        reset();
    }

    /** @brief Whether the network is discrete (a finite Ts > 0) with finite entries; when not, the estimate reads numeric_limits<T>::max(). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Advance one thermal step; loss is evaluated at the last finite Tj estimate
     *
     * A loss that is not finite (a NaN current or bus reading) holds the thermal state for the tick,
     * so one bad reading does not stay in the estimate. A @p case_temp that is not finite comes back
     * in this tick's result, which ThermalLimits::evaluate reports as a fault, and the rise goes on.
     * @param i_rms     Phase RMS current [A]
     * @param v_dc      DC bus voltage [V]
     * @param case_temp Measured case temperature [°C]
     * @return Junction temperature estimate [°C], numeric_limits<T>::max() when not valid()
     */
    constexpr T step(T i_rms, T v_dc, T case_temp) {
        if (!valid_) {
            return tj_;
        }
        const T power = loss_.loss(i_rms, v_dc, loss_tj_);
        if (damp::isfinite(power)) {
            x_ = sys_.A * x_ + sys_.B * power;
        }
        tj_ = case_temp + (sys_.C * x_)(0, 0);
        loss_tj_ = damp::isfinite(tj_) ? tj_ : loss_tj_;
        return tj_;
    }

    /** @brief Latest junction temperature estimate [°C], numeric_limits<T>::max() when not valid() */
    [[nodiscard]] constexpr T junction_temperature() const { return tj_; }

    /** @brief Zero the thermal state; @p tj0 [°C] seeds the first loss evaluation */
    constexpr void reset(T tj0 = T{25}) {
        x_ = ColVec<N, T>{};
        tj_ = valid_ ? tj0 : damp::numeric_limits<T>::max();
        loss_tj_ = tj0;
    }

private:
    [[nodiscard]] static constexpr bool usable(const StateSpace<N, 1, 1, T>& sys) {
        constexpr auto finite = [](T v) {
            return damp::isfinite(v);
        };
        return damp::finite_positive(sys.Ts) && mat::all_of(sys.A, finite) && mat::all_of(sys.B, finite) && mat::all_of(sys.C, finite);
    }

    Loss                   loss_{};
    StateSpace<N, 1, 1, T> sys_{};
    ColVec<N, T>           x_{};
    T                      tj_{damp::numeric_limits<T>::max()};
    T                      loss_tj_{T{25}}; // the last finite tj_
    bool                   valid_{false};
};

} // namespace damp::thermal
