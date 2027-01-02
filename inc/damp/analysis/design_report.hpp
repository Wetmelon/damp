// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file design_report.hpp
 * @brief Writes a design report for review: each law's gains, limits, closed-loop poles, margins,
 *        and checksum as text that diffs well, and checks it against a committed copy.
 */

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "damp/analysis/poles.hpp"
#include "damp/control.hpp"
#include "damp/law_crc.hpp"

namespace damp::analysis {

namespace detail {

// The shared internals the report reads: an LQ design's kind, a law closed on its plant, the loop's time domain, and the checksum with its byte count.
using ::damp::detail::closed_on;
using ::damp::detail::domain_of;
using ::damp::detail::law_crc_of;
using ::damp::detail::lq_design_of;
using ::damp::detail::schedule_family;
using ::damp::detail::selected_design;
using ::damp::detail::TimeDomain;

// ---- numbers ---------------------------------------------------------------------------

/**
 * @brief @p v as text that reads back to the same @p V: the shortest `%g` of max_digits10
 *        significant digits (9 for a float, 17 for a double), and "unbounded" for ±max(), a limit
 *        left out
 */
template<typename V>
[[nodiscard]] std::string exact(V v) {
    if constexpr (damp::is_floating_point_v<V>) {
        if (v == damp::numeric_limits<V>::max()) {
            return "unbounded";
        }
        if (v == -damp::numeric_limits<V>::max()) {
            return "-unbounded";
        }
        char buf[40]{};
        std::snprintf(buf, sizeof(buf), "%.*g", damp::numeric_limits<V>::max_digits10, static_cast<double>(v));
        return buf;
    } else {
        return std::to_string(v);
    }
}

/** @brief @p v to 6 significant digits: an analysis' number (a pole, a margin), which the host computes at run time and may round differently in its last bits. */
[[nodiscard]] inline std::string rounded(double v) {
    if (v >= static_cast<double>(damp::numeric_limits<float>::max())) {
        return "unbounded";
    }
    char buf[40]{};
    std::snprintf(buf, sizeof(buf), "%.6g", v == 0.0 ? 0.0 : v); // -0 reads as 0
    return buf;
}

/** @brief A complex number as `re + im i`, each rounded. */
[[nodiscard]] inline std::string rounded(const std::complex<double>& z) {
    const double im = z.imag();
    return rounded(z.real()) + (im < 0.0 ? " - " : " + ") + rounded(im < 0.0 ? -im : im) + "i";
}

// ---- values ------------------------------------------------------------------------------

/** @brief Whether @p V is a Bounds: two vectors of ends. */
template<typename V>
concept BoundsLike = requires(const V& b) {
    b.lower;
    b.upper;
    requires MatrixLike<damp::remove_cvref_t<decltype(b.lower)>>;
};

/** @brief Writes one deployed value under @p name: a number, a matrix row by row, a box per channel, or nothing for a part left out. */
template<typename V>
void value(std::ostream& os, const std::string& indent, std::string_view name, const V& v) {
    if constexpr (damp::is_floating_point_v<V>) {
        os << indent << name << " = " << exact(v) << '\n';
    } else if constexpr (BoundsLike<V>) {
        using M = damp::remove_cvref_t<decltype(v.lower)>;
        if constexpr (M::rows() > 0) {
            os << indent << name << ':';
            for (size_t i = 0; i < M::rows(); ++i) {
                os << " [" << exact(v.lower(i, 0)) << ", " << exact(v.upper(i, 0)) << ']';
            }
            os << '\n';
        }
    } else if constexpr (MatrixLike<V>) {
        if constexpr (V::rows() > 0 && V::cols() > 0) {
            os << indent << name << " (" << V::rows() << " x " << V::cols() << "):\n";
            for (size_t i = 0; i < V::rows(); ++i) {
                os << indent << "   ";
                for (size_t j = 0; j < V::cols(); ++j) {
                    os << ' ' << exact(v(i, j));
                }
                os << '\n';
            }
        }
    }
    // anything else, a part the design leaves out (an Off), has nothing to show
}

/** @brief Writes the first @p n entries of the array @p v under @p name, on one line. */
template<typename V>
void list(std::ostream& os, const std::string& indent, std::string_view name, const V& v, size_t n) {
    os << indent << name << ':';
    for (size_t i = 0; i < n && i < v.size(); ++i) {
        if constexpr (damp::is_floating_point_v<damp::remove_cvref_t<decltype(v[0])>>) {
            os << ' ' << exact(v[i]);
        } else {
            os << ' ' << v[i];
        }
    }
    os << '\n';
}

/** @brief Writes a design's limits, those it has among the names the families use. */
template<typename L>
void limits(std::ostream& os, const std::string& indent, const L& lim) {
    if constexpr (requires { lim.actuator; }) {
        value(os, indent, "actuator", lim.actuator);
    }
    if constexpr (requires { lim.actuator_rate; }) {
        value(os, indent, "actuator rate [1/s]", lim.actuator_rate);
    }
    if constexpr (requires { lim.integral; }) {
        value(os, indent, "integral", lim.integral);
    }
    if constexpr (requires { lim.output; }) {
        value(os, indent, "output", lim.output);
    }
    if constexpr (requires { lim.state; }) {
        value(os, indent, "state", lim.state);
    }
    if constexpr (requires { lim.disturbance; }) {
        value(os, indent, "disturbance", lim.disturbance);
    }
    if constexpr (requires { lim.optimum; }) {
        value(os, indent, "optimum", lim.optimum);
    }
}

/** @brief Writes an operating point's x, u, and y, those it has. */
template<typename P>
void point(std::ostream& os, const std::string& indent, const P& op) {
    if constexpr (requires { op.x; op.u; op.y; }) {
        os << indent << "operating point:\n";
        value(os, indent + "  ", "x", op.x);
        value(os, indent + "  ", "u", op.u);
        value(os, indent + "  ", "y", op.y);
    }
}

// ---- families ----------------------------------------------------------------------------

/** @brief A PID's result. */
template<typename R>
concept PidReport = requires(const R& r) {
    r.gains.Kp;
    r.gains.Tf;
    r.limits.integral;
};

/** @brief A filter's (an observer's or a Kalman filter's) result: its model and its gains. */
template<typename R>
concept ObserverReport = requires(const R& r) {
    r.sys.A;
    r.L;
    r.M;
};

/** @brief An MPC's result: its QP. */
template<typename R>
concept MpcReport = requires(const R& r) { r.mpc.H; };

/** @brief A schedule's result: its grid and a design at each point. */
template<typename R>
concept ScheduleReport = requires(const R& r) {
    r.points;
    r.designs;
};

/** @brief A nonlinear MPC's result: its model, and the LQR it is near its point. */
template<typename R>
concept NmpcReport = requires(const R& r) {
    r.model;
    r.terminal;
    r.K;
};

/** @brief An LQ law's result. */
template<typename R>
concept LqReport = requires { typename lq_design_of<R>::Scalar; };

/** @brief A PR law's result: its bank of resonators. */
template<typename R>
concept PrReport = requires(const R& r) {
    r.gains.Kp;
    r.gains.frequency;
    r.harmonics;
};

/** @brief A lead-lag law's result: a zero and a pole per section. */
template<typename R>
concept LeadLagReport = requires(const R& r) {
    r.gains[0].K;
    r.gains[0].z;
    r.gains[0].p;
};

/** @brief A sliding-mode law's result. */
template<typename R>
concept SmcReport = requires(const R& r) {
    r.gains.k;
    r.gains.phi;
};

/** @brief A super-twisting law's result. */
template<typename R>
concept StsmcReport = requires(const R& r) {
    r.gains.k1;
    r.gains.k2;
};

/** @brief An extremum-seeking law's result. */
template<typename R>
concept EscReport = requires(const R& r) { r.gains.dither_amplitude; };

/** @brief A repetitive controller's result. */
template<typename R>
concept RepetitiveReport = requires(const R& r) {
    r.gains.period;
    r.gains.q_filter;
};

/** @brief A Smith predictor's result: its primary PID and its model. */
template<typename R>
concept SmithReport = requires(const R& r) {
    r.pid.gains;
    r.delay_samples;
};

/** @brief An extended state observer's result. */
template<typename R>
concept EsoReport = requires(const R& r) {
    r.beta;
    r.Phi;
    r.b0;
};

/** @brief A disturbance observer's result on a nominal plant. */
template<typename R>
concept DobReport = requires(const R& r) {
    r.pn_num;
    r.q_step;
};

/** @brief An innovation disturbance observer's result. */
template<typename R>
concept InnovationDobReport = requires(const R& r) {
    r.innovation_weight;
    r.leak;
};

/** @brief A moving-horizon estimator's result. */
template<typename R>
concept MheReport = requires(const R& r) {
    r.window;
    r.arrival_factor;
};

/** @brief A PLL's result. */
template<typename R>
concept PllReport = requires(const R& r) {
    r.gains.omega_n;
    r.loop_filter;
};

/** @brief An error-state Kalman filter's result: its noise and its start, with no model and no gain. */
template<typename R>
concept EskfReport = !ObserverReport<R> && requires(const R& r) {
    r.Q;
    r.R;
    r.P0;
} && !requires(const R& r) { r.chain; };

/** @brief An explicit MPC's result: the online design, and the regions that replace its QP. */
template<typename R>
concept ExplicitMpcReport = requires(const R& r) {
    r.mpc.mpc.H;
    r.regions.regions;
};

/** @brief A design made of others, such as a cascade or a law with a prefilter: its parts, each a design. */
template<typename R>
concept CompositeReport = requires(const R& r) {
    R::parts;
    r.template part<0>().status;
};

/** @brief An adaptive law's result: the design on the first plant, which it starts on. */
template<typename R>
concept AdaptiveReport = !CompositeReport<R> && requires(const R& r) { r.law.status; };

/** @brief A recursive least-squares estimator's result. */
template<typename R>
concept RlsReport = requires(const R& r) {
    r.gains.memory;
    r.lambda;
    r.theta0;
};

/** @brief A complementary, a Mahony, or a Madgwick filter's result: a gain or two, and the navigation frame. */
template<typename R>
concept OrientationReport = requires(const R& r) {
    r.gains;
    r.frame;
} && (requires(const R& r) { r.gains.tau; } || requires(const R& r) { r.gains.beta; } || requires(const R& r) { r.gains.Ki; });

/** @brief A linear law's result, which closes a loop on a plant (design::loop_margins takes it). */
template<typename R>
concept LoopReport = requires(const R& r) { r.to_state_space(); } && (design::detail::siso_law_result<R> || design::detail::state_law_result<R>);

/** @brief The design's family, and its kind where the family has several. */
template<typename R>
[[nodiscard]] std::string family([[maybe_unused]] const R& res) {
    if constexpr (LqReport<R>) {
        if constexpr (requires(const R& r) { r.adrc_spec.observer_bandwidth; }) {
            return "design::adrc"; // an LQ law's result too, of a kind the names below do not have
        } else {
            constexpr auto        kind = lq_design_of<R>::kind;
            constexpr const char* names[] = {"LQR", "LQI", "LQG", "LQGI"};
            return std::string("design::state_feedback, ") + names[static_cast<size_t>(kind)];
        }
    } else if constexpr (MpcReport<R>) {
        return "design::mpc";
    } else if constexpr (NmpcReport<R>) {
        return "design::nmpc";
    } else if constexpr (ExplicitMpcReport<R>) {
        return "design::explicit_mpc, " + std::to_string(res.regions.regions) + " regions";
    } else if constexpr (CompositeReport<R>) {
        if constexpr (requires { res.inner_ticks; }) {
            return "design::cascade, " + std::to_string(res.inner_ticks) + " inner ticks per outer tick";
        } else if constexpr (requires { res.dc_gain; }) {
            return "design::series";
        } else if constexpr (requires { res.filter; }) {
            return "design::prefilter";
        } else if constexpr (requires { res.terms; }) {
            return "design::augment (or feedforward), " + std::to_string(R::parts - 1) + (R::parts == 2 ? " term" : " terms"); // a number fed forward is a term too
        } else if constexpr (requires { res.gain; }) {
            return "design::feedforward";
        } else if constexpr (requires { res.map; }) {
            return "design::actuator_map";
        } else {
            return "design::per_channel, " + std::to_string(R::parts) + " channels";
        }
    } else if constexpr (AdaptiveReport<R>) {
        return "design::adaptive";
    } else if constexpr (RlsReport<R>) {
        return "design::rls, " + std::to_string(damp::remove_cvref_t<decltype(res.theta0)>::rows()) + " parameters";
    } else if constexpr (OrientationReport<R>) {
        return requires { res.gains.tau; } ? "design::complementary" : (requires { res.gains.beta; } ? "design::madgwick" : "design::mahony");
    } else if constexpr (PidReport<R>) {
        return "design::pid";
    } else if constexpr (ObserverReport<R>) {
        return R::kKalman ? "design::kalman" : "design::observer";
    } else if constexpr (ScheduleReport<R>) {
        return "design::schedule, " + std::to_string(R::kPoints) + " points";
    } else if constexpr (PrReport<R>) {
        return "design::pr, " + std::to_string(R::resonators) + (R::resonators == 1 ? " resonator" : " resonators");
    } else if constexpr (LeadLagReport<R>) {
        return "design::lead_lag (or lead, lag), " + std::to_string(R::sections) + (R::sections == 1 ? " section" : " sections");
    } else if constexpr (SmcReport<R>) {
        return "design::smc";
    } else if constexpr (StsmcReport<R>) {
        return "design::stsmc";
    } else if constexpr (EscReport<R>) {
        return "design::esc";
    } else if constexpr (RepetitiveReport<R>) {
        return "design::repetitive";
    } else if constexpr (SmithReport<R>) {
        return "design::smith_predictor";
    } else if constexpr (EsoReport<R>) {
        return "design::eso";
    } else if constexpr (DobReport<R>) {
        return "design::dob";
    } else if constexpr (InnovationDobReport<R>) {
        return "design::innovation_dob";
    } else if constexpr (MheReport<R>) {
        return "design::mhe";
    } else if constexpr (PllReport<R>) {
        return "design::pll";
    } else if constexpr (EskfReport<R>) {
        return "an error-state Kalman filter (design::eskf_imu, design::ins_eskf, ...)";
    } else if constexpr (requires(const R& r) { r.b2; r.a2; }) {
        return "a biquad (design::notch, design::bandpass, ...)";
    } else if constexpr (requires(const R& r) { r.sections; }) {
        return "second-order sections (design::lowpass, ...), " + std::to_string(damp::remove_cvref_t<decltype(damp::declval<const R&>().sections)>{}.size()) + " sections";
    } else if constexpr (requires(const R& r) { r.b1; r.a1; }) {
        return "a first-order section (design::lowpass_1st, ...)";
    } else if constexpr (requires(const R& r) { r.taps; }) {
        return "an FIR (design::fir)";
    } else {
        return "a design this report does not name yet: its values are in the checksum";
    }
}

/** @brief Writes the gains of a nonlinear or a resonant law, @p r: a PR, a lead-lag, an SMC, an STSMC, an ESC, or a repetitive one. */
template<typename R>
void other_gains(std::ostream& os, const std::string& indent, const R& r) {
    const std::string in = indent + "  ";
    os << indent << "gains:\n";
    if constexpr (PrReport<R>) {
        value(os, in, "Kp", r.gains.Kp);
        value(os, in, "Ki", r.gains.Ki);
        value(os, in, "frequency [Hz]", r.gains.frequency);
        value(os, in, "bandwidth [rad/s]", r.gains.bandwidth);
        value(os, in, "tracking time [s]", r.gains.tracking_time);
        list(os, in, "harmonics", r.harmonics, r.harmonics.size());
    } else if constexpr (LeadLagReport<R>) {
        for (size_t i = 0; i < r.gains.size(); ++i) {
            os << in << "section " << i << ", K(s + z)/(s + p):\n";
            value(os, in + "  ", "K", r.gains[i].K);
            value(os, in + "  ", "z [rad/s]", r.gains[i].z);
            value(os, in + "  ", "p [rad/s]", r.gains[i].p);
        }
    } else if constexpr (SmcReport<R>) {
        value(os, in, "lambda [1/s]", r.gains.lambda);
        value(os, in, "k", r.gains.k);
        value(os, in, "b0", r.gains.b0);
        value(os, in, "phi", r.gains.phi);
    } else if constexpr (StsmcReport<R>) {
        value(os, in, "k1", r.gains.k1);
        value(os, in, "k2", r.gains.k2);
        value(os, in, "b0", r.gains.b0);
        value(os, in, "lambda [1/s]", r.gains.lambda);
        value(os, in, "k_lin", r.gains.k_lin);
        value(os, in, "phi", r.gains.phi);
    } else if constexpr (EscReport<R>) {
        value(os, in, "dither amplitude", r.gains.dither_amplitude);
        value(os, in, "dither omega [rad/s]", r.gains.dither_omega);
        value(os, in, "gain", r.gains.gain);
        value(os, in, "high-pass omega [rad/s]", r.gains.highpass_omega);
        value(os, in, "low-pass omega [rad/s]", r.gains.lowpass_omega);
        value(os, in, "demodulation phase [deg]", r.demodulation_phase);
        value(os, in, "direction", r.direction);
        value(os, in, "initial estimate", r.u_init);
    } else if constexpr (RepetitiveReport<R>) {
        os << in << "period: " << r.gains.period << " samples\n";
        value(os, in, "gain", r.gains.gain);
        value(os, in, "Q center tap", r.gains.q_filter);
        if (r.gains.q_half > 0) {
            list(os, in, "Q side taps", r.gains.q_side, r.gains.q_half);
        }
        os << in << "lead: " << r.gains.lead_samples << " samples\n";
    }
}

/** @brief Writes the values of an estimator that is no linear filter on a model: an ESO, a DOB, an MHE, a PLL, an RLS, or an orientation filter. */
template<typename R>
void estimator_values(std::ostream& os, const std::string& indent, const R& r) {
    const std::string in = indent + "  ";
    if constexpr (EsoReport<R>) {
        os << indent << "observer:\n";
        value(os, in, "bandwidth [rad/s]", r.bandwidth);
        value(os, in, "b0", r.b0);
        value(os, in, "Phi", r.Phi);
        value(os, in, "Gamma", r.Gamma);
        value(os, in, "L (innovation)", r.L);
    } else if constexpr (DobReport<R>) {
        os << indent << "observer:\n";
        value(os, in, "bandwidth [rad/s]", r.gains.bandwidth);
        value(os, in, "Q step", r.q_step);
        os << in << "Q sections: " << (r.fu_den.size() - 1) << '\n';
        list(os, in, "nominal plant numerator (in 1/z)", r.pn_num, r.pn_num.size());
        list(os, in, "nominal plant denominator (in 1/z)", r.pn_den, r.pn_den.size());
    } else if constexpr (InnovationDobReport<R>) {
        os << indent << "observer:\n";
        value(os, in, "innovation weight", r.innovation_weight);
        value(os, in, "leak", r.leak);
        value(os, in, "deadband", r.deadband);
    } else if constexpr (MheReport<R>) {
        os << indent << "QP: a window of " << R::shape.nh << " steps, " << R::NZ1 << " decision variables, " << R::NI << " two-sided rows, at most "
           << r.max_iterations << " iterations a tick\n";
        os << indent << "window (each state in its unit):\n";
        value(os, in, "units", r.scale_state);
        value(os, in, "A", r.A);
        value(os, in, "B", r.Ap_u);
        value(os, in, "C", r.C);
        value(os, in, "arrival covariance's factor", r.arrival_factor);
    } else if constexpr (PllReport<R>) {
        os << indent << "phase loop:\n";
        value(os, in, "frequency [Hz]", r.gains.frequency);
        value(os, in, "omega_n [rad/s]", r.gains.omega_n);
        value(os, in, "damping ratio", r.gains.damping_ratio);
        value(os, in, "Kp", r.loop_filter.gains.Kp);
        value(os, in, "Ki", r.loop_filter.gains.Ki);
        value(os, in, "tracking time [s]", r.loop_filter.gains.tracking_time);
        os << in << "band [Hz]: [" << exact(r.limits.lower) << ", " << exact(r.limits.upper) << "]\n";
    } else if constexpr (RlsReport<R>) {
        os << indent << "estimator:\n";
        value(os, in, "memory [s]", r.gains.memory);
        value(os, in, "forgetting factor", r.lambda);
        value(os, in, "p0", r.gains.p0);
        value(os, in, "theta0", r.theta0);
        value(os, in, "parameter limits", r.limits.parameters);
    } else if constexpr (OrientationReport<R>) {
        os << indent << "filter:\n";
        if constexpr (requires { r.gains.tau; }) {
            value(os, in, "tau [s]", r.gains.tau);
        } else if constexpr (requires { r.gains.beta; }) {
            value(os, in, "beta [rad/s]", r.gains.beta);
        } else {
            value(os, in, "Kp", r.gains.Kp);
            value(os, in, "Ki", r.gains.Ki);
        }
        os << in << "navigation frame: " << (r.frame == NavFrame::NED ? "NED" : "ENU") << '\n';
    } else if constexpr (EskfReport<R>) {
        os << indent << "filter:\n";
        value(os, in, "Q (density)", r.Q);
        value(os, in, "R", r.R);
        value(os, in, "P0", r.P0);
    }
}

/** @brief Writes the deployed values of @p r, the result in the Law's scalar, under the names a reviewer knows. */
template<typename R>
void gains(std::ostream& os, const std::string& indent, const R& r) {
    const std::string in = indent + "  ";
    if constexpr (PidReport<R>) {
        os << indent << "gains:\n";
        value(os, in, "Kp", r.gains.Kp);
        value(os, in, "Ki", r.gains.Ki);
        value(os, in, "Kd", r.gains.Kd);
        value(os, in, "Tf [s]", r.gains.Tf);
        value(os, in, "b", r.gains.b);
        value(os, in, "c", r.gains.c);
        value(os, in, "tracking time [s]", r.gains.tracking_time);
    } else if constexpr (PrReport<R> || LeadLagReport<R> || SmcReport<R> || StsmcReport<R> || EscReport<R> || RepetitiveReport<R>) {
        other_gains(os, indent, r);
    } else if constexpr (EsoReport<R> || DobReport<R> || InnovationDobReport<R> || MheReport<R> || PllReport<R> || RlsReport<R> || OrientationReport<R> || EskfReport<R>) {
        estimator_values(os, indent, r);
    } else if constexpr (SmithReport<R>) {
        gains(os, indent, r.pid);
        os << indent << "limits:\n";
        limits(os, in, r.pid.limits);
        os << indent << "model:\n";
        value(os, in, "K", r.K);
        value(os, in, "tau [s]", r.tau);
        value(os, in, "delay [s]", r.delay);
        value(os, in, "a", r.a);
        value(os, in, "b", r.b);
        value(os, in, "b, fresh command", r.b_fresh);
        value(os, in, "b, stale command", r.b_stale);
        os << in << "delay: " << r.delay_samples << " whole samples\n";
    } else if constexpr (LqReport<R>) {
        os << indent << "gains:\n";
        if constexpr (requires { r.adrc_spec.observer_bandwidth; }) {
            value(os, in, "controller bandwidth [rad/s]", r.adrc_spec.bandwidth);
            value(os, in, "observer bandwidth [rad/s]", r.adrc_spec.observer_bandwidth);
            value(os, in, "b0", r.adrc_spec.b0);
        }
        value(os, in, "K", r.K);
        if constexpr (requires { r.integral.Ci; }) {
            value(os, in, "integrated outputs Ci", r.integral.Ci);
            value(os, in, "integrator step [s]", r.integral.step);
            value(os, in, "tracking time [s]", r.tracking_time);
        }
        if constexpr (requires { r.target.target_y_ref; }) {
            value(os, in, "target per y_ref [x_t; u_t]", r.target.target_y_ref);
            value(os, in, "target per d [x_t; u_t]", r.target.target_d);
        }
        if constexpr (requires { r.estimator.L; }) {
            gains(os, indent, r.estimator);
        }
    } else if constexpr (ObserverReport<R>) {
        os << indent << "filter:\n";
        value(os, in, "A", r.sys.A);
        value(os, in, "B", r.sys.B);
        value(os, in, "C", r.sys.C);
        value(os, in, "D", r.sys.D);
        value(os, in, "L (predictor)", r.L);
        value(os, in, "M (innovation)", r.M);
    } else if constexpr (MpcReport<R>) {
        const auto& qp = r.mpc;
        using A = damp::remove_cvref_t<decltype(qp)>;
        os << indent << "QP: " << A::shape.np << " steps predicted, " << A::shape.nc << " moves, " << A::NZ1 << " decision variables, " << A::NI1
           << " two-sided rows, at most " << qp.max_iterations << " iterations a tick\n";
        os << indent << "unconstrained law (no limit active), from [y_ref; readings] to u:\n";
        const auto law = r.to_state_space();
        value(os, in, "A", law.A);
        value(os, in, "B", law.B);
        value(os, in, "C", law.C);
        value(os, in, "D", law.D);
        if constexpr (requires { r.estimator.L; }) {
            gains(os, indent, r.estimator);
        }
    } else if constexpr (NmpcReport<R>) {
        os << indent << "QP: at most " << r.max_iterations << " iterations a tick\n";
        value(os, indent, "K (near the operating point, no limit active)", r.K);
    } else if constexpr (requires { r.b0; r.a1; }) {
        os << indent << "coefficients:\n";
        value(os, in, "b0", r.b0);
        value(os, in, "b1", r.b1);
        if constexpr (requires { r.b2; }) {
            value(os, in, "b2", r.b2);
        }
        value(os, in, "a1", r.a1);
        if constexpr (requires { r.a2; }) {
            value(os, in, "a2", r.a2);
        }
    } else if constexpr (requires { r.sections; }) {
        for (size_t i = 0; i < r.sections.size(); ++i) {
            os << indent << "section " << i << ":\n";
            gains(os, in, r.sections[i]);
        }
    } else if constexpr (requires { r.taps; r.b; }) {
        os << indent << "taps (" << r.taps << "):";
        for (size_t i = 0; i < r.taps && i < r.b.size(); ++i) {
            os << ' ' << exact(r.b[i]);
        }
        os << '\n';
    }
}

// ---- the loop -----------------------------------------------------------------------------

/** @brief Calls @p f with the options of @p opts that are not of the kind Require: the delays and the filter on the reading, which the plant and the margins take. */
template<typename F, typename... Opts>
decltype(auto) with_delays(const F& f, const Opts&... opts) {
    auto kept = std::tuple_cat([](const auto& o) {
        if constexpr (design::OptionOf<damp::remove_cvref_t<decltype(o)>, design::kind::Require>) {
            return std::tuple<>{};
        } else {
            return std::tuple<const damp::remove_cvref_t<decltype(o)>&>{o};
        }
    }(opts)...);
    return std::apply(f, kept);
}

/** @brief The eigenvalues of @p A, sorted by real part, then imaginary part, so the report reads the same each run. */
template<size_t N, typename T>
[[nodiscard]] std::vector<std::complex<double>> sorted_eigenvalues(const Matrix<N, N, T>& A) {
    std::vector<std::complex<double>> out;
    if constexpr (N > 0) {
        const auto e = analysis::poles(A);
        if (!e) {
            return out;
        }
        for (const auto& z : *e) {
            out.emplace_back(static_cast<double>(z.real()), static_cast<double>(z.imag()));
        }
    }
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.real() != b.real() ? a.real() < b.real() : a.imag() < b.imag(); });
    return out;
}

/** @brief The plant @p plant as a law of the period @p Ts closes on it: sampled, with its delays and the filter on its reading among @p delays; for a law without a period, the continuous plant as it is. */
template<typename P, typename T, typename... Opts>
[[nodiscard]] auto plant_in_loop(const P& plant, T Ts, const Opts&... delays) {
    auto out = design::detail::plant_at_inner_period(plant, Ts, delays...);
    if constexpr (sizeof...(Opts) == 0) {
        if (const auto& given = design::detail::plant_of(plant); Ts == T{0} && given.Ts == T{0}) {
            out.law = {.A = given.A, .B = given.B, .C = given.C, .D = given.D};
            out.status = design::DesignStatus::ok;
        }
    }
    return out;
}

/** @brief Calls @p f with the references of the law @p Law of the design @p R and the plant that it is closed on, as A, B, and the law's readings of the state: as design::loop_margins closes it, a state holds the command where a reading feeds it through. */
template<typename R, StateSpaceModel Law, StateSpaceModel Sys, typename F>
    requires damp::is_same_v<typename Sys::scalar, typename Law::scalar> && (Law::outputs == Sys::inputs)
auto with_loop(const Sys& sys, const F& f) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    constexpr size_t                              NR = design::detail::InnerLaw<R>::references;
    constexpr size_t                              NZ = Law::inputs - NR;
    const auto                                    readings = design::detail::loop_readings<R, NZ>(design::detail::without_noise(sys));
    constexpr damp::integral_constant<size_t, NR> references{};
    if (mat::all_of(readings.F, [](T v) { return v == T{0}; })) {
        return f(references, sys.A, sys.B, readings.S);
    }
    const auto held = design::detail::held_command_model(StateSpace<NX, NU, NZ, T>{.A = sys.A, .B = sys.B, .C = readings.S, .D = readings.F, .Ts = sys.Ts});
    return f(references, held.A, held.B, held.C);
}

/** @brief Writes @p M on one line, a row in each pair of brackets, to 9 significant digits. */
template<size_t R, size_t C, typename V>
void one_line(std::ostream& os, const std::string& indent, const std::string& name, const Matrix<R, C, V>& M) {
    os << indent << name << " = [";
    for (size_t i = 0; i < R; ++i) {
        os << (i == 0 ? "[" : ", [");
        for (size_t j = 0; j < C; ++j) {
            const auto v = static_cast<double>(M(i, j));
            char       buf[40]{};
            std::snprintf(buf, sizeof(buf), "%.9g", v == 0.0 ? 0.0 : v); // -0 reads as 0
            os << (j == 0 ? "" : ", ") << buf;
        }
        os << ']';
    }
    os << "]\n";
}

/** @brief The name of a design's status, as the enumerator is spelled. */
[[nodiscard]] inline const char* status_name(design::DesignStatus s) {
    switch (s) {
        case design::DesignStatus::ok: return "ok";
        case design::DesignStatus::not_stabilizable: return "not_stabilizable";
        case design::DesignStatus::not_detectable: return "not_detectable";
        case design::DesignStatus::not_converged: return "not_converged";
        case design::DesignStatus::singular: return "singular";
        case design::DesignStatus::bad_weights: return "bad_weights";
        case design::DesignStatus::not_placeable: return "not_placeable";
        case design::DesignStatus::invalid_sample_time: return "invalid_sample_time";
        case design::DesignStatus::invalid_parameter: return "invalid_parameter";
        case design::DesignStatus::bad_index_lists: return "bad_index_lists";
        case design::DesignStatus::not_at_rest: return "not_at_rest";
        case design::DesignStatus::output_offset: return "output_offset";
        case design::DesignStatus::non_finite_model: return "non_finite_model";
        case design::DesignStatus::margins_not_met: return "margins_not_met";
        case design::DesignStatus::not_schedulable: return "not_schedulable";
        case design::DesignStatus::bad_filter: return "bad_filter";
    }
    return "unknown";
}

/** @brief Writes the eigenvalues @p e and checks them against the stability boundary of @p domain: |z| < 1 discrete, Re s < 0 continuous. */
inline bool stable_poles(std::ostream& os, const std::string& indent, std::string_view what, const std::vector<std::complex<double>>& e, TimeDomain domain) {
    const bool discrete = domain == TimeDomain::discrete;
    os << indent << what << " (" << e.size() << "):\n";
    double worst = discrete ? 0.0 : -damp::numeric_limits<double>::max();
    for (const auto& z : e) {
        const double m = discrete ? std::abs(z) : z.real();
        worst = std::max(worst, m);
        os << indent << "    " << rounded(z) << (discrete ? "  |z| = " : "") << (discrete ? rounded(m) : "") << '\n';
    }
    return !e.empty() && worst < (discrete ? 1.0 : 0.0);
}

/** @brief The checks' lines, and whether every one passed. */
struct Checks {
    std::vector<std::string> lines{};      ///< One line per check, PASS or FAIL and what it checked
    bool                     passed{true}; ///< Every check passed

    /** @brief Records one check. */
    void add(bool pass, const std::string& what) {
        lines.push_back(std::string(pass ? "PASS " : "FAIL ") + what);
        passed = passed && pass;
    }

    /** @brief Records the checks of @p part, with @p name behind each. */
    void add_part(const Checks& part, const std::string& name) {
        for (const auto& line : part.lines) {
            add(line.rfind("PASS", 0) == 0, line.substr(5) + " (" + name + ")");
        }
    }
};

/** @brief Writes the margins @p m at each plant input, and checks them against @p req where one is given. */
template<size_t N, typename T>
void margins(std::ostream& os, const std::string& indent, const design::LoopMarginsResult<N, T>& m) {
    for (size_t i = 0; i < N; ++i) {
        const auto& c = m.channel[i];
        os << indent << "input " << i << ": gain margin " << rounded(c.gain_margin_db) << " dB rising, " << rounded(c.gain_reduction_margin_db)
           << " dB falling (at " << rounded(c.phase_crossover) << " rad/s); phase margin " << rounded(c.phase_margin) << " deg (at "
           << rounded(c.gain_crossover) << " rad/s); delay margin " << rounded(c.delay_margin) << " s\n";
        os << indent << "         Ms " << rounded(c.Ms) << " (at " << rounded(c.Ms_omega) << " rad/s); disk margin " << rounded(c.disk_margin) << " ("
           << rounded(c.disk_gain_margin_db) << " dB, " << rounded(c.disk_phase_margin) << " deg); bandwidth " << rounded(c.bandwidth) << " rad/s\n";
    }
}

/** @brief The Require @p req in words, the fields it asks for. */
inline std::string required(const design::Require& req) {
    std::string out;
    const auto  ask = [&](bool asked, const std::string& s) {
        if (asked) {
            out += (out.empty() ? "" : ", ") + s;
        }
    };
    ask(req.phase_margin > 0.0, "phase margin >= " + rounded(req.phase_margin) + " deg");
    ask(req.gain_margin_db > 0.0, "gain margin >= " + rounded(req.gain_margin_db) + " dB both ways");
    ask(req.delay_margin > 0.0, "delay margin >= " + rounded(req.delay_margin) + " s");
    ask(req.Ms < damp::numeric_limits<double>::max(), "Ms <= " + rounded(req.Ms));
    ask(req.disk_margin > 0.0, "disk margin >= " + rounded(req.disk_margin));
    return out.empty() ? "nothing" : out;
}

/** @brief Writes the loop of the law @p res on @p plant: its closed-loop poles and its margins, each checked, recomputed here rather than read from the result; returns the margins. */
template<typename R, typename P, typename... Opts>
auto closed_loop(std::ostream& os, const std::string& indent, Checks& checks, const R& res, const P& plant, const Opts&... opts) {
    const auto law = res.to_state_space();
    const auto domain = domain_of(law.Ts);
    const auto sampled = with_delays([&](const auto&... d) { return plant_in_loop(plant, law.Ts, d...); }, opts...);
    const auto e = with_loop<R, damp::remove_cvref_t<decltype(law)>>(sampled.law, [&](auto references, const auto& A, const auto& B, const auto& S) { return sorted_eigenvalues(closed_on<references.value>(A, B, S, law).A); });
    const bool stable = stable_poles(os, indent, "closed-loop poles on the plant", sampled.status == design::DesignStatus::ok ? e : std::vector<std::complex<double>>{}, domain);
    checks.add(stable, domain == TimeDomain::discrete ? "closed-loop poles inside the unit circle" : "closed-loop poles in the left half-plane");

    const auto m = with_delays([&](const auto&... d) { return design::loop_margins(plant, res, d...); }, opts...);
    if (!m.success) {
        os << indent << "margins: not computed (" << status_name(m.status) << ")\n";
    } else {
        os << indent << "margins at the plant's inputs, loop-at-a-time:\n";
        margins(os, indent + "  ", m);
        // For another tool to close again: tools/check_report.py
        with_loop<R, damp::remove_cvref_t<decltype(law)>>(sampled.law, [&](auto references, const auto& A, const auto& B, const auto& S) {
            using PlantA = damp::remove_cvref_t<decltype(A)>;
            using PlantB = damp::remove_cvref_t<decltype(B)>;
            constexpr Matrix<damp::remove_cvref_t<decltype(S)>::rows(), PlantB::cols(), typename PlantB::value_type> none{};
            os << indent << "this loop as matrices, at a period of " << rounded(static_cast<double>(law.Ts)) << " s:\n";
            one_line(os, indent + "  ", "plant [A B; C 0], states " + std::to_string(PlantA::rows()), vcat(hcat(A, B), hcat(S, none)));
            one_line(os, indent + "  ", "law [A B; C D], states " + std::to_string(damp::remove_cvref_t<decltype(law)>::states) + ", references " + std::to_string(references.value), vcat(hcat(law.A, law.B), hcat(law.C, law.D)));
        });
    }
    if constexpr (design::detail::option_count<design::kind::Require, Opts...> > 0) {
        const design::Require req = design::detail::the<design::kind::Require>(opts...);
        checks.add(m.meets(req), "margins meet Require: " + required(req));
    }
    return m;
}

/** @brief Writes the loop of the law @p res on @p plant (closed_loop), and checks the margins a design carries against it. */
template<typename R, typename P, typename... Opts>
void loop(std::ostream& os, const std::string& indent, Checks& checks, const R& res, const P& plant, const Opts&... opts) {
    const auto m = closed_loop(os, indent, checks, res, plant, opts...);
    if constexpr (requires { res.margins.phase_margin; }) {
        // The design computed its margins under constant evaluation, these at run time: the same to a part in 10⁶
        const auto& carried = res.margins;
        const auto  near = [](double a, double b) { return std::abs(a - b) <= 1e-6 * std::max({std::abs(a), std::abs(b), 1e-300}); };
        const bool  same = carried.success == m.success && near(carried.phase_margin, m.phase_margin) && near(carried.gain_margin_db, m.gain_margin_db)
                        && near(carried.gain_reduction_margin_db, m.gain_reduction_margin_db) && near(carried.delay_margin, m.delay_margin) && near(carried.Ms, m.Ms)
                        && near(carried.disk_margin, m.disk_margin);
        checks.add(same, "margins the design carries (its Require) agree with these, to a part in a million");
    }
}

/** @brief Writes the poles of a filter or an estimator of its own (no plant) and checks them. */
template<typename R>
void own_poles(std::ostream& os, const std::string& indent, Checks& checks, const R& res) {
    if constexpr (ObserverReport<R>) {
        const auto e = sorted_eigenvalues(Matrix<R::NX, R::NX, double>(damp::as<double>(res.sys.A - (res.L * res.sys.C))));
        checks.add(stable_poles(os, indent, "error poles, eig(A - L C)", e, TimeDomain::discrete), "error poles inside the unit circle");
    } else if constexpr (!LoopReport<R> && requires { res.to_state_space().A; }) {
        const auto sys = res.to_state_space();
        if constexpr (decltype(sys.A)::rows() > 0) { // a gain, such as an FIR of one tap, has no pole to check
            const auto e = sorted_eigenvalues(damp::as<double>(sys.A));
            checks.add(stable_poles(os, indent, "poles", e, TimeDomain::discrete), "poles inside the unit circle");
        }
    }
}

/** @brief The filter @p f with the model and the innovation gain of @p g, what its error poles and its law's loop read. */
template<typename Filter, typename Gains>
void take_filter(Filter& f, const Gains& g) {
    f.sys.A = g.model.A;
    f.sys.B = g.model.B;
    f.sys.C = g.model.C;
    f.sys.D = g.model.D;
    f.M = g.M;
    f.L = g.model.A * g.M;
}

/** @brief The design a schedule's law runs halfway between its points @p a and @p b: @p a with the two's gains blended, for its loop and its poles alone (an LQ design's S and e stay @p a 's). */
template<typename D>
[[nodiscard]] D halfway(const D& a, const D& b) {
    using Family = schedule_family<D>;
    using U = design::detail::design_scalar_t<D>;
    const auto g = Family::blend(Family::template gains_of<U>(a), Family::template gains_of<U>(b), U{0.5});
    D          out = a;
    if constexpr (ObserverReport<D>) {
        take_filter(out, g.filter);
    } else if constexpr (LqReport<D>) {
        out.K = g.K;
        if constexpr (D::kTarget) {
            out.target.target_y_ref = g.target_y_ref;
            out.target.target_d = g.target_d;
        }
        if constexpr (D::kEstimated) {
            take_filter(out.estimator, g.filter);
        }
    } else {
        out.gains = g.gains; // a PID's
    }
    return out;
}

/** @brief Writes the loop of @p res at @p p, between two points of a schedule, on the plant there (@p rest), or the poles of a filter's own, its checks with @p name behind each. */
template<typename R, typename U, typename... Rest>
void write_between(std::ostream& os, const std::string& indent, Checks& checks, const std::string& name, const R& res, U p, const Rest&... rest) {
    Checks inner{};
    os << indent << name << ", at " << exact(p) << ":\n";
    if constexpr (sizeof...(Rest) > 0 && LoopReport<R>) {
        [&](const auto& plant_at, const auto&... opts) { static_cast<void>(closed_loop(os, indent + "  ", inner, res, plant_at(p), opts...)); }(rest...);
    } else {
        own_poles(os, indent + "  ", inner, res);
    }
    checks.add_part(inner, name);
}

/** @brief The sample time the design deploys at, where it has one. */
template<typename R>
void sample_time(std::ostream& os, const std::string& indent, const R& r) {
    if constexpr (requires { r.Ts; }) {
        value(os, indent, "sample time [s]", r.Ts);
    } else if constexpr (requires { r.sys.Ts; }) {
        value(os, indent, "sample time [s]", r.sys.Ts);
    } else if constexpr (requires { r.to_state_space().Ts; }) {
        value(os, indent, "sample time [s]", r.to_state_space().Ts);
    }
}

/** @brief Writes the sizes of a design, those its family names. */
template<typename R>
void sizes(std::ostream& os, const std::string& indent, const R& /*r*/) {
    if constexpr (LqReport<R>) {
        os << indent << "sizes: states " << R::kStates << ", inputs " << R::kInputs << ", references " << R::kReferences << ", input delay states per input "
           << R::kInputDelays << ", integrators " << lq_design_of<R>::shape.ni << (R::kEstimated ? ", the state estimated by a filter" : ", the state measured")
           << '\n';
    } else if constexpr (ObserverReport<R>) {
        os << indent << "sizes: states " << R::NX << " (disturbances " << R::ND << "), inputs " << R::NU << ", readings " << R::NY << '\n';
    } else if constexpr (MpcReport<R>) {
        constexpr auto s = R::shape;
        os << indent << "sizes: states " << s.nx << ", inputs " << s.nu << ", outputs " << s.ny << ", references " << R::NZ << '\n';
    }
}

/** @brief The name of part @p i of a composite's design, as a reviewer finds it: the outer and the inner law, a law and its filter or its terms, or a channel. */
template<typename R>
[[nodiscard]] std::string part_name(size_t i) {
    if constexpr (requires(const R& r) { r.inner_ticks; }) {
        return i == 0 ? "outer law" : "inner law";
    } else if constexpr (requires(const R& r) { r.channels; }) {
        return "channel " + std::to_string(i);
    } else if constexpr (requires(const R& r) { r.terms; }) {
        return i == 0 ? "law" : "term " + std::to_string(i);
    } else {
        return i == 0 ? "law" : "filter";
    }
}

/** @brief Writes what a composite's design holds beside its parts: a gain, and the limits on the command it gives. */
template<typename R>
void composite_values(std::ostream& os, const std::string& indent, const R& r) {
    if constexpr (requires { r.references; }) {
        list(os, indent, "driven references", r.references, r.references.size());
    }
    if constexpr (requires { r.gain; }) {
        value(os, indent, "gain", r.gain);
    }
    if constexpr (requires { r.dc_gain; }) {
        value(os, indent, "filter's gain at DC", r.dc_gain);
    }
}

template<typename T, typename R, typename... Rest>
void write_one(std::ostream& os, const std::string& indent, Checks& checks, const R& res, const Rest&... rest);

/** @brief Writes the report of @p part, a design inside another, under @p heading, its checks among @p checks with @p name behind each. */
template<typename T, typename R, typename... Rest>
void write_part(std::ostream& os, const std::string& indent, Checks& checks, const std::string& heading, const std::string& name, const R& part, const Rest&... rest) {
    os << indent << heading << ":\n";
    if constexpr (damp::is_same_v<R, design::Through>) {
        os << indent << "  design::Through: no filter\n";
    } else {
        Checks inner{};
        write_one<T>(os, indent + "  ", inner, part, rest...);
        checks.add_part(inner, name);
    }
}

/** @brief Writes the report of @p res deployed in @p T, its loop on @p plant where one is given (Plant void: none). */
template<typename T, typename R, typename... Rest>
void write_one(std::ostream& os, const std::string& indent, Checks& checks, const R& res, const Rest&... rest) {
    const auto deployed = damp::as<T>(res);
    using D = damp::remove_cvref_t<decltype(deployed)>;
    const auto crc = law_crc_of<T>(res);
    char       hex[16]{};
    std::snprintf(hex, sizeof(hex), "0x%08X", static_cast<unsigned>(crc.value()));

    os << indent << "design: " << family(deployed) << '\n';
    os << indent << "status: " << status_name(res.status) << '\n';
    checks.add(res.success, "the design succeeded");
    sample_time(os, indent, deployed);
    sizes(os, indent, deployed);
    os << indent << "checksum: law_crc " << hex << " over " << crc.bytes << " bytes\n";

    if constexpr (ScheduleReport<D>) {
        if (deployed.hysteresis > 0) {
            value(os, indent, "switch hysteresis", deployed.hysteresis);
        }
        for (size_t i = 0; i < D::kPoints; ++i) {
            const std::string name = "point " + std::to_string(i);
            const std::string heading = name + " at " + exact(deployed.points(i, 0));
            if constexpr (sizeof...(Rest) > 0) {
                [&](const auto& plant_at, const auto&... opts) {
                    constexpr bool kFunction = requires { plant_at(res.points(i, 0)); };
                    static_assert(kFunction, "The report of a schedule takes the plant as the schedule's own design function does, a function of the scheduling variable: write_report<T>(os, name, table, plant_at, opts...).");
                    if constexpr (kFunction) {
                        write_part<T>(os, indent, checks, heading, name, res.designs[i], plant_at(res.points(i, 0)), opts...);
                    }
                }(rest...);
            } else {
                write_part<T>(os, indent, checks, heading, name, res.designs[i]);
            }
        }
        // Between its points: halfway, where a blend of two designs is furthest from both, or for a law that switches designs, each of the two as far as it runs
        if constexpr ((sizeof...(Rest) > 0 && LoopReport<damp::remove_cvref_t<decltype(res.designs[0])>>) || ObserverReport<damp::remove_cvref_t<decltype(res.designs[0])>>) {
            for (size_t i = 0; i + 1 < D::kPoints; ++i) {
                const std::string from = std::to_string(i);
                const std::string to = std::to_string(i + 1);
                const auto        middle = res.points(i) + ((res.points(i + 1) - res.points(i)) / 2);
                if constexpr (selected_design<damp::remove_cvref_t<decltype(res.designs[0])>>) {
                    write_between(os, indent, checks, "point " + from + "'s design where it gives way to point " + to + "'s", res.designs[i], middle + res.hysteresis, rest...);
                    write_between(os, indent, checks, "point " + to + "'s design where it gives way to point " + from + "'s", res.designs[i + 1], middle - res.hysteresis, rest...);
                } else {
                    write_between(os, indent, checks, "halfway between points " + from + " and " + to, halfway(res.designs[i], res.designs[i + 1]), middle, rest...);
                }
            }
        }
        return;
    } else if constexpr (ExplicitMpcReport<D>) {
        const auto& table = deployed.regions;
        size_t      facets = 0;
        for (size_t i = 0; i < table.regions; ++i) {
            facets += static_cast<size_t>(table.facet_count[i]);
        }
        os << indent << "table: " << table.regions << " regions, " << table.plane_count << " hyperplanes, " << facets << " facets\n";
        value(os, indent, "range of [x; u_prev; d; y_ref]", table.range);
        write_part<T>(os, indent, checks, "the online MPC it solves", "online", res.mpc, rest...);
        return;
    } else if constexpr (AdaptiveReport<D>) {
        write_part<T>(os, indent, checks, "the law on the first plant", "first plant", res.law, rest...);
        return;
    } else if constexpr (CompositeReport<D>) {
        composite_values(os, indent, deployed);
        [&]<size_t... I>(std::index_sequence<I...>) {
            (write_part<T>(os, indent, checks, part_name<R>(I), part_name<R>(I), res.template part<I>()), ...);
        }(std::make_index_sequence<R::parts>{});
    }
    gains(os, indent, deployed);
    if constexpr (requires { deployed.limits; }) {
        std::ostringstream lim;
        limits(lim, indent + "  ", deployed.limits);
        if (!lim.str().empty()) {
            os << indent << "limits:\n"
               << lim.str();
        }
    }
    if constexpr (requires { deployed.operating_point; }) {
        point(os, indent, deployed.operating_point);
    }
    if constexpr (sizeof...(Rest) > 0 && LoopReport<R>) {
        loop(os, indent, checks, res, rest...);
    } else {
        own_poles(os, indent, checks, res);
    }
}

} // namespace detail

/**
 * @brief Writes one law's design report: what was designed, its deployed values, its checksum, and
 *        checks of the result made here rather than read from it.
 *
 * A product lists the laws it deploys in one host program built beside its SIL, a call each, and
 * commits the program's output: a changed gain then shows up in review as a diff of that file.
 *
 * @code
 * std::ostringstream report;
 * bool ok = analysis::write_report<float>(report, "balance", kLqg, kUpright, design::Require{.phase_margin = 30});
 * ok = analysis::write_report<float>(report, "notch", kNotch) && ok;
 * ok = analysis::matches_golden(report.str(), "product_report.txt", std::cerr) && ok;
 * return ok ? 0 : 1;
 * @endcode
 *
 * For each law it writes:
 * - the design call's family and kind, its status, its sample time, and its sizes;
 * - its checksum, damp::law_crc<T>(res), the value the firmware computes from the same design;
 * - its values as the Law holds them in `T`, under the names an engineer knows: a PID's gains, an
 *   LQ law's K and its target's maps, a filter's model and gains, an MPC's QP sizes and its
 *   unconstrained law, a filter's coefficients, an observer's bandwidth and gains, an MHE's window,
 *   a PLL's phase loop, each point of a schedule, each part of a composite (a cascade's two laws, or
 *   a law and its prefilter), and an explicit MPC's table with the MPC it solves;
 * - its limits and its operating point;
 * - with a plant, for a linear law (design::pid, pr, lead_lag, adrc, smith_predictor,
 *   state_feedback, or mpc): the closed loop's poles on that plant at the law's period, and its
 *   margins (design::loop_margins); without one, a filter's or an estimator's own poles;
 * - under the margins, the loop that they are of as matrices, to nine digits: the plant at the law's period, and the law from
 *   [y_ref; what it reads] to u. `tools/check_report.py` reads them from the file and checks the poles and the margins in python-control;
 * - with a function that gives the plant at each value of the scheduling variable, for a schedule: the same at each of its points,
 *   and halfway between each two, with the gains the law blends there on the plant there. An MPC's law switches designs instead:
 *   each of the two is checked where it gives way to the other, its `SwitchHysteresis` included. A table of filters has the error
 *   poles at the same places, without a plant. Each check holds the variable still: how fast it may move is for the simulation;
 * - a line per check, PASS or FAIL: the design succeeded, the poles are inside the stability
 *   boundary, the margins meet the Require given here, and the margins a design given a Require
 *   carries agree with the ones computed here.
 *
 * A deployed value is written with as many significant digits as read back to the same number in
 * `T` (`%.9g` for a float, `%.17g` for a double): the text is exact, and it diffs by value, where a
 * hex-float would be exact but unreadable. A limit left out reads "unbounded". A pole or a margin,
 * which the host computes at run time and may round differently in its last bits, is written to six
 * significant digits. The order of the lines is fixed, and poles are sorted.
 *
 * A family the report does not name yet is written with its status, sample time, and checksum.
 *
 * @tparam T The scalar the Law ticks in, such as `float`
 * @param os   Where to write
 * @param name The law's name in the product, the report's heading
 * @param res  The design's result
 * @param rest Optional: the plant the law was designed on (a schedule's as a function of the scheduling variable), then design::Require and the design's
 *             InputDelay, OutputDelay, and MeasurementFilter
 * @return Whether every check passed.
 *
 * @note Compare with MATLAB®'s Simulink Report Generator, which writes a model's parameters to a
 *       document, and the IEC Certification Kit's checksums of a model and its generated code.
 * @see damp::law_crc, design::loop_margins, analysis::matches_golden
 * @see "Research on gain scheduling" (Rugh and Shamma, 2000), on what a loop checked at frozen values of the variable shows
 */
template<typename T, typename R, typename... Rest>
bool write_report(std::ostream& os, std::string_view name, const R& res, const Rest&... rest) {
    os << "law " << name << " (in " << (sizeof(T) == 4 ? "float" : "double") << ")\n";
    detail::Checks checks{};
    detail::write_one<T>(os, "  ", checks, res, rest...);
    os << "  checks:\n";
    for (const auto& line : checks.lines) {
        os << "    " << line << '\n';
    }
    os << '\n';
    return checks.passed;
}

/**
 * @brief Compares a report with its committed copy at @p path, line by line, a carriage return at
 *        the end of a line ignored, and writes the lines that differ to @p err.
 *
 * Run with `--write`, a product's report program rewrites its copy instead
 * (`std::ofstream(path, std::ios::binary) << report;`): the diff of that file is what review reads.
 *
 * @param report The report, as write_report wrote it
 * @param path   The committed copy
 * @param err    Where to write the differences, at most twenty lines of them
 * @return Whether the two are the same.
 */
inline bool matches_golden(const std::string& report, const std::string& path, std::ostream& err) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        err << "matches_golden: cannot read " << path << ": write it with the report program's --write\n";
        return false;
    }
    std::stringstream golden;
    golden << in.rdbuf();
    const auto lines = [](const std::string& s) {
        std::vector<std::string> out;
        std::istringstream       is(s);
        for (std::string line; std::getline(is, line);) {
            if (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            out.push_back(line);
        }
        return out;
    };
    const auto want = lines(golden.str());
    const auto got = lines(report);
    size_t     shown = 0;
    for (size_t i = 0; i < std::max(want.size(), got.size()) && shown < 20; ++i) {
        const std::string* w = i < want.size() ? &want[i] : nullptr;
        const std::string* g = i < got.size() ? &got[i] : nullptr;
        if (w == nullptr || g == nullptr || *w != *g) {
            err << path << ':' << (i + 1) << ":\n  committed: " << (w ? *w : "(none)") << "\n  now:       " << (g ? *g : "(none)") << '\n';
            ++shown;
        }
    }
    if (shown > 0) {
        err << "matches_golden: the report differs from " << path << ": review the change, then rewrite it with the report program's --write\n";
    }
    return shown == 0;
}

} // namespace damp::analysis
