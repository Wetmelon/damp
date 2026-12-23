// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file iec61131.hpp
 * @brief Provides the IEC 61131-3 standard function blocks (latches, edge detectors, timers, counters, and selection functions) and the PLC data type names in `damp::plc`.
 *
 * Use these to port a PLC program, ladder logic or structured text, to C++ line for
 * line. Each block has the standard's name, inputs, and outputs: `plc::TON` takes `IN`
 * and a preset `PT` and has the outputs `Q` and `ET` as public members, as a PLC
 * program reads them. In new code, the blocks of the Edges, latches, and timers page
 * (`OnDelayTimer`, `Latch`, `RisingEdge`, …) do the same jobs with the delay set when
 * the block is built and the state private.
 *
 * The latches, the edges, `plc::TON`, `plc::TOF`, `plc::TP`, and `plc::TFF` are names
 * over those blocks: each runs the same step, written once in toolbox/logic.hpp, on the
 * standard's public members (`plc::TON` is `OnDelayTimer`'s step on `PT`, `Q`, and
 * `ET`, `plc::SR` is `Latch`'s, and `plc::TFF` is `Toggle`'s), so the two sets agree
 * scan for scan. Two differences are the standard's: a preset `PT` may change between
 * scans, and `plc::F_TRIG` starts as if its input had been true, so a low input on the
 * first scan gives an edge where `FallingEdge` gives none. The counters, `plc::BLINK`,
 * `plc::DFF`, and `plc::DLATCH` are the standard's own: `Counter` neither counts to a
 * preset `PV` nor takes a reset or a load.
 *
 * Which block for which job: latches `plc::SR` (set wins) and `plc::RS` (reset wins);
 * edges `plc::R_TRIG` and `plc::F_TRIG`; timers `plc::TON` (on delay), `plc::TOF` (off
 * delay), `plc::TP` (pulse), and `plc::BLINK` (flasher); counters `plc::CTU`, `plc::CTD`,
 * and `plc::CTUD`; flip-flops `plc::DFF`, `plc::DLATCH`, and `plc::TFF`; and the
 * selection functions `plc::LIMIT`, `plc::SEL`, and `plc::MUX`.
 *
 * The timers take the time since their last call, `ton(IN, dt)`, in the units of `PT`,
 * so a scan of any period, or a jittery one, keeps their times. The PLC data types are
 * names of C++ types: `plc::BOOL` is `bool`, `plc::INT` `int16_t`, `plc::DINT`
 * `int32_t`, `plc::UDINT` `uint32_t`, `plc::REAL` `float`, `plc::LREAL` `double`, and
 * so on for `SINT`, `LINT`, `BYTE`, `WORD`, `DWORD`, and the rest. Each block is
 * `constexpr` and allocation-free.
 *
 * @par Example
 * @code
 * // A pump that starts on a button, stops on a low level held for 5 s, and counts its starts
 * constexpr plc::REAL kScan = 0.01f; // [s]
 * plc::R_TRIG         start_pressed;
 * plc::TON            low_level_for{.PT = 5.0f};
 * plc::SR             run;
 * plc::CTU<plc::DINT> starts{.PV = 1000};
 *
 * plc::BOOL scan(plc::BOOL start_button, plc::BOOL low_level) {
 *     const plc::BOOL start = start_pressed(start_button);
 *     run(start, low_level_for(low_level, kScan));
 *     starts(start, false);
 *     return run.Q1;
 * }
 * @endcode
 *
 * @see OnDelayTimer, Latch, RisingEdge, Toggle, Counter
 */


#include "damp/backend.hpp"
#include "damp/toolbox/logic.hpp"  // the steps of the latches, edges, and timers
#include "damp/toolbox/timing.hpp" // detail::timer_reached

namespace damp::plc {

/** @brief Holds a Boolean, a `bool`. */
typedef bool BOOL;
/** @brief Holds 8 bits, a `uint8_t`. */
typedef uint8_t BYTE;
/** @brief Holds 16 bits, a `uint16_t`. */
typedef uint16_t WORD;
/** @brief Holds 32 bits, a `uint32_t`. */
typedef uint32_t DWORD;
/** @brief Holds 64 bits, a `uint64_t`. */
typedef uint64_t LWORD;

/** @brief Holds a signed 8-bit integer, an `int8_t`. */
typedef int8_t SINT;
/** @brief Holds a signed 16-bit integer, an `int16_t`. */
typedef int16_t INT;
/** @brief Holds a signed 32-bit integer, an `int32_t`. */
typedef int32_t DINT;
/** @brief Holds a signed 64-bit integer, an `int64_t`. */
typedef int64_t LINT;

/** @brief Holds an unsigned 8-bit integer, a `uint8_t`. */
typedef uint8_t USINT;
/** @brief Holds an unsigned 16-bit integer, a `uint16_t`. */
typedef uint16_t UINT;
/** @brief Holds an unsigned 32-bit integer, a `uint32_t`. */
typedef uint32_t UDINT;
/** @brief Holds an unsigned 64-bit integer, a `uint64_t`. */
typedef uint64_t ULINT;
/** @brief Holds a single-precision floating-point number, a `float`. */
typedef float REAL;
/** @brief Holds a double-precision floating-point number, a `double`. */
typedef double LREAL;

/** @brief Holds a character, a `char`. */
typedef char CHAR;
/** @brief Holds a wide character, a `wchar_t`. */
typedef wchar_t WCHAR;
/** @brief Points to a string of characters, a `char*`. */
typedef char* STRING;
/** @brief Points to a string of wide characters, a `wchar_t*`. */
typedef wchar_t* WSTRING;

/**
 * @defgroup iec61131 IEC61131-3 Functions
 * @brief Allocation-free function blocks of IEC 61131-3 (TON, TOF, CTU, CTD, and others)
 *
 * The standard function blocks used in industrial control, in `damp::plc`.
 */

/**
 * @brief Holds a bit that is set by S and cleared by R, with set dominant (the SR latch).
 *
 * Per IEC 61131-3, SR is set-dominant: when S and R are both true, set wins and Q1
 * stays true.
 *
 *     Q1 = S OR (Q1 AND NOT R)
 *
 * @ref RS is the reset-dominant latch.
 */
struct SR {
    bool Q1{false}; ///< Current state

    /**
     * @brief Updates the latch with the set and reset inputs and returns its state.
     * @param S Set input (dominant over R)
     * @param R Reset input
     * @return Current state
     */
    constexpr bool operator()(bool S, bool R) {
        Q1 = detail::latch_step<Dominant::set>(Q1, S, R);
        return Q1;
    }

    /** @brief Clears the latch to false. */
    constexpr void reset() { Q1 = false; }
};

/**
 * @brief Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch).
 *
 * Per IEC 61131-3, RS is reset-dominant: when R and S are both true, reset wins and
 * Q1 is false.
 *
 *     Q1 = NOT R AND (S OR Q1)
 *
 * @ref SR is the set-dominant latch.
 */
struct RS {
    bool Q1{false}; ///< Current state

    /**
     * @brief Updates the latch with the reset and set inputs and returns its state.
     * @param R Reset input (dominant over S)
     * @param S Set input
     * @return Current state
     */
    constexpr bool operator()(bool R, bool S) {
        Q1 = detail::latch_step<Dominant::reset>(Q1, S, R);
        return Q1;
    }

    /** @brief Clears the latch to false. */
    constexpr void reset() { Q1 = false; }
};

/**
 * @brief Detects a rising edge on its input (the R_TRIG block).
 *
 * The output is true for one call after the input goes from false to true. The
 * previous input starts false, so an input that is true on the first call gives an edge.
 */
struct R_TRIG {
    bool CLK{false}; ///< Clock input
    bool Q{false};   ///< Output (true on rising edge)

    /**
     * @brief Updates the detector with the input and returns true on a rising edge.
     * @param CLK_input Clock input
     * @return Edge detected
     */
    constexpr bool operator()(bool CLK_input) {
        Q = detail::rising_edge(CLK, CLK_input);
        return Q;
    }

    /** @brief Clears the previous input and the output to false. */
    constexpr void reset() {
        CLK = false;
        Q = false;
    }
};

/**
 * @brief Detects a falling edge on its input (the F_TRIG block).
 *
 * The output is true for one call after the input goes from true to false. Per IEC 61131-3 the body is
 * `Q := NOT CLK AND NOT M; M := NOT CLK`, with the internal memory `M`
 * initialized to 0 on a cold restart. Because `M = NOT CLK_prev`, an `M` of 0
 * corresponds to a *previous* clock of 1 — so the standard's NOTE specifies that
 * an F_TRIG whose CLK is FALSE produces `Q = 1` on its first execution after a
 * cold restart. We store the previous raw clock in `CLK`, so it is initialized
 * to `true` to reproduce that conforming cold-start behavior.
 */
struct F_TRIG {
    bool CLK{true}; ///< Previous clock state; init true so cold start matches IEC (M=0).
    bool Q{false};  ///< Output (true on falling edge)

    /**
     * @brief Updates the detector with the input and returns true on a falling edge.
     * @param CLK_input Clock input
     * @return Edge detected
     */
    constexpr bool operator()(bool CLK_input) {
        Q = detail::falling_edge(CLK, CLK_input);
        return Q;
    }

    /** @brief Restores the cold-start state: the previous input true and the output false. */
    constexpr void reset() {
        CLK = true;
        Q = false;
    }
};

/**
 * @brief Delays the rising edge of a signal by a preset time (the TON on-delay timer).
 *
 * The output Q becomes true once the input IN has been true for PT, and is false
 * whenever IN is false. ET is the time IN has been true, and stops at PT.
 */
template<typename T = float>
class TON {
public:
    T    PT{0};    ///< Preset time
    bool Q{false}; ///< Timer output
    T    ET{0};    ///< Elapsed time

    /**
     * @brief Advances the timer by @p dt and returns the output.
     * @param IN Timer input
     * @param dt Time step
     * @return Timer output
     */
    constexpr bool operator()(bool IN, T dt) { return detail::on_delay_step(IN, dt, PT, ET, Q); }

    /** @brief Clears the output and the elapsed time. */
    constexpr void reset() {
        Q = false;
        ET = 0;
    }
};

/**
 * @brief Delays the falling edge of a signal by a preset time (the TOF off-delay timer).
 *
 * The output Q is true while the input IN is true and stays true for PT after IN falls. ET runs only
 * while Q is held after IN falls; it stays 0 at cold start and holds PT after
 * expiry until IN rises again.
 */
template<typename T = float>
class TOF {
public:
    T    PT{0};    ///< Preset time
    bool Q{false}; ///< Timer output
    T    ET{0};    ///< Elapsed time

    /**
     * @brief Advances the timer by @p dt and returns the output.
     * @param IN Timer input
     * @param dt Time step
     * @return Timer output
     */
    constexpr bool operator()(bool IN, T dt) { return detail::off_delay_step(IN, dt, PT, ET, Q); }

    /** @brief Clears the output and the elapsed time. */
    constexpr void reset() {
        Q = false;
        ET = 0;
    }
};

/**
 * @brief Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer).
 *
 * The pulse is not retriggerable: while it runs, the input is ignored. ET holds PT
 * while IN stays true after the pulse, and returns to 0 once IN is false. It is
 * `PulseTimer`'s step.
 */
template<typename T = float>
class TP {
public:
    T    PT{0};    ///< Pulse time
    bool Q{false}; ///< Timer output
    T    ET{0};    ///< Elapsed time

    /**
     * @brief Advances the timer by @p dt and returns the output.
     * @param IN Timer input (rising edge triggers pulse)
     * @param dt Time step
     * @return Timer output
     */
    constexpr bool operator()(bool IN, T dt) { return detail::pulse_step(IN, dt, PT, ET, Q, prev_IN); }

    /** @brief Clears the output, the elapsed time, and the remembered input. */
    constexpr void reset() {
        Q = false;
        ET = 0;
        prev_IN = false;
    }

private:
    bool prev_IN{false}; ///< Previous input state
};

/**
 * @brief Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter).
 *
 * The output Q is true while CV ≥ PV. CV saturates at the largest value of T.
 */
template<typename T = uint32_t>
class CTU {
public:
    T    PV{0};     ///< Preset value (count limit)
    T    CV{0};     ///< Current value
    bool Q{false};  ///< Counter output (CV >= PV)
    bool CU{false}; ///< Count up input (previous state)

    /**
     * @brief Updates the counter and returns its output.
     * @param CU_input Count up input
     * @param R Reset input
     * @return Counter output
     */
    constexpr bool operator()(bool CU_input, bool R) {
        const bool cu_edge = detail::rising_edge(CU, CU_input);
        if (R) {
            CV = 0;
        } else if (cu_edge && CV < damp::numeric_limits<T>::max()) {
            ++CV; // saturating at the type max (no overflow)
        }
        Q = (CV >= PV); // per IEC, Q is evaluated every invocation
        return Q;
    }

    /** @brief Sets the count to 0 and clears the remembered input. */
    constexpr void reset() {
        CV = 0;
        Q = (CV >= PV);
        CU = false;
    }
};

/**
 * @brief Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter).
 *
 * LD loads CV with PV. The output Q is true while CV ≤ 0, and CV stops at 0.
 */
template<typename T = uint32_t>
class CTD {
public:
    T    PV{0};     ///< Preset value (load value)
    T    CV{0};     ///< Current value
    bool Q{false};  ///< Counter output (CV <= 0)
    bool CD{false}; ///< Count down input (previous state)

    /**
     * @brief Updates the counter and returns its output.
     * @param CD_input Count down input
     * @param LD Load input
     * @return Counter output
     */
    constexpr bool operator()(bool CD_input, bool LD) {
        const bool cd_edge = detail::rising_edge(CD, CD_input);
        if (LD) {
            CV = PV;
        } else if (cd_edge && CV > 0) {
            --CV; // floored at 0 (PVmin); no unsigned wrap
        }
        Q = (CV <= 0); // per IEC, evaluated every invocation: a signed CV loaded with a PV below 0 is due too
        return Q;
    }

    /** @brief Sets the count to 0 and clears the remembered input. */
    constexpr void reset() {
        CV = 0;
        Q = true; // CV == 0
        CD = false;
    }
};

/**
 * @brief Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter).
 *
 * R sets CV to 0 and LD loads it with PV, R first. Simultaneous edges on CU and CD
 * cancel. QU is true while CV ≥ PV and QD while CV ≤ 0.
 */
template<typename T = uint32_t>
class CTUD {
public:
    T    PV{0};     ///< Preset value (load value)
    T    CV{0};     ///< Current value
    bool QU{false}; ///< Up counter output (CV >= PV)
    bool QD{true};  ///< Down counter output (CV <= 0) - initially true since CV=0
    bool CU{false}; ///< Count up input (previous state)
    bool CD{false}; ///< Count down input (previous state)

    /**
     * @brief Updates the counter; the outputs are the members QU and QD.
     * @param CU_input Count up input
     * @param CD_input Count down input
     * @param R Reset input
     * @param LD Load input
     */
    constexpr void operator()(bool CU_input, bool CD_input, bool R, bool LD) {
        const bool cu_edge = detail::rising_edge(CU, CU_input);
        const bool cd_edge = detail::rising_edge(CD, CD_input);

        if (R) {
            CV = 0;
        } else if (LD) {
            CV = PV;
        } else if (!(cu_edge && cd_edge)) {
            // Per IEC, simultaneous up/down edges cancel (do nothing); otherwise
            // up takes priority (ELSIF), each saturating at its limit (no wrap).
            if (cu_edge && CV < damp::numeric_limits<T>::max()) {
                ++CV;
            } else if (cd_edge && CV > 0) {
                --CV;
            }
        }

        QU = (CV >= PV); // per IEC, outputs are evaluated every invocation
        QD = (CV <= 0);
    }

    /** @brief Sets the count to 0 and clears the remembered inputs. */
    constexpr void reset() {
        CV = 0;
        QU = (CV >= PV);
        QD = true; // CV == 0
        CU = CD = false;
    }
};

/**
 * @brief Captures a data bit on each rising edge of a clock and holds it (a D flip-flop).
 *
 * Q holds the data input D as it was at the last rising edge of CLK.
 */
struct DFF {
    bool Q{false};   ///< Stored output
    bool CLK{false}; ///< Previous clock state

    /**
     * @brief Updates the flip-flop and returns its output.
     * @param D   Data input (captured on rising CLK).
     * @param CLK_input Clock input.
     * @return Stored output Q.
     */
    constexpr bool operator()(bool D, bool CLK_input) {
        if (detail::rising_edge(CLK, CLK_input)) {
            Q = D;
        }
        return Q;
    }

    /** @brief Clears the output and the remembered clock. */
    constexpr void reset() {
        Q = false;
        CLK = false;
    }
};

/**
 * @brief Passes a data bit through while enabled and holds it otherwise (a transparent D latch).
 *
 * While the enable input E is true the latch is transparent (Q follows D); when
 * E is false it holds the last value. Unlike @ref DFF this is level- not
 * edge-triggered.
 */
struct DLATCH {
    bool Q{false}; ///< Stored / pass-through output

    /**
     * @brief Updates the latch and returns its output.
     * @param D Data input.
     * @param E Enable (transparent while true, hold while false).
     * @return Output Q.
     */
    constexpr bool operator()(bool D, bool E) {
        if (E) {
            Q = D;
        }
        return Q;
    }

    /** @brief Clears the output. */
    constexpr void reset() { Q = false; }
};

/**
 * @brief Toggles its output on each rising edge of its input (a T flip-flop).
 *
 * It divides a clock by two, or latches a button press on and off.
 */
struct TFF {
    bool Q{false}; ///< Toggled output
    bool T{false}; ///< Previous trigger state

    /**
     * @brief Updates the flip-flop and returns its output.
     * @param T_input Trigger input (Q toggles on its rising edge).
     * @return Output Q.
     */
    constexpr bool operator()(bool T_input) {
        Q = (Q != detail::rising_edge(T, T_input));
        return Q;
    }

    /** @brief Clears the output and the remembered input. */
    constexpr void reset() {
        Q = false;
        T = false;
    }
};

/**
 * @brief Generates a square wave while enabled, with separate on and off times (the BLINK flasher).
 *
 * The duty cycle is set by the two times, for example for a status LED or an alarm
 * cadence. The output is false and the phase restarts while disabled. The
 * overshoot past each phase boundary carries into the next phase, so the
 * average period is time_on + time_off even when dt does not divide them.
 *
 * @tparam T Time scalar type (default: float).
 */
template<typename T = float>
class BLINK {
public:
    T    time_on{0};  ///< Duration of the high phase [s].
    T    time_off{0}; ///< Duration of the low phase [s].
    bool Q{false};    ///< Current output.

    /** @brief Constructs a flasher with both times 0. */
    constexpr BLINK() = default;

    /**
     * @brief Constructs a flasher from its two times.
     * @param t_on  High duration [s].
     * @param t_off Low duration [s].
     */
    constexpr BLINK(T t_on, T t_off) : time_on(t_on), time_off(t_off) {}

    /**
     * @brief Advances the flasher by @p dt and returns the output.
     * @param enable Run while true; hold low and reset phase while false.
     * @param dt     Time step [s].
     * @return Output Q.
     */
    constexpr bool operator()(bool enable, T dt) {
        if (!enable) {
            Q = false;
            elapsed_ = T{0};
            return Q;
        }
        elapsed_ += dt;
        const T phase_time = Q ? time_on : time_off;
        if (detail::timer_reached(elapsed_, phase_time)) {
            Q = !Q;
            // Carry the overshoot, bounded by the next phase so a zero-length
            // phase cannot make it grow without limit.
            const T next_phase = Q ? time_on : time_off;
            elapsed_ = damp::min(elapsed_ - phase_time, next_phase);
        }
        return Q;
    }

    /** @brief Clears the output and restarts the phase. */
    constexpr void reset() {
        Q = false;
        elapsed_ = T{0};
    }

private:
    T elapsed_{0};
};

/**
 * @brief Clamps @p in to [@p mn, @p mx] (the LIMIT selection function).
 *
 * Equivalent to `MIN(MAX(in, mn), mx)`. Argument order matches the standard:
 * `LIMIT(MN, IN, MX)`.
 */
template<typename T>
[[nodiscard]] constexpr T LIMIT(T mn, T in, T mx) {
    return damp::min(damp::max(in, mn), mx);
}

/**
 * @brief Selects @p in1 if @p g is true, else @p in0 (the SEL binary selection function).
 */
template<typename T>
[[nodiscard]] constexpr T SEL(bool g, T in0, T in1) {
    return g ? in1 : in0;
}

/**
 * @brief Selects input @p k of N, counting from 0 (the MUX multiplexer function).
 *
 * `MUX(K, IN0, IN1, …)` returns the Kth input. An out-of-range @p k selects IN0.
 */
template<typename T, typename... Ts>
[[nodiscard]] constexpr T MUX(size_t k, T in0, Ts... ins) {
    const T arr[] = {in0, static_cast<T>(ins)...};
    return arr[k < (sizeof...(ins) + 1) ? k : 0];
}

} // namespace damp::plc