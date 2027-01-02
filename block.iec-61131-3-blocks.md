# IEC 61131-3 blocks

Provides the IEC 61131-3 standard function blocks (latches, edge detectors, timers, counters, and selection functions) and the PLC data type names in `damp::plc`.

Header <damp/toolbox/iec61131.hpp>, Category Embedded toolbox

## Overview

Use these to port a PLC program, ladder logic or structured text, to C++ line for line. Each block has the standard's name, inputs, and outputs: `plc::TON` takes `IN` and a preset `PT` and has the outputs `Q` and `ET` as public members, as a PLC program reads them. In new code, the blocks of the Edges, latches, and timers page (`OnDelayTimer`, `Latch`, `RisingEdge`, …) do the same jobs with the delay set when the block is built and the state private.

The latches, the edges, `plc::TON`, `plc::TOF`, `plc::TP`, and `plc::TFF` are names over those blocks: each runs the same step, written once in toolbox/logic.hpp, on the standard's public members (`plc::TON` is `OnDelayTimer`'s step on `PT`, `Q`, and `ET`, `plc::SR` is `Latch`'s, and `plc::TFF` is `Toggle`'s), so the two sets agree scan for scan. Two differences are the standard's: a preset `PT` may change between scans, and `plc::F_TRIG` starts as if its input had been true, so a low input on the first scan gives an edge where `FallingEdge` gives none. The counters, `plc::BLINK`, `plc::DFF`, and `plc::DLATCH` are the standard's own: `Counter` neither counts to a preset `PV` nor takes a reset or a load.

Which block for which job: latches `plc::SR` (set wins) and `plc::RS` (reset wins); edges `plc::R_TRIG` and `plc::F_TRIG`; timers `plc::TON` (on delay), `plc::TOF` (off delay), `plc::TP` (pulse), and `plc::BLINK` (flasher); counters `plc::CTU`, `plc::CTD`, and `plc::CTUD`; flip-flops `plc::DFF`, `plc::DLATCH`, and `plc::TFF`; and the selection functions `plc::LIMIT`, `plc::SEL`, and `plc::MUX`.

The timers take the time since their last call, `ton(IN, dt)`, in the units of `PT`, so a scan of any period, or a jittery one, keeps their times. The PLC data types are names of C++ types: `plc::BOOL` is `bool`, `plc::INT` `int16_t`, `plc::DINT` `int32_t`, `plc::UDINT` `uint32_t`, `plc::REAL` `float`, `plc::LREAL` `double`, and so on for `SINT`, `LINT`, `BYTE`, `WORD`, `DWORD`, and the rest. Each block is `constexpr` and allocation-free.

#### Example

```cpp
// A pump that starts on a button, stops on a low level held for 5 s, and counts its starts
constexpr plc::REAL kScan = 0.01f; // [s]
plc::R_TRIG         start_pressed;
plc::TON            low_level_for{.PT = 5.0f};
plc::SR             run;
plc::CTU<plc::DINT> starts{.PV = 1000};

plc::BOOL scan(plc::BOOL start_button, plc::BOOL low_level) {
    const plc::BOOL start = start_pressed(start_button);
    run(start, low_level_for(low_level, kScan));
    starts(start, false);
    return run.Q1;
}
```

## plc::SR

Holds a bit that is set by S and cleared by R, with set dominant (the SR latch).

Per IEC 61131-3, SR is set-dominant: when S and R are both true, set wins and Q1 stays true.

```cpp
Q1 = S OR (Q1 AND NOT R)
```

`RS` is the reset-dominant latch.

| Field | Type | Meaning |
| --- | --- | --- |
| `Q1` | `bool` | Current state. |

- `operator()(S, R);`: Updates the latch with the set and reset inputs and returns its state.

```cpp
constexpr bool operator()(bool S, bool R);
```

| Argument | Meaning |
| --- | --- |
| `S` | Set input (dominant over R). |
| `R` | Reset input. |

Returns: Current state.

- `reset();`: Clears the latch to false.

```cpp
constexpr void reset();
```

## plc::RS

Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch).

Per IEC 61131-3, RS is reset-dominant: when R and S are both true, reset wins and Q1 is false.

```cpp
Q1 = NOT R AND (S OR Q1)
```

`SR` is the set-dominant latch.

| Field | Type | Meaning |
| --- | --- | --- |
| `Q1` | `bool` | Current state. |

- `operator()(R, S);`: Updates the latch with the reset and set inputs and returns its state.

```cpp
constexpr bool operator()(bool R, bool S);
```

| Argument | Meaning |
| --- | --- |
| `R` | Reset input (dominant over S). |
| `S` | Set input. |

Returns: Current state.

- `reset();`: Clears the latch to false.

```cpp
constexpr void reset();
```

## plc::R_TRIG

Detects a rising edge on its input (the R_TRIG block).

The output is true for one call after the input goes from false to true. The previous input starts false, so an input that is true on the first call gives an edge.

| Field | Type | Meaning |
| --- | --- | --- |
| `CLK` | `bool` | Clock input. |
| `Q` | `bool` | Output (true on rising edge). |

- `operator()(CLK_input);`: Updates the detector with the input and returns true on a rising edge.

```cpp
constexpr bool operator()(bool CLK_input);
```

| Argument | Meaning |
| --- | --- |
| `CLK_input` | Clock input. |

Returns: Edge detected.

- `reset();`: Clears the previous input and the output to false.

```cpp
constexpr void reset();
```

## plc::F_TRIG

Detects a falling edge on its input (the F_TRIG block).

The output is true for one call after the input goes from true to false. Per IEC 61131-3 the body is `Q := NOT CLK AND NOT M; M := NOT CLK`, with the internal memory `M` initialized to 0 on a cold restart. Because `M = NOT CLK_prev`, an `M` of 0 corresponds to a previous clock of 1 — so the standard's NOTE specifies that an F_TRIG whose CLK is FALSE produces `Q = 1` on its first execution after a cold restart. We store the previous raw clock in `CLK`, so it is initialized to `true` to reproduce that conforming cold-start behavior.

| Field | Type | Meaning |
| --- | --- | --- |
| `CLK` | `bool` | Previous clock state; init true so cold start matches IEC (M=0). |
| `Q` | `bool` | Output (true on falling edge). |

- `operator()(CLK_input);`: Updates the detector with the input and returns true on a falling edge.

```cpp
constexpr bool operator()(bool CLK_input);
```

| Argument | Meaning |
| --- | --- |
| `CLK_input` | Clock input. |

Returns: Edge detected.

- `reset();`: Restores the cold-start state: the previous input true and the output false.

```cpp
constexpr void reset();
```

## plc::TON

Delays the rising edge of a signal by a preset time (the TON on-delay timer).

The output Q becomes true once the input IN has been true for PT, and is false whenever IN is false. ET is the time IN has been true, and stops at PT.

| Field | Type | Meaning |
| --- | --- | --- |
| `PT` | `T` | Preset time. |
| `Q` | `bool` | Timer output. |
| `ET` | `T` | Elapsed time. |

- `operator()(IN, dt);`: Advances the timer by `dt` and returns the output.

```cpp
constexpr bool operator()(bool IN, T dt);
```

| Argument | Meaning |
| --- | --- |
| `IN` | Timer input. |
| `dt` | Time step. |

Returns: Timer output.

- `reset();`: Clears the output and the elapsed time.

```cpp
constexpr void reset();
```

## plc::TOF

Delays the falling edge of a signal by a preset time (the TOF off-delay timer).

The output Q is true while the input IN is true and stays true for PT after IN falls. ET runs only while Q is held after IN falls; it stays 0 at cold start and holds PT after expiry until IN rises again.

| Field | Type | Meaning |
| --- | --- | --- |
| `PT` | `T` | Preset time. |
| `Q` | `bool` | Timer output. |
| `ET` | `T` | Elapsed time. |

- `operator()(IN, dt);`: Advances the timer by `dt` and returns the output.

```cpp
constexpr bool operator()(bool IN, T dt);
```

| Argument | Meaning |
| --- | --- |
| `IN` | Timer input. |
| `dt` | Time step. |

Returns: Timer output.

- `reset();`: Clears the output and the elapsed time.

```cpp
constexpr void reset();
```

## plc::TP

Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer).

The pulse is not retriggerable: while it runs, the input is ignored. ET holds PT while IN stays true after the pulse, and returns to 0 once IN is false. It is `PulseTimer`'s step.

| Field | Type | Meaning |
| --- | --- | --- |
| `PT` | `T` | Pulse time. |
| `Q` | `bool` | Timer output. |
| `ET` | `T` | Elapsed time. |

- `operator()(IN, dt);`: Advances the timer by `dt` and returns the output.

```cpp
constexpr bool operator()(bool IN, T dt);
```

| Argument | Meaning |
| --- | --- |
| `IN` | Timer input (rising edge triggers pulse). |
| `dt` | Time step. |

Returns: Timer output.

- `reset();`: Clears the output, the elapsed time, and the remembered input.

```cpp
constexpr void reset();
```

## plc::CTU

Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter).

The output Q is true while CV ≥ PV. CV saturates at the largest value of T.

| Field | Type | Meaning |
| --- | --- | --- |
| `PV` | `T` | Preset value (count limit). |
| `CV` | `T` | Current value. |
| `Q` | `bool` | Counter output (CV >= PV). |
| `CU` | `bool` | Count up input (previous state). |

- `operator()(CU_input, R);`: Updates the counter and returns its output.

```cpp
constexpr bool operator()(bool CU_input, bool R);
```

| Argument | Meaning |
| --- | --- |
| `CU_input` | Count up input. |
| `R` | Reset input. |

Returns: Counter output.

- `reset();`: Sets the count to 0 and clears the remembered input.

```cpp
constexpr void reset();
```

## plc::CTD

Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter).

LD loads CV with PV. The output Q is true while CV ≤ 0, and CV stops at 0.

| Field | Type | Meaning |
| --- | --- | --- |
| `PV` | `T` | Preset value (load value). |
| `CV` | `T` | Current value. |
| `Q` | `bool` | Counter output (CV <= 0). |
| `CD` | `bool` | Count down input (previous state). |

- `operator()(CD_input, LD);`: Updates the counter and returns its output.

```cpp
constexpr bool operator()(bool CD_input, bool LD);
```

| Argument | Meaning |
| --- | --- |
| `CD_input` | Count down input. |
| `LD` | Load input. |

Returns: Counter output.

- `reset();`: Sets the count to 0 and clears the remembered input.

```cpp
constexpr void reset();
```

## plc::CTUD

Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter).

R sets CV to 0 and LD loads it with PV, R first. Simultaneous edges on CU and CD cancel. QU is true while CV ≥ PV and QD while CV ≤ 0.

| Field | Type | Meaning |
| --- | --- | --- |
| `PV` | `T` | Preset value (load value). |
| `CV` | `T` | Current value. |
| `QU` | `bool` | Up counter output (CV >= PV). |
| `QD` | `bool` | Down counter output (CV <= 0) - initially true since CV=0. |
| `CU` | `bool` | Count up input (previous state). |
| `CD` | `bool` | Count down input (previous state). |

- `operator()(CU_input, CD_input, R, LD);`: Updates the counter; the outputs are the members QU and QD.

```cpp
constexpr void operator()(bool CU_input, bool CD_input, bool R, bool LD);
```

| Argument | Meaning |
| --- | --- |
| `CU_input` | Count up input. |
| `CD_input` | Count down input. |
| `R` | Reset input. |
| `LD` | Load input. |

- `reset();`: Sets the count to 0 and clears the remembered inputs.

```cpp
constexpr void reset();
```

## plc::DFF

Captures a data bit on each rising edge of a clock and holds it (a D flip-flop).

Q holds the data input D as it was at the last rising edge of CLK.

| Field | Type | Meaning |
| --- | --- | --- |
| `Q` | `bool` | Stored output. |
| `CLK` | `bool` | Previous clock state. |

- `operator()(D, CLK_input);`: Updates the flip-flop and returns its output.

```cpp
constexpr bool operator()(bool D, bool CLK_input);
```

| Argument | Meaning |
| --- | --- |
| `D` | Data input (captured on rising CLK). |
| `CLK_input` | Clock input. |

Returns: Stored output Q.

- `reset();`: Clears the output and the remembered clock.

```cpp
constexpr void reset();
```

## plc::DLATCH

Passes a data bit through while enabled and holds it otherwise (a transparent D latch).

While the enable input E is true the latch is transparent (Q follows D); when E is false it holds the last value. Unlike `DFF` this is level- not edge-triggered.

| Field | Type | Meaning |
| --- | --- | --- |
| `Q` | `bool` | Stored / pass-through output. |

- `operator()(D, E);`: Updates the latch and returns its output.

```cpp
constexpr bool operator()(bool D, bool E);
```

| Argument | Meaning |
| --- | --- |
| `D` | Data input. |
| `E` | Enable (transparent while true, hold while false). |

Returns: Output Q.

- `reset();`: Clears the output.

```cpp
constexpr void reset();
```

## plc::TFF

Toggles its output on each rising edge of its input (a T flip-flop).

It divides a clock by two, or latches a button press on and off.

| Field | Type | Meaning |
| --- | --- | --- |
| `Q` | `bool` | Toggled output. |
| `T` | `bool` | Previous trigger state. |

- `operator()(T_input);`: Updates the flip-flop and returns its output.

```cpp
constexpr bool operator()(bool T_input);
```

| Argument | Meaning |
| --- | --- |
| `T_input` | Trigger input (Q toggles on its rising edge). |

Returns: Output Q.

- `reset();`: Clears the output and the remembered input.

```cpp
constexpr void reset();
```

## plc::BLINK

Generates a square wave while enabled, with separate on and off times (the BLINK flasher).

The duty cycle is set by the two times, for example for a status LED or an alarm cadence. The output is false and the phase restarts while disabled. The overshoot past each phase boundary carries into the next phase, so the average period is `time_on` + `time_off` even when dt does not divide them.

| Field | Type | Meaning |
| --- | --- | --- |
| `time_on` | `T` | Duration of the high phase [s]. |
| `time_off` | `T` | Duration of the low phase [s]. |
| `Q` | `bool` | Current output. |

- `BLINK();`: Constructs a flasher with both times 0.

```cpp
constexpr BLINK();
```

- `BLINK(t_on, t_off);`: Constructs a flasher from its two times.

```cpp
constexpr BLINK(T t_on, T t_off);
```

| Argument | Meaning |
| --- | --- |
| `t_on` | High duration [s]. |
| `t_off` | Low duration [s]. |

- `operator()(enable, dt);`: Advances the flasher by `dt` and returns the output.

```cpp
constexpr bool operator()(bool enable, T dt);
```

| Argument | Meaning |
| --- | --- |
| `enable` | Run while true; hold low and reset phase while false. |
| `dt` | Time step [s]. |

Returns: Output Q.

- `reset();`: Clears the output and restarts the phase.

```cpp
constexpr void reset();
```

## Functions

- `plc::LIMIT(mn, in, mx);`: Clamps `in` to [`mn`, `mx`] (the LIMIT selection function).

```cpp
template<typename T>
constexpr T LIMIT(T mn, T in, T mx);
```

Equivalent to `MIN(MAX(in, mn), mx)`. Argument order matches the standard: `LIMIT(MN, IN, MX)`.

- `plc::SEL(g, in0, in1);`: Selects `in1` if `g` is true, else `in0` (the SEL binary selection function).

```cpp
template<typename T>
constexpr T SEL(bool g, T in0, T in1);
```

- `plc::MUX(k, in0, ins...);`: Selects input `k` of N, counting from 0 (the MUX multiplexer function).

```cpp
template<typename T, typename... Ts>
constexpr T MUX(size_t k, T in0, Ts ins);
```

`MUX(K, IN0, IN1, …)` returns the Kth input. An out-of-range `k` selects IN0.

## Other names

| Name | What it is |
| --- | --- |
| `plc::BOOL` | Holds a Boolean, a `bool`. |
| `plc::BYTE` | Holds 8 bits, a `uint8_t`. |
| `plc::WORD` | Holds 16 bits, a `uint16_t`. |
| `plc::DWORD` | Holds 32 bits, a `uint32_t`. |
| `plc::LWORD` | Holds 64 bits, a `uint64_t`. |
| `plc::SINT` | Holds a signed 8-bit integer, an `int8_t`. |
| `plc::INT` | Holds a signed 16-bit integer, an `int16_t`. |
| `plc::DINT` | Holds a signed 32-bit integer, an `int32_t`. |
| `plc::LINT` | Holds a signed 64-bit integer, an `int64_t`. |
| `plc::USINT` | Holds an unsigned 8-bit integer, a `uint8_t`. |
| `plc::UINT` | Holds an unsigned 16-bit integer, a `uint16_t`. |
| `plc::UDINT` | Holds an unsigned 32-bit integer, a `uint32_t`. |
| `plc::ULINT` | Holds an unsigned 64-bit integer, a `uint64_t`. |
| `plc::REAL` | Holds a single-precision floating-point number, a `float`. |
| `plc::LREAL` | Holds a double-precision floating-point number, a `double`. |
| `plc::CHAR` | Holds a character, a `char`. |
| `plc::WCHAR` | Holds a wide character, a `wchar_t`. |
| `plc::STRING` | Points to a string of characters, a `char*`. |
| `plc::WSTRING` | Points to a string of wide characters, a `wchar_t*`. |

## See also

- `OnDelayTimer`, `Latch`, `RisingEdge`, `Toggle`, `Counter`
