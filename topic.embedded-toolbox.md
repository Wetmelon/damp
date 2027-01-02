# Embedded toolbox

The code around a controller: sensor scaling, lookup tables, thermistors, encoders, timers, and operator inputs.

## Overview

The toolbox is the small code around a control law: the reading that comes in from an ADC or an encoder, the bits of logic that decide when the law runs, and the command that goes out to a drive. Every block is in `control.hpp`, `constexpr`, and allocation-free, and runs in an interrupt handler. A block with state ticks with the time since its last call, `limiter(target, dt)` in seconds, so it keeps its times at any tick rate and through jitter; an input channel ticks with its raw reading, `input.step(raw)`.

A signal goes through the pages in order. Read and validate: `io::AnalogInput` checks the raw reading for a broken wire on a 4-20 mA or a 0.5-4.5 V sensor (`RangeMonitor`), then scales it. Scale: `AffineCal` and `two_point_cal` for a straight line, `LUT1D` for a curve given as a table, and `Thermistor` for an NTC.

Shape: `deadband` and `expo` on an operator's stick, `SlewLimiter` on a setpoint that must ramp, and `Hysteresis` on a threshold that must not chatter. Decide: `Debounce` on a switch, `OnDelayTimer` on a fault that counts once it has lasted, `Latch` on a trip that holds until reset, and `Periodic` and `Timeout` for tasks and watchdogs. Out: `ServoBank` turns a planner's joint-unit motion into a drive's position, speed, and torque setpoints.

The `plc::` blocks (`plc::TON`, `plc::SR`, `plc::R_TRIG`, and the rest) have IEC 61131-3's names and public outputs (`.Q`, `.ET`), and their latches, edges, and timers run the logic blocks' own steps: use them to port ladder logic or structured text line for line, and the `damp::` blocks in new code. An encoder's signals become a position on the Encoder decoding page (quadrature counts, a resolver or a sin/cos encoder, a single-turn absolute encoder), which `EncoderTracker` turns into a position and a speed.

`Bounds`, the box of every limit in the library, whose `saturate(x)` clamps a vector into it channel by channel, is on Laws and limits.

## Example

```cpp
// A heater's tick at 1 kHz: a setpoint knob on a 4-20 mA loop, a run switch, and a PI law on
// the measured temperature, whose command is a duty cycle
constexpr double kTs = 1e-3;                    // [s]
constexpr float  kDt = static_cast<float>(kTs); // the same period, for the blocks' ticks

// Read and validate: 4-20 mA on a 150 Ω shunt into a 12-bit ADC at 3.3 V reads 0 to 100 °C,
// and below 3.6 mA or above 21 mA is a broken wire (NAMUR NE43)
constexpr float        kCountsPerMilliamp = 150.0f * 4095.0f / 3300.0f;
constexpr float        kLo = 4.0f * kCountsPerMilliamp;
constexpr float        kHi = 20.0f * kCountsPerMilliamp;
io::AnalogInput<float> knob{
    two_point_cal(kLo, 0.0f, kHi, 100.0f),
    RangeMonitor<float>{{
        .valid = {.lower = kLo, .upper = kHi},
        .fault = {.lower = 3.6f * kCountsPerMilliamp, .upper = 21.0f * kCountsPerMilliamp},
    }}
};

// Decide: the switch counts once it has held for 50 ms, and a broken wire once it has for 0.1 s
Debounce<float>     run_switch{0.05f};
OnDelayTimer<float> wire_fault_for{0.1f};

// Shape: the setpoint moves at 2 °C/s at most, so a turn of the knob does not kick the law
SlewLimiter<float> setpoint_ramp{2.0f};

// The law: a PI on the temperature, its duty cycle within [0, 1]
constinit PIDController pid{
    design::pid(design::Parallel{.Kp = 0.08, .Ki = 0.02}, kTs, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}})
        .as<float>()
};

float heater_duty(uint16_t adc_counts, bool switch_pin, float temp_c) { // each tick
    const float knob_c = knob.step(static_cast<float>(adc_counts));
    const bool  switch_on = run_switch(switch_pin, kDt);
    const bool  wire_broken = wire_fault_for(knob.faulted(), kDt);
    const bool  run = switch_on && !wire_broken;
    const float setpoint = setpoint_ramp(run ? knob_c : temp_c, kDt); // off, it follows the plant
    if (!run) {
        pid.track(0.0f, setpoint, temp_c); // off, the law follows too: it starts without a bump
        return 0.0f;
    }
    return pid.step(setpoint, temp_c);
}
```

## Blocks

| Block | What it does |
| --- | --- |
| Signal conditioning | Shapes command and feedback signals with dead zones, inverse dead zones, an expo curve, a slew-rate limiter, a hysteresis comparator, and an analog range monitor. |
| Scaling | Converts a raw reading to an engineering value with linear interpolation, range rescaling, an affine calibration, and a polynomial evaluation. |
| Lookup tables | Interpolates fixed-size breakpoint tables in one, two, and three dimensions, and adapts the cell values of a table online. |
| Edges, latches, and timers | Provides edge detectors, set and reset latches, on-delay, off-delay, and pulse timers, a debounce, a toggle, and an up/down counter as blocks whose call returns their output. Provides non-blocking software timers: a stopwatch, a one-shot timeout, and a periodic trigger. |
| IEC 61131-3 blocks | Provides the IEC 61131-3 standard function blocks (latches, edge detectors, timers, counters, and selection functions) and the PLC data type names in `damp::plc`. |
| Analog inputs and operator controls | Reads analog inputs, operator sticks, and push-buttons, and mixes stick commands into drive outputs, in `damp::io`. |
| Actuators | Converts a trajectory's joint-unit motion into the position, velocity, and torque setpoints of a servo drive. |
| Thermistors | Converts the resistance of an NTC thermistor to a temperature, with coefficients fitted from a Beta model or three calibration points. |
| Encoder decoding | Decodes the A and B channels of an incremental encoder into a position, and takes the difference of two counter readings across a wrap. Decodes the sine and cosine channels of a resolver, a sin/cos encoder, or a linear scale into a position. Unwraps the readings of a single-turn or single-period absolute sensor into an exact position over any number of periods. Rejects bad encoder readings before they reach an `EncoderTracker`. Represents the position of a rotary or linear axis as an exact count with its own scale. |

## More functions

| Function | What it does |
| --- | --- |
| `steinhart_hart` | Designs the Steinhart-Hart coefficients of an NTC thermistor from three (resistance, temperature) measurements, an accurate fit across a wide range. |
| `thermistor_beta` | Designs the Steinhart-Hart coefficients of an NTC thermistor from its Beta model, which takes one calibration point and the material constant β. |

## Specs

| Spec | What it does |
| --- | --- |
| `ThermistorPoint` | Holds a measured point of a thermistor: its resistance at a temperature. |

Its designs take others too, which several topics share: they are under options and specs.
