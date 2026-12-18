# Toolbox

Signal conditioning, scaling, lookup tables, timers and logic, operator inputs, thermistors, and encoder decoding.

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
| Bounds | Holds the closed-interval limits of a state, output, or input vector, one interval per channel. |
| Encoder decoding | Decodes the A and B channels of an incremental encoder into a position, and takes the difference of two counter readings across a wrap. Decodes the sine and cosine channels of a resolver, a sin/cos encoder, or a linear scale into a position. Unwraps the readings of a single-turn or single-period absolute sensor into an exact position over any number of periods. Rejects bad encoder readings before they reach an `EncoderTracker`. Represents the position of a rotary or linear axis as an exact count with its own scale. |
| Trajectory types | Defines the value types that describe a motion profile: its kinematic limits, its position, velocity, and acceleration at a time, and the derivative chain and boundary conditions of a polynomial profile. |

## More functions

| Function | What it does |
| --- | --- |
| `steinhart_hart` | Designs the Steinhart-Hart coefficients of an NTC thermistor from three (resistance, temperature) measurements, an accurate fit across a wide range. |
| `thermistor_beta` | Designs the Steinhart-Hart coefficients of an NTC thermistor from its Beta model, which takes one calibration point and the material constant β. |
