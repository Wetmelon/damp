# LTI models

Linear models as state space, a transfer function, or zeros and poles. Convert between them, connect them, and sample them for a digital controller.

## Overview

A linear plant is a `StateSpace` written in braces, its sizes deduced from the matrices: `StateSpace{.A = {{0.0, 1.0}, {-4.0, -0.4}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}}`. It is the form every linear design takes, with any number of inputs and outputs. Leave `.Ts` out for a continuous plant, the one physics gives you, and pass it to a design with the sample time, `design::state_feedback(plant, kTs, …)`: the design samples it itself, exactly for a command held over each period (ZOH), so you seldom discretize by hand. A plant that is already discrete (an identified model, or one with `.Ts = kTs`) goes in without the sample time.

A single-input, single-output plant can also be a `TransferFunction`, its coefficients highest power first, `TransferFunction{.num = {1.0}, .den = {1.0, 3.0, 2.0}}`, the form a datasheet or a textbook gives, or a `ZPK`, by its zeros, poles, and gain, the form a root locus speaks in.

Neither a `TransferFunction` nor a `ZPK` has a sample time: a design that takes a `TransferFunction` (`design::pid`, for one) reads it as continuous, and either one becomes a `StateSpace` through `to_state_space()`. `to_zpk` and `to_transfer_function` convert the other ways, and Conversions and connections has the table. The operators `*`, `+`, `-`, and `feedback` connect models into a loop; on a `StateSpace` each returns an optional, empty where the sample times differ or the loop is ill-posed.

`discretize` gives the sampled model, for its poles, an analysis, or a simulation, `resample` changes a discrete model's rate, and `undiscretize` goes back to continuous time (MATLAB®'s c2d, d2d, and d2c). Realizations and zeros changes a model's state coordinates (canonical, balanced, and staircase forms) and finds its transmission zeros. A dead time in a plant a law is designed for is an `InputDelay` or an `OutputDelay` option of the design, sampled exactly as delay states. For a frequency response or a continuous loop, `design::pade_delay_1st` and `pade_delay_2nd`, under More functions, approximate a delay by a rational transfer function.

## Example

```cpp
// A small DC motor's speed ω [rad/s] from its voltage [V], from the values on its datasheet
constexpr double kTs = 1e-4;  // [s] 10 kHz
constexpr double kR = 2.0;    // [Ω] winding resistance
constexpr double kL = 0.5e-3; // [H] winding inductance
constexpr double kKt = 0.05;  // [N·m/A] torque constant, equal to the back-EMF constant [V·s/rad]
constexpr double kJ = 5e-6;   // [kg·m²] rotor inertia
constexpr double kB = 1e-6;   // [N·m·s/rad] viscous friction

// ω/V = kt / ((L·s + R)(J·s + b) + kt²), from the winding's and the rotor's equations
constexpr TransferFunction motor{.num = {kKt}, .den = {kL * kJ, (kL * kB) + (kR * kJ), (kR * kB) + (kKt * kKt)}};

// Its zeros, poles, and gain: an electrical pole near −3730 rad/s and a mechanical one near −268
constexpr auto factored = to_zpk(motor);

// A StateSpace, the form the designs take, and that model sampled at kTs, exact for a voltage held
// over each period
constexpr auto plant = motor.to_state_space();
constexpr auto sampled = discretize(*plant, kTs);

// A proportional speed loop whose speed reading is 0.2 ms late: the delay as a first-order Padé model
// in the feedback path H, and the loop closed, ω/ω_ref = Kp·G / (1 + Kp·G·H)
constexpr double kKp = 0.5; // [V per rad/s]
constexpr auto   late = design::pade_delay_1st(design::DelaySpec{.delay = 2e-4});
constexpr auto   loop = feedback(TransferFunction{.num = {kKp}, .den = {1.0}} * motor, late.tf);

// Its poles, near −901 ± 2865j and −12200, are all in the left half plane: the loop is stable with
// that delay. A gain of 2 is not, as the delay's phase lag takes two poles across.
constexpr auto closed = to_zpk(loop);

// In a SIL, in float: the sampled motor carried over one period, x[k+1] = Φ·x[k] + Γ·u[k]
constexpr auto kMotor = sampled->as<float>();

ColVec<2, float> motor_tick(const ColVec<2, float>& x, float volts) {
    return (kMotor.A * x) + (kMotor.B * ColVec{volts});
}
```

## Types

| Type | What it does |
| --- | --- |
| `StateSpace` | Holds a linear model ẋ = Ax + Bu, y = Cx + Du as its matrices, continuous (Ts = 0) or discrete. |
| `TransferFunction` | Holds a SISO transfer function, num(s)/den(s) or num(z)/den(z), as its two polynomials. |
| `ZPK` | Holds a SISO model as its zeros, poles, and gain, k·∏(s − zᵢ)/∏(s − pⱼ). |

## Blocks

| Block | What it does |
| --- | --- |
| Conversions and connections | Holds a linear time-invariant model as state-space matrices, continuous or discrete, and connects models in series, in parallel, and in feedback. Holds a SISO transfer function G(s) or G(z) as numerator and denominator polynomials. Holds a SISO LTI model as its zeros, poles, and gain, and converts it to and from the other forms. |
| Discretization | Discretizes a plant (c2d), resamples a discrete one (d2d), or converts one back to continuous time (d2c), with input and output delays as delay states and Tustin pre-warping. |
| Realizations and zeros | Changes a `StateSpace`'s state coordinates: similarity transforms, balancing, and canonical and staircase forms. Finds the invariant zeros of a state-space model with any number of inputs and outputs, `transmission_zeros` (MATLAB®'s tzero). |

## More functions

| Function | What it does |
| --- | --- |
| `pade_delay_1st` | Approximates a time delay by a first-order rational transfer function (Padé). |
| `pade_delay_2nd` | Approximates a time delay by a second-order rational transfer function (Padé). |

## Specs

| Spec | What it does |
| --- | --- |
| `DelaySpec` | Sets the time delay that a Padé approximation models. |

Its designs take others too, which several topics share: they are under options and specs.
