# Scalar math and rotations

Sine, square root, and the other math functions, with a choice of versions for your target, and angles, 3D rotations, and the Clarke and Park transforms.

## Overview

`damp::sin`, `damp::sqrt`, and the rest run at compile time in a design and at run time in a tick, with the same domain guards. A `constexpr` design uses Damp's own series, so it has the same gains on the host and on the target. A tick uses the math backend that you name in one header, `damp_profile.hpp`:

| Backend | Where it fits |
| --- | --- |
| `<cmath>`, the default | A PC, or a target whose C library you trust |
| Damp's fast kernels | A Cortex-M with an FPU, where the library's `sinf` is slow |
| Freestanding | A build with no `<cmath>` |
| TI's C29 | A C29, on its TMU instructions |
| A header of your own | A vendor's library, such as CMSIS-DSP |

Configuration has the macro of each, its accuracy, and how the fast kernels compare with CMSIS-DSP, SLEEF, and CORE-MATH. The containers have a backend too: `damp::array` and the others are the standard library's, or ETL's.

The scalar functions and the rotations take angles in radians. An angle a tick integrates from a speed is held in turns on an integer count instead, `TurnPhase` within one turn or `MultiTurn` across many, which does not lose resolution as it grows; `sincos_turns` reads it, and `to_radians()` converts it for a call that takes radians. The Park transforms take either, or a `SinCos` already taken, so a tick takes one sine and cosine for both its rotations.

A `DCM` or a `Quaternion` (Hamilton product) is an active rotation, from the body frame to its parent, and `Euler` holds angles in an intrinsic order, `EulerZYX` for yaw, pitch, and roll. `clarke_transform` takes three phases to αβ and `park_transform` αβ to dq, each with its inverse, amplitude-invariant by default.

## Example

```cpp
// At compile time, in double: the constants of a 10 kHz current loop
constexpr double   kTs = 1e-4;         // [s]
constexpr TurnStep kStep{120.0 * kTs}; // a rotor at 120 turns/s: the turns one tick adds
// A 500 Hz smoothing pole, its exponential evaluated by the compiler
constexpr float kAlpha = static_cast<float>(1.0 - damp::exp(-2.0 * numbers::pi_v<double> * 500.0 * kTs));

// On the target, in float, each tick
TurnPhase<float> rotor{};    // the rotor's angle in turns, exact however long it runs
float            i_q = 0.0f; // the torque current, smoothed [A]

void tick(const ColVec<3, float>& i_abc) {
    rotor += kStep;                                                               // one integer addition
    const TurnPhase<float> theta = rotor.electrical(4);                           // 4 pole pairs, still in turns
    const auto             i_dq = park_transform(clarke_transform(i_abc), theta); // abc → αβ → dq, its sine exact
    i_q += kAlpha * (i_dq.q - i_q);
}

// An angle for a call that takes radians
float rotor_radians() { return rotor.to_radians(); } // in [−π, π]

// An attitude: the body's x axis in the world frame after 30° of yaw
const auto q_yaw = Quaternion<float>::from_axis_angle(Vec3<float>{0.0f, 0.0f, 1.0f}, damp::deg2rad(30.0f));
const auto x_world = q_yaw->rotate(Vec3<float>{1.0f, 0.0f, 0.0f}); // [cos 30°, sin 30°, 0]
```

## Blocks

| Block | What it does |
| --- | --- |
| Scalar math | Computes the scalar math functions, `damp::sin` to `damp::sqrt`, at compile time in a design and at run time through your math backend. Gives Damp's own `float` and `double` sine, cosine, inverse trig, and square root kernels, which the `DAMP_MATH_BACKEND_DAMP` backend runs in place of libm's. Holds a complex number, `complex<T>`, with `constexpr` arithmetic for designs and ticks alike. |
| Angles in turns | Keeps an angle in turns as an integer, so that it does not lose resolution as it grows: `TurnPhase` within one turn, and `MultiTurn` across many. Keeps a number that grows without bound, such as a distance, as an integer and a fraction, so that it does not lose resolution. |
| Rotations and frames | Holds 3-D rotations, as a `DCM`, a `Quaternion`, or `Euler` angles, and the homogeneous transform `Transform4`. Transforms three-phase quantities between the abc, αβ, and dq frames (Clarke and Park), and gives their instantaneous power and symmetrical components. |
