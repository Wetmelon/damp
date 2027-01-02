# StateSpace

Holds a linear model ẋ = Ax + Bu, y = Cx + Du as its matrices, continuous (Ts = 0) or discrete.

Header <damp/systems/state_space.hpp>, Category LTI models

## Description

Write a plant in braces and leave the sizes out: `StateSpace{.A = …, .B = …, .C = …}` deduces them, and the scalar, from the matrices, with `.D` and `.Ts` optional. `.Ts` left out is 0, a continuous plant: give a design the sample time beside it, `design::fn(plant, kTs, …)`, and the design samples it. A discrete plant sets `.Ts`, or comes from `discretize`, and goes to a design without one.

```cpp
// A mass on a spring and a damper: x = [position, speed], u = force [N], y = position
constexpr double     kTs = 0.01;               // [s]
constexpr double     m = 1.0, k = 4.0, c = 0.8; // [kg], [N/m], [N·s/m]
constexpr StateSpace plant{
    .A = {{0.0, 1.0}, {-k / m, -c / m}},
    .B = {{0.0}, {1.0 / m}},
    .C = {{1.0, 0.0}},
}; // StateSpace<2, 1, 1>, continuous
constexpr auto res =
    design::state_feedback(plant, kTs, design::LQRCost{.Q = Matrix{{100.0, 0.0}, {0.0, 1.0}}, .R = Matrix{{0.1}}});
```

Continuous (`Ts` = 0):

$$
\dot x = A x + B u + G w,\qquad
   y = C x + D u + H v
$$

Discrete (`Ts` > 0):

$$
x_{k+1} = A x_k + B u_k + G w_k,\qquad
   y_k = C x_k + D u_k + H v_k
$$

The noise inputs G (NX × NW) and H (NY × NV) say where a Kalman design's process and measurement noise enter; left out, the noise is on every state and on every reading. They are carried through the connections (`*`, `+`, `-`, and `feedback`) when the connection succeeds.

## Object functions

- `as<U>();`: Converts the matrices and Ts to the scalar U.

```cpp
template<typename U>
constexpr StateSpace<NX, NU, NY, U, NW, NV> as() const;
```

- `is_discrete();`: Returns whether the model is discrete: Ts finite and > 0.

```cpp
constexpr bool is_discrete() const;
```

A NaN, ±Inf, or negative Ts is neither discrete nor continuous: no time domain, which every design and analysis that reads one refuses.

- `is_continuous();`: Returns whether the model is continuous: Ts exactly 0.

```cpp
constexpr bool is_continuous() const;
```

## Related functions

The functions of its header are on Conversions and connections.

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `A` | `Matrix<NX, NX, T>` | State dynamics matrix. |
| `B` | `Matrix<NX, NU, T>` | Control input matrix. |
| `C` | `Matrix<NY, NX, T>` | Output matrix. |
| `D` | `Matrix<NY, NU, T>` | Direct feedthrough matrix. |
| `G` | `Matrix<NX, NW, T>` | Process noise input matrix. |
| `H` | `Matrix<NY, NV, T>` | Measurement noise input matrix. |
| `Ts` | `T` | Sampling period (0 for continuous, > 0 for discrete). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | Number of states (rows/cols of A). |
| `NU` | Number of control inputs (cols of B and D). |
| `NY` | Number of outputs (rows of C and D). |
| `T` | Scalar type (default double); requires floating-point. |
| `NW` | Number of process noise inputs (cols of G); default 0: none declared, which a Kalman design reads as noise on every state (G = I). |
| `NV` | Number of measurement noise inputs (cols of H); default 0: none declared, which a Kalman design reads as noise on every reading (H = I). |

## See also

- `discretize`, `undiscretize`, `to_transfer_function`, `to_zpk`, `stability::is_stable`, and `stability::is_controllable`.
