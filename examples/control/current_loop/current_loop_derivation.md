# Current loop at 20 kHz — an explicit MPC

Read this before forking the sketch. Numbers here match [`current_loop_controller.hpp`](current_loop_controller.hpp) and [`current_loop_sil.cpp`](current_loop_sil.cpp).

**What you are looking at.** One winding of a small motor on a 12 V half bridge, its current read by a shunt every 50 µs. The controller is an MPC with a disturbance model, which takes the back-EMF as an unmeasured voltage at the bridge's input, solved offline over the range the loop meets: the tick finds which region of that range it is in and applies the region's affine map. The SIL runs it on the winding and runs the online MPC it was solved from beside it, on the same readings.

---

## The plant

```math
L\,\frac{di}{dt} = v - R\,i - e
```

| What | Code | Value | Plain meaning |
| ---- | ---- | ----- | ------------- |
| $`R`$ | `kR` | 0.5 Ω | Winding resistance |
| $`L`$ | `kL` | 1 mH | Winding inductance, so $`\tau = L/R = 2`$ ms |
| $`V_{bus}`$ | `kVbus` | 12 V | The bridge applies $`-V_{bus} \le v \le V_{bus}`$ |
| $`e`$ | `kEmfMax` | 0 … 6 V | Back-EMF, proportional to the speed, not measured |
| $`T_s`$ | `kTs` | 50 µs | 20 kHz, 40 periods per time constant |

The back-EMF enters where the bridge's voltage does, so a disturbance model at the input (`design::InputDisturbance`) estimates it, $`\hat d = -\hat e`$, and the loop holds its current without an offset as the motor speeds up.

---

## The online MPC

```cpp
inline constexpr auto kOnline = design::mpc<20, 2>(kCoil, kTs, kCost, kBridge, kNoise, kBackEmf, design::TrackedOutputs{});
```

20 periods ahead (1 ms), 2 moves, the bridge's limits, a Kalman filter on the shunt (`KalmanNoise`), and the back-EMF's random walk. Its tick solves a QP of 2 moves and 4 limits: on this run, up to 2 active-set iterations.

## The explicit MPC

At each tick the QP depends on four numbers, the parameter

```math
\theta = \begin{bmatrix} \hat i & v_{\mathrm{prev}} & \hat d & i_{\mathrm{ref}} \end{bmatrix}^\top
```

the estimated current, the voltage held from the last tick, the estimated disturbance, and the reference. Each set of active limits holds on a polyhedron of $`\theta`$, and on it the first move is affine in $`\theta`$. `design::explicit_mpc` finds them over a box of $`\theta`$:

```cpp
inline constexpr auto kExplicit = design::explicit_mpc<8, 16>(kOnline, kRange);
static constinit Law<kExplicit, float> law;   // the regions constants of the type, in flash
```

`kRange` is a little wider than what the loop meets: ±25 A, ±12 V, ±7.5 V of back-EMF, and ±20 A of reference. Past it, the law takes the nearest region and says so (`QPStatus::OutsideRange`); the SIL counts the ticks that found no region, and there are none.

Here that gives 7 regions of at most 12 facets each, 58 in all, which lie on 16 hyperplanes: two regions that meet share one. They are found at compile time, in 30% of the default budget of clang's `constexpr` steps that a sketch must fit. A third move would give 13 regions, and take 72% of it. The table holds each hyperplane once, and is 0.6 KB of flash in float (`Law<kRes, T>` holds it as a constant of the type, sized on those counts), and the law's RAM is its filter and its held input, 64 bytes (the online law's: 108, with its limits and its last active set).

---

## What it costs

The tick forms each hyperplane's value once, checks every facet of every region against those values, the same work for every $`\theta`$, then applies one map. On a Cortex-M4F (arm-none-eabi-g++ 14, -O2), over 3000 periods of the loop with random steps of the reference:

| Law | Static instructions | Instructions run per tick | Estimated cycles per tick |
| --- | --- | --- | --- |
| `Law<kExplicit, float>` | 247 | about 1500 | about 2300, every tick |
| `Law<kOnline, float>` | 1670 | about 600 to 1700 | about 1000 to 2800 |

These are estimates, not measurements on hardware: the ticks run in an instruction-set emulator, and the cycles are the costs of `checks/cycle_guesser.py` summed over the instructions run, loops included. By them the explicit tick takes about 14 µs of the 50 µs period at 168 MHz.

The online tick is shorter when no limit binds, and longer when one or two do, each iteration a factorization update. What the explicit law buys is a tick that is the same every time, with no iterations and no divisions, and a worst case below the online law's, not a lower average. On a host the explicit tick takes about 50 ns and the online one about 80 ns.

The explicit law gives the online MPC's command: the SIL's largest difference is 10⁻⁵ V, float rounding. It cannot change its limits at run time (`set_limits` refuses), and its regions grow quickly with the size of $`\theta`$, the moves, and the limits: it suits a fast loop with a small problem, as this one.

---

## The run

Three steps, 10 A, −15 A, and 5 A, while the back-EMF ramps from 0 to 6 V between 3 ms and 10 ms. Over the last 1 ms of each step the current is within 0.09 A of its reference, but for the step that ends during the ramp (0.27 A, the estimate lagging the ramp), and the back-EMF estimate ends within 0.05 V of the back-EMF. The SIL fails when the explicit command leaves the online one by 10 mV, when a tick finds no region, when the voltage leaves the bridge's limits, when a step ends 0.4 A from its current, or when the estimate ends 0.5 V from the back-EMF.
