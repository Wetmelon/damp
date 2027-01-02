# Law

Turns a design into the object that your firmware ticks: `Law<kRes, float> law;`.

Header <damp/law.hpp>, Category Laws and limits

## Description

`kRes` is the result of a design call, stored under a name: a `constexpr` variable at namespace scope, or a `static` one in a class or a function. Every controller and filter deploys this way, from a PID to an MPC, and you never write its sizes, also not for a member of a struct. Getting started shows a first one (Getting started: A first law).

```cpp
constexpr double kTs = 0.01; // [s]
// A PI from gains you have, its command inside 0 to 100 %
constexpr auto kPi = design::pid(
    design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = 0.0, .upper = 100.0});

static constinit Law<kPi, float> law; // the design's law, in float: each tick, u = law.step(r, y);

struct Axis {
    Law<kPi, float> law; // as a member of a struct
    float           offset{0.0f};
};
```

#### Choosing a spelling

A `constexpr` design has three spellings, which run the same law. They differ in where the gains and the limits live, and in what can change at run time.

| Spelling | Gains and limits | What can change at run time | Use it for |
| --- | --- | --- | --- |
| `Law<kRes, T>` | constants of the type, in flash and folded into the tick, with no RAM | nothing: it has no `set_gains` and no `set_limits` | a fixed design |
| `Law<kRes, T>::Tunable` | members, on the design's structure | their values, within that structure, with `set_gains` and `set_limits` | gains or limits that move at run time |
| `Law<kRes, T>::Dense` | members, every term and every entry held | anything a design of the same shape has, with `set_gains` and `set_limits`, or by assigning a redesign | a retune that changes the structure, and a design made at start-up |

Where flash has wait states and no cache, keep the tick of a `Law<kRes, T>` in RAM or in tightly coupled memory.

#### Structure

The structure of a design is which terms it has, its sizes, which limits it gives, and which entries of each matrix are exactly 0. `Law<kRes, T>` and `::Tunable` keep it, so a term, a limit, or an entry that the design does not have costs no code and no RAM.

`::Tunable` refuses a gain that needs a term or a nonzero the design does not have: the setter returns false and nothing changes. A limit the design left out reads back unbounded, and setting it does not compile. `::Dense` takes them all, but for the limits an MPC or an MHE has as rows of its QP: a PI can become a PID, `K` can gain a nonzero, and a limit left out can be set.

A zero that comes from the model stays a zero in any redesign on that model. A zero that a weight happened to produce may not, and a gain that needs that entry needs `::Dense`.

The tick multiplies only by the entries that are not exactly 0. This removes the work of a delay state, a plant with an integrator, decoupled axes, a block-diagonal plant, or a measurement of a single state. It needs no floating-point flag: the zeros are not in the code, where a compiler has to keep `0·x` unless `-ffinite-math-only` and `-fno-signed-zeros` let it drop the product.

#### Checks and assignment

A `Law<kRes, T>` and its `::Tunable` are checked where they are declared. A failed design does not compile, so `valid()` is always true, with no flag and no branch in the tick. The `::Tunable` of an MPC and of an MHE is the exception: it is their runtime on members, which keeps the flag.

Assigning a design or another runtime to either is a compile error, whose message names `set_gains` and `::Dense`. For a member that a redesign replaces, declare `Law<kRes, T>::Dense law{kRes.as<T>()};`.

#### A design made at start-up

A design made when the program starts, from values measured or identified then, has no structure to keep and no constants to fold. Its `Law<kRes, T>` does not compile, and the message names `::Dense`: deploy it as `Law<kRes, T>::Dense law{kRes.as<T>()};`. A repetitive design's buffer is its period, so one made at start-up names the size of its buffer in the design call, `design::repetitive<MaxPeriod>(spec, Ts)`.

#### Where the design and the law go

Put the design and its law in the file that ticks them, both `static`, as above, and let other files call that file's functions. Two files may each name their design `kRes`: each law runs its own file's. A design that several files must name goes in a header as `inline constexpr`, and one file defines the law, `constinit Law<kRes, T> law;` (Guide: Sharing a design between files).

Do not share a plain `constexpr` design through a header. It has internal linkage, so each file has its own `kRes` and its own `Law` type. GCC links such a law. Clang warns that it is not defined (`-Wundefined-internal`), and the link fails with an undefined symbol.

#### What each design deploys as

`set_gains(g)` takes the gains or the spec, and `set_gains(res)` a redesign of the same shape. `set_limits(opts...)` takes the options that limit the law, one or more, and keeps the others.

| Design | Runtime | Retuned on `::Tunable` with |
| --- | --- | --- |
| `design::state_feedback` | `StateFeedback`, with its gain, its target's maps, and its estimator on the design's nonzeros | `set_gains(K)` for the gain alone, `set_gains(res)`, `set_limits(opts...)` |
| `design::mpc` | `MPC`, with rows on `u` only where the design bounds `u`, and its estimator on the design's nonzeros. The `Law` holds the QP's data as constants of the type and the limits in force as members; `::Tunable` holds both as members | `set_limits(opts...)`, which the `Law` has too, and `law.estimator.set_gains(M)` |
| `design::explicit_mpc` | `MPC` with its `PiecewiseAffineLaw` in place of the QP solver. The `Law` holds the table and the limits as constants of the type, sized on the design's own regions, facets, and hyperplanes, and its estimator on the design's nonzeros; `::Tunable` holds both as members, and `::Dense` the table with its room | `law.estimator.set_gains(M)`: the limits are the regions', fixed |
| `design::observer`, `design::kalman` | `FixedGainObserver`. With a `KalmanNoise`, `Law<kRes, T>::Recursive` is the `KalmanFilter` of the same model and noise, and does not compile for a gain placed or given | `set_gains(M)`, `set_gains(res)` |
| `design::mhe` | `MHE`, with rows on d̂ only where the design bounds it. The `Law` holds the QP's data and its factors as constants of the type, and the limits and the operating point in force as members; `::Tunable` holds all of them as members | `set_limits(opts...)` and `set_operating_point(op)`, which the `Law` has too |
| `design::eso` | `ESO` | `set_gains(res)` |
| `design::state_feedforward`, `design::output_inverse` | `StateFeedforward`, `OutputInverse` | `set_gains(res)` |
| `design::pid` | `PIDController`, in the narrowest mode its gains need. `Kp`, `Tf`, and `tracking_time` at 0, and `b` and `c` at 0 or 1, are no member and no code. `::Dense` is the full PID | `set_gains(g)`, `set_limits(opts...)` |
| `design::pr` | `PRController`, with the design's resonators, and no tracking time where it is 0 | `set_gains(g)`, `set_frequency(f)`, `set_limits(opts...)` |
| `design::lead_lag`, `design::lead`, `design::lag` | `LeadLagController`, with the design's sections | `set_gains(g)`, `set_limits(opts...)` |
| `design::smc`, `design::stsmc` | `SMCController`, `STSMCController`, without the boundary layer or the linear terms a design leaves at 0 | `set_gains(g)`, `set_limits(opts...)` |
| `design::adrc` | `StateFeedback` under the name `ADRC`, as `design::state_feedback`'s with a placed filter and an `InputDisturbance` | `set_gains(res)`, `set_limits(opts...)` |
| `design::smith_predictor` | `SmithPredictor`, its primary the design's PID in its narrowest mode. `::Dense` has a full PID | `primary().set_gains(g)`, `set_limits(opts...)` |
| `design::repetitive` | `RepetitiveController`, on a buffer of the design's period, or the larger one it names | `set_gains(g)`, `set_frequency(f)`, within the buffer |
| `design::esc`, `design::esc_mppt` | `ExtremumSeekingController`, without a low-pass at `lowpass_omega = 0` | `set_gains(g)`, `set_limits(opts...)` |
| `design::pll` | `PLL` of the input the design names | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
| `design::sogi_fll` | `SOGIFLL` | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
| `design::encoder_tracker`, `design::exact_differentiator` | `EncoderTracker`, `ExactDifferentiator` | `set_gains(g)`, `set_gains(res)` |
| `design::dob`, `design::innovation_dob` | `DOB`, `InnovationDOB` | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
| `design::complementary`, `design::madgwick`, `design::mahony` | `ComplementaryFilter`, `MadgwickFilter`, `MahonyFilter`, the last without an integral at `Ki = 0` | `set_gains(g)`, `set_gains(res)` |
| `design::rls`, `design::first_order_plant_estimator` | `RLS`, `FirstOrderPlantEstimator`, their estimates members on every spelling | `set_gains(g)`, `set_gains(res)`, `set_limits(opts...)` |
| `design::parameter_estimator` | `PlantParameterEstimator`, on members on every spelling, and without a box on the parameters or on the disturbance where the design gives none | `set_limits(opts...)`, which the `Law` has too |
| `design::parameter_drift_monitor` | `ParameterDriftMonitor`, its averages members on every spelling | `set_gains(g)`, `set_gains(res)` |
| the filter designs (`design::lowpass`, `design::notch`, `design::fir`, …) | `FirstOrderSection`, `Biquad`, `BiquadCascade`, `LowPass`, or `FIRFilter` | `set_gains(res)` |
| `design::input_shaper` (`damp/trajectory/input_shaper.hpp`, outside `control.hpp`) | `trajectory::InputShaper` | `set_gains(res)` |
| a planned move (`design::trajectory`, `design::topp`, and `design::cartesian_move`, in `damp/trajectory/`, outside `control.hpp`) | `trajectory::Trajectory`, its clock a member on every spelling | `set_profile(res)` |
| `design::cam_profile` (`damp/trajectory/cam.hpp`, outside `control.hpp`) | `trajectory::CamFollower`, its leader and follower maps members on every spelling | nothing. A `::Dense` takes another cam by assigning a new `CamFollower` |

A few designs have no `Law`, and naming one does not compile. The ESKFs and the INS have a noise and gates but no gain, and the relay test is an experiment: each deploys as its runtime built from the result, `ErrorStateKalmanFilter<9, float> eskf{kRes.as<float>()};`. `design::state_variable_filter` deploys as a `StateVariableFilter`, which runs the one design on as many signals as you name.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Res` | The design's result: a named object with static storage. |
| `T` | The scalar the runtime ticks in, such as `float`. |
| `Design` | Left out: `kRes` under a name that holds its numbers, so that two files that each have a `static constexpr auto kRes` run each its own on every compiler. |
