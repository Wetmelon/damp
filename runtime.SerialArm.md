# SerialArm

Solves the forward and inverse kinematics and the Jacobian of a serial arm of N joints.

Header <damp/kinematics/serial_arm.hpp>, Category Robot kinematics

## Description

```cpp
constexpr auto kArm = design::arm_spherical_wrist(
    kinematics::SphericalWristGeometry{.base_height = 0.4, .upper_arm = 0.5, .forearm = 0.4, .tool = 0.1});
constexpr kinematics::SerialArm arm{kArm};

const Pose<double> tool = arm.forward(q);
if (const auto next = arm.inverse(target, q)) { drive(next.values); } // from the joints now, so on their branch
```

`forward` and `jacobian` are in closed form. `inverse` iterates from its seed, on a fixed budget, and its status says whether it arrived. For an inverse you have in closed form, with its several branches, `select_nearest` keeps to one.

## Designs

| Design | What it does |
| --- | --- |
| `arm_spherical_wrist` | Designs a six-axis elbow arm with a spherical wrist from its link lengths, as a chain for `SerialArm` to run. |
| `scara_arm` | Designs a series SCARA (RRPR) from its link lengths, as a chain of four joints for `SerialArm` to run. |
| `serial_arm` | Designs a serial arm of any number of joints, revolute or prismatic, from a row of Denavit–Hartenberg parameters and limits for each. |

## Construction

- `SerialArm();`: Constructs an arm with no chain, which is not `valid()`.

```cpp
constexpr SerialArm();
```

- `SerialArm(result);`: Constructs it from its design. A failed one does not compile when constant-evaluated, and is not `valid()` at run time.

```cpp
constexpr SerialArm(const design::SerialArmResult<N, T>& result);
```

## Object functions

- `valid();`: Returns true when the arm was built from a successful design. Checked once, at construction.

```cpp
constexpr bool valid() const;
```

- `chain();`: Returns the DH chain.

```cpp
constexpr const DHChain<N, T>& chain() const;
```

- `limits();`: Returns the joints' limits, in the order of the joints.

```cpp
constexpr Bounds<N, T> limits() const;
```

- `forward(q);`: Returns the tool's pose at the given joint values (the identity for an arm that is not `valid()`).

```cpp
constexpr Pose<T> forward(const damp::array<T, N>& q) const;
```

- `frames(q);`: Returns the pose of every DH frame, {0}…{N}, in the base frame.

```cpp
constexpr Frames frames(const damp::array<T, N>& q) const;
```

`frames(q)[k]` is `T⁰ₖ = A₁·…·Aₖ` (frame `{0}` is the base identity, frame `{N}` the end-effector). Shared by `forward` and `jacobian`. An arm that is not `valid()` has every frame at its base.

- `jacobian(q);`: Returns the 6×N Jacobian in the base frame: joint rates to the tool's linear and angular velocity.

```cpp
constexpr Matrix<6, N, T> jacobian(const damp::array<T, N>& q) const;
```

Maps joint rates to the end-effector twist `[v; ω] = J·q̇`. For a revolute joint `j` the column is `[ z_j × (o_N − o_j) ; z_j ]`; for a prismatic joint it is `[ z_j ; 0 ]` (pure translation along the axis), with `z_j` the joint axis and `o_j` the frame origin of `{j}` (both in base coords).

- `inverse(target, seed, axes, settings);`: Returns joint values that put the tool at a pose, by damped least squares from a seed.

```cpp
constexpr JointSolution<N, T> inverse(const Pose<T>& target,
                                      const damp::array<T, N>& seed,
                                      const TaskAxes& axes = {},
                                      const IKSpec<T>& settings = {}) const;
```

Iterates `Δq = Jᵀ(JJᵀ + λ²I)⁻¹·e` from `seed` toward `target`, where `e` is the error in the task axes controlled (translation + orientation rotation vector). A step that would turn a joint by more than π/4 is scaled back to that, whole: the linearization holds no further, and from a far seed a full step throws a joint onto its limit, where it stays. The seed and every step are held to the joint limits, a joint whose range is one whole turn (`DHJoint::continuous`) goes on through ±π, and a locked one is left out of the step. The iteration budget is fixed. The values are within the limits, so the angle of a joint that goes on through ±π steps by a whole turn there, which `design::topp` and `design::cartesian_move` refuse: give them `follow()`.

| Argument | Meaning |
| --- | --- |
| `target` | Desired end-effector pose. |
| `seed` | Joint values to start from, such as the current ones; they fix the branch. |
| `axes` | Which of the pose's coordinates to control (default: all six). |
| `settings` | Iterations, damping, and tolerance. |

Returns: The joint values, and in `residual` the norm of the error in `axes`. `not_converged`: the iterations ran out (a target out of reach among them) or a step was singular, with the best values found. `invalid`: the arm is not `valid()`, an input is not finite, or a setting is negative.

- `inverse(target, seed, posture, axes, settings);`: Returns the joint values nearest a posture, of all those that put the tool at a pose.

```cpp
constexpr JointSolution<N, T> inverse(const Pose<T>& target,
                                      const damp::array<T, N>& seed,
                                      const Posture<N, T>& posture,
                                      const TaskAxes& axes = {},
                                      const IKSpec<T>& settings = {}) const;
```

It is for an arm with more joints than the task needs, and the Posture says where the spare ones belong. The joints' limits are part of the solve: where one joint is at its end, the others take over. For a given pose the answer is the same from any seed on the same branch, so a path that comes back to a point comes back to the same joints.

Near a limit, a joint stops and the others speed up at once, so the joints' path has a corner there. `design::topp` and `design::cartesian_move` then need more points for it, or a heavier weight on that joint, which keeps it off its limit.

| Argument | Meaning |
| --- | --- |
| `target` | Desired end-effector pose. |
| `seed` | Joint values to start from, such as the current ones; they fix the branch. |
| `posture` | The joint values to stay near, and each joint's weight. |
| `axes` | Which of the pose's coordinates to control (default: all six). |
| `settings` | Iterations, damping, and tolerance, which is also the least move toward the posture that ends it, in rad or as a share of the reach. |

Returns: The joint values, as the inverse without a posture gives them. `not_converged` with a `residual` inside the tolerance: the tool is at the target, and the joints were still on their way to the posture. `invalid` also names a Posture that is not `valid()`.

#### Algorithm

Sequential quadratic programming, each step two small QPs. The first is the damped least-squares step toward the target inside the joints' limits. The second goes as near to the posture as it can with the same motion of the tool:

$$
\min_{\Delta q} \sum_i w_i (q_i + \Delta q_i - q_{ref,i})^2
   \quad\text{s.t.}\quad J\,\Delta q = J\,\Delta q_1,\quad q_{lower} \le q + \Delta q \le q_{upper} .
$$

The share of the second that a step takes comes from the last two (Barzilai and Borwein), as a whole one may go too far where the arm's motion curves. It converges to a local minimum: another elbow may be nearer the posture, and the seed picks the elbow.

#### References

- "A general framework for managing multiple tasks in highly redundant robotic systems" (Siciliano & Slotine, 1991)
- "Hierarchical quadratic programming: Fast online humanoid-robot motion generation" (Escande, Mansard & Wieber, 2014), limits in every level

- `inverse(target, seed, settings);`: Returns joint values that put the tool's end at a point with the tool pointing along a direction, its turn about that direction left free.

```cpp
constexpr JointSolution<N, T> inverse(const ToolAim<T>& target,
                                      const damp::array<T, N>& seed,
                                      const IKSpec<T>& settings = {}) const;
```

It iterates as the inverse of a Pose does. Of the turns about the tool that answer it, it takes one near the seed's, so a joint whose axis is the tool's stays where it was.

| Argument | Meaning |
| --- | --- |
| `target` | Where the tool's end is to be, and the way that the tool is to point. |
| `seed` | Joint values to start from, such as the current ones; they fix the branch and the turn. |
| `settings` | Iterations, damping, and tolerance. |

Returns: The joint values, and in `residual` the norm of the position's error and the angle [rad] between the two directions. The statuses are those of the inverse of a Pose. `invalid` also names a direction of length 0.

- `inverse(target, seed, posture, settings);`: Returns the joint values nearest a posture, of all those that put the tool's end at a point with the tool pointing along a direction.

```cpp
constexpr JointSolution<N, T> inverse(const ToolAim<T>& target,
                                      const damp::array<T, N>& seed,
                                      const Posture<N, T>& posture,
                                      const IKSpec<T>& settings = {}) const;
```

The tool's turn about itself is one more spare joint here, so a six-axis arm has a choice too, and the Posture settles it: it can keep the wrist away from its limits, for example.

| Argument | Meaning |
| --- | --- |
| `target` | Where the tool's end is to be, and the way that the tool is to point. |
| `seed` | Joint values to start from, such as the current ones; they fix the branch. |
| `posture` | The joint values to stay near, and each joint's weight. |
| `settings` | Iterations, damping, and tolerance, as for a Pose with a posture. |

Returns: The joint values, with the statuses of the inverse of a Pose with a posture. `invalid` also names a direction of length 0.

- `follow(start);`: Returns an inverse kinematics for a path planner, which starts each solve from the last answer.

```cpp
constexpr ArmFollower<N, T> follow(const damp::array<T, N>& start) const;
```

```cpp
const auto move = design::topp<64>(path, arm.follow(q_now), path.length(), kJoints);
```

| Argument | Meaning |
| --- | --- |
| `start` | Joint values to start from, such as the current ones; they fix the branch. |

Returns: An `ArmFollower`, for `design::cartesian_move` and `design::topp`.

- `follow(start, posture);`: Returns an inverse kinematics for a path planner that keeps the spare joints near a posture.

```cpp
constexpr ArmFollower<N, T> follow(const damp::array<T, N>& start,
                                   const Posture<N, T>& posture) const;
```

```cpp
const auto move = design::topp<64>(path, arm.follow(q_now, kAtWork), path.length(), kJoints);
```

| Argument | Meaning |
| --- | --- |
| `start` | Joint values to start from, such as the current ones; they fix the branch. The path's first point is solved near the posture, not near them. |
| `posture` | The joint values to stay near, and each joint's weight. |

Returns: An `ArmFollower`, for `design::cartesian_move` and `design::topp`.

- `manipulability(q);`: Returns the manipulability w (Yoshikawa), which falls to 0 at a singularity.

```cpp
constexpr T manipulability(const damp::array<T, N>& q) const;
```

`w = √det(JJᵀ)` (6×6) when the arm can span the full task space (`N ≥ 6`), else `√det(JᵀJ)` (N×N). Drops to zero at a kinematic singularity or on non-finite inputs. Formed as the product of the diagonal of a QR's R, not from JJᵀ, whose squared condition number would leave √ε at a singularity (3·10⁻⁴ in float).

- `near_singular(q, threshold);`: Returns true when the arm is at or near a singularity, or q is not finite.

```cpp
constexpr bool near_singular(const damp::array<T, N>& q, T threshold = static_cast<T>(1e-4)) const;
```

Tests the manipulability of the Jacobian with its translation rows divided by the arm's reach (`DHChain::reach`) where they are lengths, in the revolute joints' columns (a prismatic joint's is a direction), so `threshold` is unitless: an arm in mm and the same arm in m answer alike.

## Related functions

The functions of its header are on Arm geometry.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Number of joints (N ≥ 1). |
| `T` | Scalar type. |

## References

- "A Kinematic Notation for Lower-Pair Mechanisms Based on Matrices" (Denavit & Hartenberg, 1955)
- "Introduction to Robotics: Mechanics and Control" (Craig, 2005), 3rd ed.
- "Manipulator Inverse Kinematic Solutions Based on Vector Formulations and Damped Least-Squares Methods" (Wampler, 1986)
- "Introduction to Inverse Kinematics with Jacobian Transpose, Pseudoinverse and Damped Least Squares Methods" (Buss, 2004), limiting the step
- "Manipulability of Robotic Mechanisms" (Yoshikawa, 1985)
