# Rotations and frames

Holds 3-D rotations, as a `DCM`, a `Quaternion`, or `Euler` angles, and the homogeneous transform `Transform4`. Transforms three-phase quantities between the abc, αβ, and dq frames (Clarke and Park), and gives their instantaneous power and symmetrical components.

Header <damp/math/geometry.hpp>, Header <damp/math/transforms.hpp>, Category Scalar math and rotations

## Overview

Use these for an attitude: an estimator's orientation, a gimbal's command, or a robot's frames. A `Quaternion` is the working type, four numbers that compose and renormalize cheaply, and the attitude filters hold one. A `DCM` is the 3×3 rotation matrix, the cheapest way to rotate many vectors. `Euler` angles are for people to read and write, not to integrate. Each converts to the others, and every angle is in radians.

#### Example

```cpp
constexpr EulerZYX<double> ypr{0.5, 0.1, -0.2};                       // yaw, pitch, and roll [rad]
constexpr auto q = Quaternion<double>::from_euler(ypr);
constexpr auto p = *Quaternion<double>::from_axis_angle(ColVec{0.0, 0.0, 1.0}, 0.3); // 0.3 rad about z
constexpr auto qp = q * p;                                            // p first, then q
constexpr auto v = qp.rotate(ColVec{1.0, 0.0, 0.0});                  // a body-frame vector in the parent frame
constexpr auto e = qp.to_euler();                                     // back to yaw, pitch, and roll
```

Conventions:

- `damp::DCM` and `damp::Quaternion` are active rotations: R maps body-frame coordinates into the parent frame (R_pb), and the quaternion uses the Hamilton product. The aerospace / MATLAB® `angle2dcm` and `quat2dcm` "DCM" is the passive parent→body matrix, the transpose.

- Euler angles are intrinsic sequences: `Euler<T, Order>{θ₁, θ₂, θ₃}` is a rotation θ₁ about the first axis, then θ₂ about the once-rotated second axis, then θ₃ about the twice-rotated third axis, so the matrix is the product of principal rotations in sequence order (`XYZ`: Rx(θ₁) Ry(θ₂) Rz(θ₃)).

- `EulerZYX{ψ, θ, φ}` is aerospace yaw-pitch-roll, R = Rz(ψ) Ry(θ) Rx(φ). The same matrix is the URDF / ROS (REP 103) `rpy` and Craig's X-Y-Z fixed angles (roll about fixed X, then pitch about fixed Y, then yaw about fixed Z): load URDF `rpy="r p y"` as `EulerZYX{y, p, r}`.

- `EulerXYZ` is the intrinsic X-Y′-Z″ (Cardan) sequence, scipy `from_euler('XYZ')`. It is a different rotation from URDF / ROS `rpy`.

`EulerZYX<T>` and `EulerXYZ<T>` name the two common orders of `Euler<T, Order>`; `SO3<T>` is `DCM<T>`, and `SE3<T>` is `Transform4<T>`. `Quatf`, `DCMf`, `SO3f`, `SE3f`, `Transform4f`, `EulerZYXf`, `EulerXYZf`, and `Vec3f` fix the scalar to `float`, and the same names ending in `d` to `double`. The vectors are `Vec3<T>`, which is `ColVec<3, T>`, and a `DCM` and a `Transform4` are a `Mat3<T>` and a `Mat4<T>`, `Matrix<3, 3, T>` and `Matrix<4, 4, T>`, with every member of `Matrix`.

For a rigid-body pose, a position and an orientation, `Pose` holds a `Quaternion` and a translation; it is in damp/kinematics/pose.hpp, which `control.hpp` does not include. `Transform4` is the 4×4 homogeneous matrix, for DH parameters and for export.

Clarke, Park, and their inverses map between the frames of field-oriented control (FOC) and of a grid-tied converter's synchronization:

- abc, the three phases, a `ColVec<3, T>`;

- αβ, two stationary axes, an `AlphaBeta`;

- dq, two axes that turn with the rotor or the grid, a `DirectQuadrature`;

- zero, the common mode of the three phases, a scalar (`zero_sequence`), which the inverse transforms take for a four-wire system.

#### Example

```cpp
const ColVec i_abc{1.0f, -0.5f, -0.5f};                          // phase currents [A]
const float  theta = 0.3f;                                         // rotor electrical angle [rad]
const auto   i_dq = park_transform(clarke_transform(i_abc), theta); // abc → αβ → dq: i_dq.d, i_dq.q
const DirectQuadrature<float> v_dq{.d = 0.0f, .q = 2.0f};         // the current loops' command [V]
const ColVec v_abc = inverse_park_clarke_transform(v_dq, theta);  // dq → αβ → abc
```

`clarke_park_transform` does the first two steps in one call. Each Park transform takes the angle in one of three forms: θ in radians, whose sine and cosine it takes with `damp::sincos`; a `TurnPhase`, which it reduces exactly with `sincos_turns`; or a `SinCos` already taken, so a tick that rotates its currents into dq and its voltages back takes one sine and cosine for both:

```cpp
const auto sc   = sincos_turns(theta.electrical(kPolePairs)); // TurnPhase<float> theta
const auto i_dq = clarke_park_transform(i_abc, sc);
const auto v_abc = inverse_park_clarke_transform(v_dq, sc);
```

The αβ and dq pairs are named structs, so their two components are never swapped, and each behaves as a complex number, α + jβ or d + jq. The scaling convention, amplitude-invariant by default or power-invariant, is part of their type: the compiler refuses to mix the two, so power from a voltage and a current of different conventions does not compile, and the motor pack's `svm_duty_cycles` (damp/motor/) takes amplitude-invariant volts only. A transform from abc takes the convention as a template argument; everything after it deduces it from its operand.

`instantaneous_power` gives p and q from αβ or dq voltages and currents, and `symmetrical_components` resolves three phasors into their zero, positive, and negative sequences, for an unbalanced grid or a fault.

## AxisAngle

Holds a rotation as its unit axis and its angle, as `Quaternion::to_axis_angle` returns it.

`const auto [axis, angle] = q.to_axis_angle();` reads both. By default it is no rotation.

| Field | Type | Meaning |
| --- | --- | --- |
| `axis` | `Vec3<T>` | Unit axis. |
| `angle` | `T` | Angle about it [rad]. |

## DCM

Holds a 3×3 rotation matrix that maps body-frame coordinates into the parent frame.

R·v maps a vector's body-frame coordinates to parent-frame coordinates, and `rotate_z(θ)` rotates a vector by +θ about Z: an active rotation, an element of SO(3), with every member of `Mat3`. This is the transpose of the passive (parent→body) direction cosine matrix used in much aerospace text.

Note

Compare with MATLAB®'s eul2rotm(eul) and quat2rotm(quat), which give the same matrix; angle2dcm and quat2dcm give its transpose.

- `DCM();`: Makes the identity rotation.

```cpp
constexpr DCM();
```

- `DCM(m);`: Makes a rotation of a `Mat3`'s entries as they are, unchecked.

```cpp
constexpr DCM(const Mat3<T>& m);
```

- `DCM(rows...);`: Makes a rotation of its three rows, every entry given, unchecked.

```cpp
template<size_t... Ns>
constexpr DCM(const T (&... rows)[Ns]);
```

- `operator*(rhs);`: Composes two rotations, R·R_rhs: `rhs` first, then this one.

```cpp
constexpr DCM operator*(const DCM& rhs) const;
```

- `operator*=(rhs);`: Composes `rhs` into this rotation in place, R ← R·R_rhs.

```cpp
constexpr DCM& operator*=(const DCM& rhs);
```

- `operator*(v);`: Rotates a 3-vector, R·v: its body-frame coordinates into the parent frame.

```cpp
constexpr Vec3<T> operator*(const Vec3<T>& v) const;
```

- `transpose();`: Returns the transpose Rᵀ, the inverse rotation where R is orthonormal.

```cpp
constexpr DCM transpose() const;
```

- `inverse();`: Returns the inverse rotation as the transpose Rᵀ, exact where R is orthonormal.

```cpp
constexpr DCM inverse() const;
```

- `matrix();`: Returns the rotation as its `Mat3`, to write.

```cpp
constexpr Mat3<T>& matrix();
```

- `to_quaternion();`: Returns the unit quaternion of this rotation, as `Quaternion::from_dcm` makes it, unchecked.

```cpp
constexpr Quaternion<T> to_quaternion() const;
```

- `to_euler();`: Returns the Euler angles of this rotation in sequence `Order`, by default `ZYX`: yaw, pitch, and roll.

```cpp
template<EulerOrder Order = EulerOrder::ZYX>
constexpr Euler<T, Order> to_euler() const;
```

- `identity();`: Returns the identity rotation.

```cpp
static constexpr DCM identity();
```

- `rotate_x(angle);`: Returns the rotation by `angle` [rad] about X.

```cpp
static constexpr DCM rotate_x(T angle);
```

- `rotate_y(angle);`: Returns the rotation by `angle` [rad] about Y.

```cpp
static constexpr DCM rotate_y(T angle);
```

- `rotate_z(angle);`: Returns the rotation by `angle` [rad] about Z.

```cpp
static constexpr DCM rotate_z(T angle);
```

- `from_axis_angle(axis, angle, eps);`: Returns the rotation by `angle` about `axis` (Rodrigues's formula), or nothing for a zero axis.

```cpp
static constexpr damp::optional<DCM> from_axis_angle(const Vec3<T>& axis, T angle, T eps = T{0});
```

The axis is normalized internally, so any nonzero axis is valid — its length carries no meaning and short axes (e.g. small rotation vectors from iterative solvers) are kept. `eps` is an optional linear floor in the caller's units ($\|a\| \le \varepsilon$ rejected); the default 0 rejects only a zero axis.

| Argument | Meaning |
| --- | --- |
| `axis` | Rotation axis (normalized internally). |
| `angle` | Rotation angle [rad]. |
| `eps` | Linear axis-length floor (default 0). |

Returns: DCM, or nullopt if ‖axis‖ ≤ eps, or an entry of the axis, the angle, or eps is not finite.

- `from_euler(e);`: Returns the rotation of Euler angles in sequence `Order`.

```cpp
template<EulerOrder Order>
static constexpr DCM<T> from_euler(const Euler<T, Order>& e);
```

- `from_quaternion(q);`: Returns the rotation of a quaternion, normalized first.

```cpp
static constexpr DCM<T> from_quaternion(const Quaternion<T>& q);
```

## Euler

Holds the three angles of an intrinsic Euler sequence `Order`, by default `ZYX`: yaw, pitch, and roll.

The angles are `angle1`, `angle2`, and `angle3`, about the sequence's axes in turn. For `ZYX` they are yaw, pitch, and roll, which `yaw()`, `pitch()`, and `roll()` name. For `XYZ` they are the rotations about X, Y′, and Z″; this is not URDF / ROS `rpy`, which is `EulerZYX{yaw, pitch, roll}`.

| Field | Type | Meaning |
| --- | --- | --- |
| `angle1` | `T` | First rotation about the sequence's first axis [rad]. |
| `angle2` | `T` | Second rotation [rad]. |
| `angle3` | `T` | Third rotation [rad]. |

- `Euler(a1, a2, a3);`: Makes the angles of the sequence's three rotations [rad]: yaw, pitch, and roll for `ZYX`.

```cpp
constexpr Euler(T a1, T a2, T a3);
```

- `yaw();`: Returns the yaw [rad], `angle1`, to write (ZYX only).

```cpp
constexpr T& yaw();
```

- `pitch();`: Returns the pitch [rad], `angle2`, to write (ZYX only).

```cpp
constexpr T& pitch();
```

- `roll();`: Returns the roll [rad], `angle3`, to write (ZYX only).

```cpp
constexpr T& roll();
```

- `to_dcm();`: Returns the rotation matrix, the product of the three rotations in sequence order.

```cpp
constexpr DCM<T> to_dcm() const;
```

- `to_quaternion();`: Returns the unit quaternion of these angles, through their `DCM`.

```cpp
constexpr Quaternion<T> to_quaternion() const;
```

- `from_dcm(R);`: Returns the Euler angles in sequence `Order` of a rotation matrix.

```cpp
static constexpr Euler from_dcm(const DCM<T>& R);
```

One Tait–Bryan formula for all six sequences. With axes (i, j, k) and s = +1 for a cyclic order (XYZ, YZX, ZXY), −1 otherwise: $\theta_2 = \operatorname{atan2}(s R_{ik}, \sqrt{R_{jk}^2 + R_{kk}^2})$ (no asin cancellation near ±π/2) and $\theta_3 = \operatorname{atan2}(-s R_{ij}, R_{ii})$. θ₁ is then solved from column j of $R\,R_k(\theta_3)^T = R_i(\theta_1) R_j(\theta_2)$: $\theta_1 = \operatorname{atan2}(s(c_3 R_{kj} + s\,s_3 R_{ki}),\; c_3 R_{jj} + s\,s_3 R_{ji})$. Near gimbal lock θ₃ comes from entries of size cos θ₂ and carries their rounding error, but θ₁ absorbs that error, so the angles reproduce R to rounding at every pitch. At lock (cos θ₂ ≤ ε) θ₃ is set to 0.

- `euler_axes();`: Returns the axis of each of the three rotations in `Order`: 0 for X, 1 for Y, and 2 for Z.

```cpp
static constexpr damp::array<size_t, 3> euler_axes();
```

- `from_quaternion(q);`: Returns the Euler angles in sequence `Order` of a quaternion, through its `DCM`.

```cpp
static constexpr Euler<T, Order> from_quaternion(const Quaternion<T>& q);
```

## Quaternion

Holds a rotation as a unit quaternion (w, x, y, z), composed by the Hamilton product.

Stored as a 4×1 matrix with the scalar part `w` first. It rotates body-frame coordinates into the parent frame, as a `DCM` does: `to_dcm()` gives the matrix R with `q.rotate(v) = R v`. For an orientation and a position together, see `Pose` in damp/kinematics/pose.hpp.

Note

Compare with MATLAB®'s quat2rotm(quat), which gives the same matrix; quat2dcm gives its transpose.

It has every member of `Matrix` too.

- `Quaternion();`: Makes the identity quaternion (1, 0, 0, 0).

```cpp
constexpr Quaternion();
```

- `Quaternion(w_, x_, y_, z_);`: Makes the quaternion (w, x, y, z) as given: call `normalized()` where it is not of unit norm.

```cpp
constexpr Quaternion(T w_, T x_, T y_, T z_);
```

- `Quaternion(Quaternion<U> other);`: Converts a quaternion of another scalar type.

```cpp
template<typename U>
constexpr Quaternion(const Quaternion<U>& other);
```

- `Quaternion(Matrix<4, 1, U> other);`: Makes a quaternion of a 4×1 matrix's entries, as (w, x, y, z).

```cpp
template<typename U>
constexpr Quaternion(const Matrix<4, 1, U>& other);
```

- `w();`: Returns the scalar (real) part w, to write.

```cpp
constexpr T& w();
```

- `x();`: Returns the vector part's x, to write.

```cpp
constexpr T& x();
```

- `y();`: Returns the vector part's y, to write.

```cpp
constexpr T& y();
```

- `z();`: Returns the vector part's z, to write.

```cpp
constexpr T& z();
```

- `as<U>();`: Returns the same quaternion in another scalar type `U`.

```cpp
template<typename U>
constexpr Quaternion<U> as() const;
```

- `norm_squared();`: Returns the squared norm ‖q‖².

```cpp
constexpr T norm_squared() const;
```

- `norm();`: Returns the norm ‖q‖.

```cpp
constexpr T norm() const;
```

- `normalized_safe();`: Returns q scaled to unit norm, or nothing for q = 0.

```cpp
constexpr damp::optional<Quaternion> normalized_safe() const;
```

Direction is defined for any nonzero q, so only a zero (or underflowed) squared norm is rejected — the result does not depend on q's scale.

- `normalize_in_place();`: Scales q to unit norm in place.

```cpp
constexpr bool normalize_in_place();
```

Returns: false for q = 0, which is left unchanged.

- `normalized();`: Returns q scaled to unit norm, or q unchanged for q = 0.

```cpp
constexpr Quaternion normalized() const;
```

- `conjugate();`: Returns the conjugate (w, −x, −y, −z), the inverse rotation for a unit quaternion.

```cpp
constexpr Quaternion conjugate() const;
```

- `inverse();`: Returns the inverse q⁻¹ = q̄ / ‖q‖², or nothing for q = 0.

```cpp
constexpr damp::optional<Quaternion> inverse() const;
```

Returns: Inverse, or nullopt if q = 0.

- `operator*(rhs);`: Composes two rotations by the Hamilton product q ⊗ p: `rhs` first, then this one.

```cpp
constexpr Quaternion operator*(const Quaternion& rhs) const;
```

- `operator*=(rhs);`: Composes `rhs` into this rotation in place, q ← q ⊗ p.

```cpp
constexpr Quaternion& operator*=(const Quaternion& rhs);
```

- `operator*(scalar);`: Scales all four components by `scalar`.

```cpp
constexpr Quaternion operator*(T scalar) const;
```

- `operator/(scalar);`: Divides all four components by `scalar`: one division, its reciprocal scaling the four.

```cpp
constexpr Quaternion operator/(T scalar) const;
```

- `rotate(v);`: Rotates a 3-vector, q v q̄: its body-frame coordinates into the parent frame (q of unit norm).

```cpp
constexpr Vec3<T> rotate(const Vec3<T>& v) const;
```

- `to_dcm();`: Returns the rotation matrix of q, normalized first.

```cpp
constexpr DCM<T> to_dcm() const;
```

- `to_euler();`: Returns the Euler angles of q in sequence `Order`, by default `ZYX`: yaw, pitch, and roll.

```cpp
template<EulerOrder Order = EulerOrder::ZYX>
constexpr Euler<T, Order> to_euler() const;
```

- `to_axis_angle();`: Returns the rotation's unit axis and its angle, the inverse of `from_axis_angle`.

```cpp
constexpr AxisAngle<T> to_axis_angle() const;
```

The angle is in $[0, \pi] $ via $2 \operatorname{atan2}(\|v\|, w)$ (no prior normalize required). `q` and `-q` are the same rotation; `w` is forced non-negative first. Any nonzero vector part gives its own axis (so tiny rotations keep their axis and angle); only an exactly zero vector part defaults the axis to $(1,0,0)$ with angle 0.

- `log();`: Returns the rotation vector, the axis times the angle [rad] (the log map).

```cpp
constexpr Vec3<T> log() const;
```

The inverse of the axis-angle construction: for a nonzero result r, `from_axis_angle(r, ‖r‖)` is ±q, the same rotation. A zero result is the identity rotation.

- `integrate_body_rates(omega, dt);`: Returns q advanced by body rates `omega` over `dt`, to first order: q ⊗ (1, ½ ω Δt), normalized.

```cpp
constexpr Quaternion integrate_body_rates(const Vec3<T>& omega, T dt) const;
```

| Argument | Meaning |
| --- | --- |
| `omega` | Body angular rate [rad/s]. |
| `dt` | Step [s]. |

- `identity();`: Returns the identity, no rotation.

```cpp
static constexpr Quaternion identity();
```

- `from_dcm(R);`: Returns the unit quaternion of a rotation matrix.

```cpp
static constexpr Quaternion from_dcm(const DCM<T>& R);
```

Shepperd's method: it solves first for a component that cannot be small, w where the trace is positive, else the one of the largest diagonal entry. The chosen branch has radicand s² ≥ 1 for any finite 3×3 input, so no tolerance is needed and the result is always a unit quaternion. `R` is not validated: a matrix that is not a rotation (reflection, scaled, sheared) gives some unit quaternion with no defined relation to it.

| Argument | Meaning |
| --- | --- |
| `R` | Rotation matrix (precondition: orthonormal, det = +1). |

Returns: Unit quaternion of `R`.

#### References

- "Quaternion from Rotation Matrix" (Shepperd, 1978)

- `from_euler(e);`: Returns the unit quaternion of Euler angles, through their `DCM`.

```cpp
template<EulerOrder Order>
static constexpr Quaternion from_euler(const Euler<T, Order>& e);
```

- `from_axis_angle(axis, angle, eps);`: Returns the unit quaternion of the rotation by `angle` about `axis`, or nothing for a zero axis.

```cpp
static constexpr damp::optional<Quaternion> from_axis_angle(
    const Vec3<T>& axis,
    T angle,
    T eps = T{0});
```

The axis is taken as `DCM::from_axis_angle` takes it: any nonzero axis is valid, and `eps` is an optional floor on its length (default 0: only a zero axis is refused).

| Argument | Meaning |
| --- | --- |
| `axis` | Rotation axis (normalized internally). |
| `angle` | Rotation angle [rad]. |
| `eps` | Linear axis-length floor (default 0). |

Returns: Unit quaternion, or nullopt if ‖axis‖ ≤ eps, or an entry of the axis, the angle, or eps is not finite.

- `slerp(a, b, t);`: Returns the rotation a fraction `t` of the way from `a` to `b`, the short way round (slerp).

```cpp
static constexpr Quaternion slerp(const Quaternion& a, const Quaternion& b, T t);
```

| Argument | Meaning |
| --- | --- |
| `a` | Start orientation. |
| `b` | End orientation. |
| `t` | Blend in [0,1] (clamped). |

## Transform4

Holds a rigid transform, a rotation and a translation, as a 4×4 homogeneous matrix.

An element of SE(3), for DH parameters and for export, with every member of `Mat4`. To compose poses, `Pose` in damp/kinematics/pose.hpp holds a `Quaternion` and a translation at about half the cost, and converts with `Pose::to_transform4` and `Pose::from_transform4`.

- `Transform4();`: Makes the identity transform.

```cpp
constexpr Transform4();
```

- `Transform4(m);`: Makes a transform of a `Mat4`'s entries as they are, unchecked.

```cpp
constexpr Transform4(const Mat4<T>& m);
```

- `Transform4(rows...);`: Makes a transform of its four rows, every entry given, unchecked.

```cpp
template<size_t... Ns>
constexpr Transform4(const T (&... rows)[Ns]);
```

- `rotation();`: Returns the rotation, the upper-left 3×3 block, as a `DCM`.

```cpp
constexpr DCM<T> rotation() const;
```

- `translation();`: Returns the translation, the last column's first three entries.

```cpp
constexpr Vec3<T> translation() const;
```

- `operator*(rhs);`: Composes two transforms, T·T_rhs: `rhs` first, then this one.

```cpp
constexpr Transform4 operator*(const Transform4& rhs) const;
```

- `operator*=(rhs);`: Composes `rhs` into this transform in place, T ← T·T_rhs.

```cpp
constexpr Transform4& operator*=(const Transform4& rhs);
```

- `transform_point(p);`: Maps a point, R·p + t.

```cpp
constexpr Vec3<T> transform_point(const Vec3<T>& p) const;
```

- `transform_vector(v);`: Maps a free vector, R·v, which the translation does not move.

```cpp
constexpr Vec3<T> transform_vector(const Vec3<T>& v) const;
```

- `inverse();`: Returns the inverse of a rigid transform, [Rᵀ, −Rᵀt; 0 1].

```cpp
constexpr damp::optional<Transform4> inverse() const;
```

Formed from the blocks, with no 4×4 factorization. It returns an `optional`, as `mat::inverse` does, which is never empty for finite input.

- `to_quaternion_translation();`: Returns the rotation as a unit quaternion, and the translation.

```cpp
constexpr damp::pair<Quaternion<T>, Vec3<T>> to_quaternion_translation() const;
```

- `to_euler_translation();`: Returns the rotation as Euler angles in sequence `Order`, by default `ZYX`, and the translation.

```cpp
template<EulerOrder Order = EulerOrder::ZYX>
constexpr damp::pair<Euler<T, Order>, Vec3<T>> to_euler_translation() const;
```

- `matrix();`: Returns the transform as its `Mat4`, to write.

```cpp
constexpr Mat4<T>& matrix();
```

- `identity();`: Returns the identity transform.

```cpp
static constexpr Transform4 identity();
```

- `from_rotation_translation(R, t);`: Returns the transform of a rotation matrix and a translation.

```cpp
static constexpr Transform4 from_rotation_translation(const DCM<T>& R, const Vec3<T>& t);
```

- `from_quaternion_translation(q, t);`: Returns the transform of a quaternion and a translation.

```cpp
static constexpr Transform4 from_quaternion_translation(const Quaternion<T>& q, const Vec3<T>& t);
```

- `from_euler_translation(e, t);`: Returns the transform of Euler angles and a translation.

```cpp
template<EulerOrder Order>
static constexpr Transform4 from_euler_translation(const Euler<T, Order>& e, const Vec3<T>& t);
```

## DirectQuadrature

Holds a quantity's d and q components, on axes that turn with the rotor or the grid.

It behaves as the complex number $d + jq$: `abs()` and `arg()` give its polar form, `conj()` and the product of two pairs treat it as a phasor, and addition and subtraction act on each component. Its scaling convention `C` is part of the type, so dq quantities of different conventions cannot be combined.

| Field | Type | Meaning |
| --- | --- | --- |
| `d` | `T` | d-axis (direct) component. |
| `q` | `T` | q-axis (quadrature) component. |

- `arg();`: Returns the angle atan2(q, d) [rad].

```cpp
constexpr T arg() const;
```

- `abs();`: Returns the magnitude √(d² + q²).

```cpp
constexpr T abs() const;
```

- `operator+=(o);`: Adds `o` to each component in place.

```cpp
constexpr DirectQuadrature& operator+=(const DirectQuadrature& o);
```

- `operator-=(o);`: Subtracts `o` from each component in place.

```cpp
constexpr DirectQuadrature& operator-=(const DirectQuadrature& o);
```

- `operator*=(s);`: Scales both components by `s` in place.

```cpp
constexpr DirectQuadrature& operator*=(T s);
```

- `operator/=(s);`: Divides both components by `s` in place: one division, its reciprocal scaling both.

```cpp
constexpr DirectQuadrature& operator/=(T s);
```

- `operator-();`: Negates both components, (−d, −q).

```cpp
constexpr DirectQuadrature operator-() const;
```

- `conj();`: Returns the complex conjugate d − jq.

```cpp
constexpr DirectQuadrature conj() const;
```

## AlphaBeta

Holds a quantity's α and β components, on two stationary axes.

It behaves as the complex number $\alpha + j\beta$: `abs()` and `arg()` give its polar form, `conj()` and the product of two pairs treat it as a phasor, and addition and subtraction act on each component. Its scaling convention `C` is part of the type, so αβ quantities of different conventions cannot be combined.

| Field | Type | Meaning |
| --- | --- | --- |
| `alpha` | `T` | α-axis component (aligned with phase a). |
| `beta` | `T` | β-axis component (leads α by 90°). |

- `arg();`: Returns the angle atan2(β, α) [rad].

```cpp
constexpr T arg() const;
```

- `abs();`: Returns the magnitude √(α² + β²).

```cpp
constexpr T abs() const;
```

- `operator+=(o);`: Adds `o` to each component in place.

```cpp
constexpr AlphaBeta& operator+=(const AlphaBeta& o);
```

- `operator-=(o);`: Subtracts `o` from each component in place.

```cpp
constexpr AlphaBeta& operator-=(const AlphaBeta& o);
```

- `operator*=(s);`: Scales both components by `s` in place.

```cpp
constexpr AlphaBeta& operator*=(T s);
```

- `operator/=(s);`: Divides both components by `s` in place: one division, its reciprocal scaling both.

```cpp
constexpr AlphaBeta& operator/=(T s);
```

- `operator-();`: Negates both components, (−α, −β).

```cpp
constexpr AlphaBeta operator-() const;
```

- `conj();`: Returns the complex conjugate α − jβ.

```cpp
constexpr AlphaBeta conj() const;
```

## InstantaneousPower

Holds the instantaneous active power p and reactive power q of a three-phase set.

`instantaneous_power` gives it from αβ or dq voltages and currents; `abs()`, `arg()`, and `power_factor()` give the apparent power S, the angle φ, and cos φ. With amplitude-invariant operands it is in true three-phase watts and VAr.

| Field | Type | Meaning |
| --- | --- | --- |
| `p` | `T` | [W] Instantaneous active (real) power. |
| `q` | `T` | [VAr] Instantaneous reactive (Akagi imaginary) power, positive for an inductive load. |

- `abs();`: Returns the apparent power S = √(p² + q²) [VA], the complex power's magnitude.

```cpp
constexpr T abs() const;
```

- `arg();`: Returns the power-factor angle φ = atan2(q, p) [rad].

```cpp
constexpr T arg() const;
```

- `power_factor();`: Returns the power factor cos φ = p / S, in [−1, 1] (0 where S = 0).

```cpp
constexpr T power_factor() const;
```

## SequenceComponents

Holds the zero-, positive-, and negative-sequence phasors of a three-phase set.

The Fortescue decomposition resolves an unbalanced set of three complex phasors into three balanced sets: zero, positive, and negative sequence. Used for unbalanced-grid / fault analysis and for sequence-domain current control.

| Field | Type | Meaning |
| --- | --- | --- |
| `zero` | `complex<T>` | Zero-sequence phasor V₀ (co-phasal). |
| `positive` | `complex<T>` | Positive-sequence phasor V₁ (abc rotation). |
| `negative` | `complex<T>` | Negative-sequence phasor V₂ (acb rotation). |

## EulerOrder

Names the axes of an intrinsic Euler sequence, in the order of its three rotations.

| Value | Meaning |
| --- | --- |
| `XYZ` | X, then Y′, then Z″: R = Rx Ry Rz (Cardan; scipy 'XYZ'). |
| `ZYX` | Z, then Y′, then X″: yaw, pitch, and roll (aerospace; URDF / ROS rpy), R = Rz Ry Rx. |
| `ZXY` | Z, then X′, then Y″: R = Rz Rx Ry. |
| `YXZ` | Y, then X′, then Z″: R = Ry Rx Rz. |
| `YZX` | Y, then Z′, then X″: R = Ry Rz Rx. |
| `XZY` | X, then Z′, then Y″: R = Rx Rz Ry. |

## Convention

Selects the scaling of the Clarke and Park transforms, amplitude-invariant or power-invariant.

| Value | Meaning |
| --- | --- |
| `AmplitudeInvariant` | Keeps the amplitude: \|αβ\| = \|dq\| = the phase peak; p = 3/2·(vα·iα + vβ·iβ). |
| `PowerInvariant` | Keeps the power (Concordia): \|αβ\| = √(3/2) × the phase peak; p = vα·iα + vβ·iβ. |

## Functions

- `operator*(scalar, q);`: Scales all four components of a `Quaternion`, the scalar on the left.

```cpp
template<typename T>
constexpr Quaternion<T> operator*(T scalar, const Quaternion<T>& q);
```

- `operator+(DirectQuadrature a, DirectQuadrature b);`: Adds two pairs, component by component.

```cpp
constexpr DirectQuadrature operator+(DirectQuadrature a, const DirectQuadrature& b);
```

- `operator-(DirectQuadrature a, DirectQuadrature b);`: Subtracts two pairs, component by component.

```cpp
constexpr DirectQuadrature operator-(DirectQuadrature a, const DirectQuadrature& b);
```

- `operator*(DirectQuadrature v, T s);`: Scales both components by `s`.

```cpp
constexpr DirectQuadrature operator*(DirectQuadrature v, T s);
```

- `operator*(T s, DirectQuadrature v);`: Scales both components by `s`, on the left.

```cpp
constexpr DirectQuadrature operator*(T s, DirectQuadrature v);
```

- `operator/(DirectQuadrature v, T s);`: Divides both components by `s`.

```cpp
constexpr DirectQuadrature operator/(DirectQuadrature v, T s);
```

- `operator*(DirectQuadrature x, DirectQuadrature y);`: Multiplies two pairs as the complex numbers d + jq.

```cpp
constexpr DirectQuadrature operator*(const DirectQuadrature& x, const DirectQuadrature& y);
```

- `operator==(const DirectQuadrature&, const DirectQuadrature&);`: Compares both components exactly.

```cpp
constexpr bool operator==(const DirectQuadrature&, const DirectQuadrature&);
```

- `operator+(AlphaBeta a, AlphaBeta b);`: Adds two pairs, component by component.

```cpp
constexpr AlphaBeta operator+(AlphaBeta a, const AlphaBeta& b);
```

- `operator-(AlphaBeta a, AlphaBeta b);`: Subtracts two pairs, component by component.

```cpp
constexpr AlphaBeta operator-(AlphaBeta a, const AlphaBeta& b);
```

- `operator*(AlphaBeta v, T s);`: Scales both components by `s`.

```cpp
constexpr AlphaBeta operator*(AlphaBeta v, T s);
```

- `operator*(T s, AlphaBeta v);`: Scales both components by `s`, on the left.

```cpp
constexpr AlphaBeta operator*(T s, AlphaBeta v);
```

- `operator/(AlphaBeta v, T s);`: Divides both components by `s`.

```cpp
constexpr AlphaBeta operator/(AlphaBeta v, T s);
```

- `operator*(AlphaBeta x, AlphaBeta y);`: Multiplies two pairs as the complex numbers α + jβ.

```cpp
constexpr AlphaBeta operator*(const AlphaBeta& x, const AlphaBeta& y);
```

- `operator==(const AlphaBeta&, const AlphaBeta&);`: Compares both components exactly.

```cpp
constexpr bool operator==(const AlphaBeta&, const AlphaBeta&);
```

- `zero_sequence(abc);`: Returns the zero-sequence (common-mode) part of a three-phase set.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr T zero_sequence(const ColVec<3, T>& abc);
```

The projection onto the all-ones axis. Amplitude-invariant (default): $v_0 = (a + b + c) / 3$. Power-invariant (Concordia): $v_0 = (a + b + c) / \sqrt{3}$.

Equal bias on all three phases lands entirely here and cancels from αβ; independent per-phase offsets still leak into αβ. For four-wire current control, regulate this scalar next to `DirectQuadrature` (Park does not rotate it). Modulation zero-sequence injection is a separate scalar on the pole commands — not this measurement.

| Argument | Meaning |
| --- | --- |
| `abc` | Phase quantities {a, b, c}. |

Returns: Zero-sequence component under convention `C`.

- `clarke_transform(abc);`: Transforms three phase quantities abc into the stationary αβ frame (Clarke).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr AlphaBeta<T, C> clarke_transform(const ColVec<3, T>& abc);
```

A projection onto the plane orthogonal to the common mode. Amplitude-invariant by default:

$$
\alpha = \frac{2a - b - c}{3}, \qquad \beta = \frac{b - c}{\sqrt{3}}
$$

Power-invariant (Concordia) uses orthonormal √(2/3) scaling on the αβ plane. Common-mode content cancels from αβ; use `zero_sequence` when the residual is needed (four-wire, diagnostics).

| Argument | Meaning |
| --- | --- |
| `abc` | Phase quantities {a, b, c}. |

Returns: αβ components tagged with convention `C`.

Note

Compare with MATLAB®'s Clarke Transform block (Motor Control Blockset).

- `inverse_clarke_transform(ab, zero);`: Transforms αβ quantities back into three phases abc (inverse Clarke).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr ColVec<3, T> inverse_clarke_transform(const AlphaBeta<T, C>& ab, T zero = T{0});
```

Reconstructs three phases from αβ and an optional zero-sequence scalar (default 0, three-wire). The convention is the αβ type's. Amplitude-invariant adds `zero` to every phase; power-invariant uses the transpose of the orthonormal forward matrix.

| Argument | Meaning |
| --- | --- |
| `ab` | αβ components. |
| `zero` | Zero-sequence under the same convention as `ab` (default 0). |

Returns: Phase quantities {a, b, c}.

Note

Compare with MATLAB®'s Inverse Clarke Transform block (Motor Control Blockset).

- `park_transform(AlphaBeta<T, C> ab, T theta);`: Rotates αβ quantities into the dq frame at the electrical angle θ (Park).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr DirectQuadrature<T, C> park_transform(const AlphaBeta<T, C>& ab, T theta);
```

Rotates the stationary αβ frame into the rotor-synchronous dq frame, at the cost of one `damp::sincos` and four products. The rotation does not depend on the scaling, so the convention passes through on the type:

$$
d =  \alpha\cos\theta + \beta\sin\theta, \qquad
   q = -\alpha\sin\theta + \beta\cos\theta
$$

`theta` is the electrical angle of the d-axis in the αβ plane: a pure αβ space vector at angle `theta` maps to `(d, q) = (|v|, 0)`. The q-axis leads d by +90° electrical (standard FOC / IEEE d–q). With amplitude-invariant scaling, a constant positive $q$ (and $d = 0$) produces a positive-sequence abc set that leads the d-axis by 90° (for θ = ωt, phase a = q·cos(ωt + 90°)).

| Argument | Meaning |
| --- | --- |
| `ab` | αβ components. |
| `theta` | Rotor / d-axis electrical angle [rad]. |

Returns: dq components (same convention as `ab`).

Note

Compare with MATLAB®'s Park Transform block (Motor Control Blockset).

- `park_transform(ab, sc);`: Rotates αβ quantities into the dq frame at the angle whose sine and cosine are already taken (Park).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
constexpr DirectQuadrature<T, C> park_transform(const AlphaBeta<T, C>& ab, const S& sc);
```

Four products and no trigonometry: take `sincos` or `sincos_turns` once per tick and pass it to this and to `inverse_park_transform`, so the tick computes one sine and cosine for both.

Only a named `SinCos` reaches it, from `sincos`, `sincos_turns`, or `SinCos{.sin = s, .cos = c}`: bare braces, `park_transform(ab, {c, s})`, do not compile, so the sine and cosine are never read in the wrong order. The other transforms that take a `SinCos` refuse them too.

```cpp
const auto sc   = sincos_turns(theta.electrical(kPolePairs));
const auto i_dq = park_transform(clarke_transform(i_abc), sc);
// ... the current loops give v_dq
const auto v_ab = inverse_park_transform(v_dq, sc);
```

| Argument | Meaning |
| --- | --- |
| `ab` | αβ components. |
| `sc` | The sine and cosine of the d-axis electrical angle, a named `SinCos` (bare braces do not compile). |

Returns: dq components (same convention as `ab`).

Note

Compare with MATLAB®'s Park Transform block, which takes sin θ and cos θ by default.

- `park_transform(AlphaBeta<T, C> ab, TurnPhase<T> theta);`: Rotates αβ quantities into the dq frame at an angle kept in turns (Park).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr DirectQuadrature<T, C> park_transform(const AlphaBeta<T, C>& ab, TurnPhase<T> theta);
```

Takes the sine and cosine with `sincos_turns`, whose reduction of the angle is exact, so no 2π is multiplied in and none rounds.

| Argument | Meaning |
| --- | --- |
| `ab` | αβ components. |
| `theta` | Rotor / d-axis electrical angle, in turns. |

Returns: dq components (same convention as `ab`).

- `inverse_park_transform(DirectQuadrature<T, C> dq, T theta);`: Rotates dq quantities back into the stationary αβ frame (inverse Park).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr AlphaBeta<T, C> inverse_park_transform(const DirectQuadrature<T, C>& dq, T theta);
```

The exact inverse of `park_transform`, under the same d-axis / +90° q-lead convention:

$$
\alpha = d\cos\theta - q\sin\theta, \qquad
   \beta  = d\sin\theta + q\cos\theta
$$

| Argument | Meaning |
| --- | --- |
| `dq` | dq components. |
| `theta` | Rotor / d-axis electrical angle [rad]. |

Returns: αβ components (same convention as `dq`).

Note

Compare with MATLAB®'s Inverse Park Transform block (Motor Control Blockset).

- `inverse_park_transform(dq, sc);`: Rotates dq quantities back into the stationary αβ frame at the angle whose sine and cosine are already taken (inverse Park).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
constexpr AlphaBeta<T, C> inverse_park_transform(const DirectQuadrature<T, C>& dq, const S& sc);
```

Four products and no trigonometry: pass the `sincos` that `park_transform` took in the same tick.

| Argument | Meaning |
| --- | --- |
| `dq` | dq components. |
| `sc` | The sine and cosine of the d-axis electrical angle, a named `SinCos` (bare braces do not compile). |

Returns: αβ components (same convention as `dq`).

Note

Compare with MATLAB®'s Inverse Park Transform block, which takes sin θ and cos θ by default.

- `inverse_park_transform(DirectQuadrature<T, C> dq, TurnPhase<T> theta);`: Rotates dq quantities back into the stationary αβ frame at an angle kept in turns (inverse Park).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr AlphaBeta<T, C> inverse_park_transform(
    const DirectQuadrature<T, C>& dq,
    TurnPhase<T> theta);
```

Takes the sine and cosine with `sincos_turns`, whose reduction of the angle is exact.

| Argument | Meaning |
| --- | --- |
| `dq` | dq components. |
| `theta` | Rotor / d-axis electrical angle, in turns. |

Returns: αβ components (same convention as `dq`).

- `clarke_park_transform(ColVec<3, T> abc, T theta);`: Transforms three phase quantities abc into the dq frame, Clarke then Park.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr DirectQuadrature<T, C> clarke_park_transform(const ColVec<3, T>& abc, T theta);
```

Maps three-phase stationary quantities to the rotor frame: the measurement side of an FOC loop.

| Argument | Meaning |
| --- | --- |
| `abc` | Phase quantities {a, b, c}. |
| `theta` | Rotor electrical angle [rad]. |

Returns: dq components tagged with convention `C`.

- `clarke_park_transform(abc, sc);`: Transforms three phase quantities abc into the dq frame at the angle whose sine and cosine are already taken, Clarke then Park.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
constexpr DirectQuadrature<T, C> clarke_park_transform(const ColVec<3, T>& abc, const S& sc);
```

| Argument | Meaning |
| --- | --- |
| `abc` | Phase quantities {a, b, c}. |
| `sc` | The sine and cosine of the rotor electrical angle, a named `SinCos` from `sincos` or `sincos_turns`. |

Returns: dq components tagged with convention `C`.

- `clarke_park_transform(ColVec<3, T> abc, TurnPhase<T> theta);`: Transforms three phase quantities abc into the dq frame at an angle kept in turns, Clarke then Park.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr DirectQuadrature<T, C> clarke_park_transform(const ColVec<3, T>& abc, TurnPhase<T> theta);
```

| Argument | Meaning |
| --- | --- |
| `abc` | Phase quantities {a, b, c}. |
| `theta` | Rotor electrical angle, in turns, its sine and cosine taken with `sincos_turns`. |

Returns: dq components tagged with convention `C`.

- `inverse_park_clarke_transform(DirectQuadrature<T, C> dq, T theta, T zero);`: Transforms dq quantities back into three phases abc, inverse Park then inverse Clarke.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr ColVec<3, T> inverse_park_clarke_transform(
    const DirectQuadrature<T, C>& dq,
    T theta,
    T zero = T{0});
```

Maps rotor-frame quantities to three phases: the command side of an FOC loop. The convention is the input type's, and the optional `zero` is the same scalar as `inverse_clarke_transform` takes (default 0).

| Argument | Meaning |
| --- | --- |
| `dq` | dq components. |
| `theta` | Rotor electrical angle [rad]. |
| `zero` | Zero-sequence under the same convention as `dq` (default 0). |

Returns: Phase quantities {a, b, c}.

- `inverse_park_clarke_transform(dq, sc, zero);`: Transforms dq quantities back into three phases abc at the angle whose sine and cosine are already taken, inverse Park then inverse Clarke.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
constexpr ColVec<3, T> inverse_park_clarke_transform(
    const DirectQuadrature<T, C>& dq,
    const S& sc,
    T zero = T{0});
```

| Argument | Meaning |
| --- | --- |
| `dq` | dq components. |
| `sc` | The sine and cosine of the rotor electrical angle, a named `SinCos` from `sincos` or `sincos_turns`. |
| `zero` | Zero-sequence under the same convention as `dq` (default 0). |

Returns: Phase quantities {a, b, c}.

- `inverse_park_clarke_transform(DirectQuadrature<T, C> dq, TurnPhase<T> theta, T zero);`: Transforms dq quantities back into three phases abc at an angle kept in turns, inverse Park then inverse Clarke.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr ColVec<3, T> inverse_park_clarke_transform(
    const DirectQuadrature<T, C>& dq,
    TurnPhase<T> theta,
    T zero = T{0});
```

| Argument | Meaning |
| --- | --- |
| `dq` | dq components. |
| `theta` | Rotor electrical angle, in turns, its sine and cosine taken with `sincos_turns`. |
| `zero` | Zero-sequence under the same convention as `dq` (default 0). |

Returns: Phase quantities {a, b, c}.

- `instantaneous_power(AlphaBeta<T, C> v, AlphaBeta<T, C> i);`: Computes the instantaneous active and reactive power of αβ voltages and currents (Akagi's p–q theory).

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr InstantaneousPower<T> instantaneous_power(
    const AlphaBeta<T, C>& v,
    const AlphaBeta<T, C>& i);
```

From the αβ voltage and current vectors:

$$
p = k\,(v_\alpha i_\alpha + v_\beta i_\beta), \qquad
   q = k\,(v_\beta i_\alpha - v_\alpha i_\beta)
$$

$p$ is the real power transferred; $q$ is the (Akagi) imaginary power that circulates between phases without net transfer. The scale factor $k$ is fixed by the operands' convention: $3/2$ for amplitude-invariant, so the result is true three-phase watts and VAr, and $1$ for power-invariant. Voltage and current must share that convention, which their types enforce. $q$ has the complex-power sign $\operatorname{Im}(V I^*)$, positive for an inductive load. The 1984 paper defines $q$ with the opposite sign; the sign here is the one used by Akagi, Watanabe, and Aredes (2007).

| Argument | Meaning |
| --- | --- |
| `v` | αβ voltages. |
| `i` | αβ currents, of the same convention. |

Returns: p [W] and q [VAr].

#### References

- "Instantaneous Power Theory and Applications to Power Conditioning" (Akagi, Watanabe, Aredes, 2007)
- "Instantaneous Reactive Power Compensators Comprising Switching Devices without Energy Storage Components" (Akagi, Kanazawa, Nabae, 1984), IEEE Trans. Ind. Appl. IA-20(3)

- `instantaneous_power(DirectQuadrature<T, C> v, DirectQuadrature<T, C> i);`: Computes the instantaneous active and reactive power of dq voltages and currents.

```cpp
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr InstantaneousPower<T> instantaneous_power(
    const DirectQuadrature<T, C>& v,
    const DirectQuadrature<T, C>& i);
```

The rotor-frame form of `instantaneous_power` on αβ:

$$
p = k\,(v_d i_d + v_q i_q), \qquad q = k\,(v_q i_d - v_d i_q)
$$

Equivalent to the αβ form (both are frame-invariant scalars); use whichever frame the signals are already in. Convention (hence $k$) comes from the operands' type.

- `symmetrical_components(abc);`: Resolves three phase phasors into their zero-, positive-, and negative-sequence components (Fortescue).

```cpp
template<typename T = float>
constexpr SequenceComponents<T> symmetrical_components(const ColVec<3, complex<T>>& abc);
```

Decomposes three complex phase phasors into zero/positive/negative sequence with the operator $a = e^{j2\pi/3}$:

$$
\begin{bmatrix} V_0 \\ V_1 \\ V_2 \end{bmatrix}
   = \frac{1}{3}
   \begin{bmatrix} 1 & 1 & 1 \\ 1 & a & a^2 \\ 1 & a^2 & a \end{bmatrix}
   \begin{bmatrix} V_a \\ V_b \\ V_c \end{bmatrix}
$$

| Argument | Meaning |
| --- | --- |
| `abc` | Three-phase phasors {Va, Vb, Vc}. |

Returns: Sequence components {zero, positive, negative}.

#### References

- https://en.wikipedia.org/wiki/Symmetrical_components
- "Method of Symmetrical Co-ordinates Applied to the Solution of Polyphase Networks" (Fortescue, 1918), Trans. AIEE 37(2)

- `inverse_symmetrical_components(s);`: Recombines zero-, positive-, and negative-sequence components into three phase phasors.

```cpp
template<typename T = float>
constexpr ColVec<3, complex<T>> inverse_symmetrical_components(const SequenceComponents<T>& s);
```

Recombines sequence components back into phase phasors:

$$
\begin{bmatrix} V_a \\ V_b \\ V_c \end{bmatrix}
   = \begin{bmatrix} 1 & 1 & 1 \\ 1 & a^2 & a \\ 1 & a & a^2 \end{bmatrix}
   \begin{bmatrix} V_0 \\ V_1 \\ V_2 \end{bmatrix}
$$

| Argument | Meaning |
| --- | --- |
| `s` | Sequence components {zero, positive, negative}. |

Returns: Three-phase phasors {Va, Vb, Vc}.

#### References

- https://en.wikipedia.org/wiki/Symmetrical_components

## Other names

| Name | What it is |
| --- | --- |
| `EulerZYX` | Names the aerospace yaw, pitch, and roll (ψ, θ, φ), R = Rz(ψ) Ry(θ) Rx(φ); also URDF / ROS rpy as {y, p, r}. |
| `EulerXYZ` | Names the intrinsic X-Y′-Z″ angles, R = Rx(θ₁) Ry(θ₂) Rz(θ₃); not URDF / ROS rpy, which is `EulerZYX`. |
| `Transform4f` | `Transform4<float>` |
| `Transform4d` | `Transform4<double>` |
| `SE3` | Names `Transform4` by its group, SE(3). |
| `SE3f` | `Transform4<float>` |
| `SE3d` | `Transform4<double>` |
| `Quatf` | `Quaternion<float>` |
| `Quatd` | `Quaternion<double>` |
| `Vec3f` | `Vec3<float>` |
| `Vec3d` | `Vec3<double>` |
| `DCMf` | `DCM<float>` |
| `DCMd` | `DCM<double>` |
| `SO3` | Names `DCM` by its group, SO(3). |
| `SO3f` | `DCM<float>` |
| `SO3d` | `DCM<double>` |
| `EulerZYXf` | `EulerZYX<float>` |
| `EulerZYXd` | `EulerZYX<double>` |
| `EulerXYZf` | `EulerXYZ<float>` |
| `EulerXYZd` | `EulerXYZ<double>` |

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017): the Hamilton product and active rotations, the convention used here
- "Representing Attitude: Euler Angles, Unit Quaternions, and Rotation Vectors" (Diebel, 2006): the passive attitude matrix, the transpose of a `DCM`
- https://en.wikipedia.org/wiki/Alpha%E2%80%93beta_transformation
- https://en.wikipedia.org/wiki/Direct-quadrature-`zero_transformation`
