# design::fit_friction

Fits the Stribeck friction curve of an axis to the forces that hold it at a set of steady speeds. Run the axis at constant speeds in both directions, under a velocity loop, and record the steady force or torque at each. The result's `.params` is a `FrictionParams`: the Coulomb level $F_c$, the breakaway level $F_s$, the Stribeck speed $v_s$, and the viscous coefficient $F_v$. Use it with `stribeck_force`, for friction feedforward for example.

Header <damp/estimation/friction_identification.hpp>, Category Identification and adaptation

## Example

```cpp
damp::array<double, 24> v{}; // speeds, in both directions
damp::array<double, 24> F{}; // the steady force at each
// after the sweep has filled both:
const auto fit = design::fit_friction(v, F);
if (fit.success) {
    const double v_ref = 0.1;                              // [m/s] the speed commanded
    const double F_ff = stribeck_force(fit.params, v_ref); // its friction, fed forward
}
```

## Description

- `design::fit_friction(speed, force);`: Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds.

```cpp
template<typename T, size_t N>
constexpr FrictionFitResult<T> design::fit_friction(
    const damp::array<T, N>& speed,
    const damp::array<T, N>& force);
```

`LuGre` also needs the presliding stiffness σ₀ and damping σ₁, which steady speeds do not show. They come from a test at small displacements. With σ₀ = 0 its `step()` returns $F_v v$ alone.

Samples at zero speed or that are not finite are skipped. At rest the force is anything up to the breakaway level, which does not measure steady sliding.

The fit reports a Stribeck dip ($F_s > F_c$) only when the data resolve one: measured speeds on both sides of $v_s$, and a fit enough better than the curve without a dip to pay for its two extra parameters. Otherwise the dip is below the slowest speed measured, or is noise, and the fit gives $F_s = F_c$. A dip also needs measured speeds past $2 v_s$, where its term is below 2 % of $F_s - F_c$. Without them $F_c$ and $F_v$ cannot be told apart, and the fit fails. More points at low speed sharpen $v_s$.

On data without a dip, the noise passes for one in about one sweep out of n, with n the number of samples. The fit then reports a dip, or fails when its $v_s$ is above half the fastest speed.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `speed` | `damp::array<T, N>` | Steady speeds, in both directions, in any unit. |
| `force` | `damp::array<T, N>` | Steady force or torque that holds each speed, in any unit. |

## Output arguments

Fit (`FrictionFitResult`) holding the parameters, the offset, the residual, and the status.

| Member | Meaning |
| --- | --- |
| `params` | Fc, Fs, vs, and Fv fitted; σ₀, σ₁, and vd are 0, since steady speed does not show them. |
| `offset` | Force in the data that does not depend on the direction, such as gravity on a vertical axis or a sensor's offset. It is the same as a Coulomb level that differs between the directions, Fc ± offset, and is not part of `params`. |
| `rms_residual` | RMS of what the curve does not explain, in the force's unit. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the fit failed. |

#### Functions

- `as<U>();`: Returns the same fit in another scalar.

```cpp
template<typename U>
constexpr FrictionFitResult<U> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | Fewer than two usable samples in one of the directions, or fewer than five in all. |
| `singular` | The speeds do not identify the curve. Either there is one speed alone in each direction, which cannot tell $F_c$ from $F_v$, or there is a Stribeck dip with no speed past $2 v_s$, on fewer than four speeds, on fewer than five counted with their direction, or down to $F_c = 0$, which no friction model has. |

## Algorithm

The curve is

$$
F(v) = \left(F_c + (F_s - F_c)\,e^{-(v/v_s)^2}\right)\operatorname{sign}(v) + F_v v + F_0,
$$

with $F_0$ the offset. At a fixed $v_s$ it is linear in $F_c$, $F_s - F_c$, $F_v$, and $F_0$, which a least-squares solve gives, with the first three held at 0 or above exactly. The fit searches for $v_s$ over a logarithmic grid from half the slowest to the fastest measured speed, then refines it by golden section around the best grid point. The number of evaluations is fixed. The Bayesian information criterion decides whether the data resolve a dip.

## References

- "Friction Models and Friction Compensation" (Olsson, Åström, Canudas de Wit, Gäfvert, Lischinsky, 1998), Eur. J. Control 4(3): the static map and its steady-velocity identification
