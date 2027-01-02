# LuGre

Runs a dynamic friction model, with presliding and breakaway as well as steady sliding.

Header <damp/systems/friction.hpp>, Category Nonlinear models

## Description

Its one state is the average deflection z of the contact's bristles. Before breakaway the contact acts as a stiff spring. At a steady speed the friction is the Stribeck curve, `stribeck_force`. The force is continuous through zero speed, with no smoothing. Its parameters are a `FrictionSpec`, whose first four `design::fit_friction` finds from steady speeds. Call `step(v, dt)` once per tick with the sliding speed: it returns the friction force, which opposes the motion. Use it as a plant model in a simulation, or run it on the reference speed and add its force to the command as feedforward.

```cpp
constexpr float kTs = 1e-3f;
static constinit LuGre friction{FrictionSpec{.Fc = 0.5f, .Fs = 0.7f, .vs = 0.005f, .sigma0 = 1e5f, .sigma1 = 300.0f}};
// each tick, as feedforward: u += friction.step(v_ref, kTs);
```

A call with a state and an input, `friction(z, v)`, is the model itself, $\dot z$, and `friction.force(z, v)` is its output F. They are the `Dynamics` and the `Measurement` that `design::linearize`, an `ExtendedKalmanFilter`, or a simulation take, alone or inside the model of an axis. They do not read or change the state `step()` runs on. The bristles relax at the rate $\sigma_0 |v| / g(v)$, so an explicit integrator needs a step well below its inverse. `step()` does not.

```cpp
constexpr double kMass = 2.0; // [kg]
const LuGre friction{FrictionSpec{.Fc = 0.5, .Fs = 0.7, .vs = 0.005, .sigma0 = 1e5, .sigma1 = 300.0}};
// a mass on the contact: x = [v, z], u = [push]
const auto axis = [friction](const ColVec<2>& x, const ColVec<1>& u) {
    return ColVec{(u[0] - friction.force(x[1], x[0])) / kMass, friction(ColVec{x[1]}, ColVec{x[0]})[0]};
};
```

Parameters that are not `valid()` do not compile where the model is constant-evaluated. At run time the model is then not `valid()` and its force is 0. With σ₀ = 0 or Fc = 0 there are no bristles, and `step()` returns $F_v v$ alone.

## Construction

- `LuGre();`: Constructs a model without friction: its force is 0.

```cpp
constexpr LuGre();
```

- `LuGre(params);`: From its parameters, at rest with the bristles relaxed. Parameters that are not `valid()` do not compile when constant-evaluated.

```cpp
constexpr LuGre(const FrictionSpec<T>& params);
```

## Object functions

- `step(v, dt);`: Advances the model over `dt` at the speed `v`, and returns the friction force, which opposes the motion.

```cpp
constexpr T step(T v, T dt);
```

| Argument | Meaning |
| --- | --- |
| `v` | Sliding speed; one that is not finite returns the current force without advancing. |
| `dt` | Step [s]; one that is not finite and positive returns the current force without advancing. |

- `valid();`: True when the parameters are ones a contact can have (`FrictionSpec::valid`).

```cpp
constexpr bool valid() const;
```

- `operator()(z, v);`: Evaluates the model as a Dynamics, ż = f(z, v): the bristles' rate at the deflection `z` and the sliding speed `v`.

```cpp
constexpr ColVec<1, T> operator()(const ColVec<1, T>& z, const ColVec<1, T>& v) const;
```

It neither reads nor changes the state `step()` runs on. It is 0 without bristles.

- `force(z, v);`: Returns the model's output F = h(z, v): the friction force at the deflection `z` and the sliding speed `v`, whatever state `step()` runs on.

```cpp
constexpr T force(T z, T v) const;
```

- `force();`: The friction force the last `step()` returned.

```cpp
constexpr T force() const;
```

- `deflection();`: The bristles' deflection z [units of v times s].

```cpp
constexpr T deflection() const;
```

- `params();`: The parameters it runs.

```cpp
constexpr const FrictionSpec<T>& params() const;
```

- `reset(z0);`: Restarts from a deflection of the bristles, 0 (relaxed) when left out.

```cpp
constexpr bool reset(T z0 = T{0});
```

| Argument | Meaning |
| --- | --- |
| `z0` | Deflection to start from. |

Returns: False, nothing changed, for one that is not finite.

## Related functions

The functions of its header are on Dynamics, measurements, and friction.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |

## Algorithm

With the sliding level $g(v) = F_c + (F_s - F_c)\,e^{-(v/v_s)^2}$ (`stribeck_level`), the model is

$$
\dot z = v - \frac{\sigma_0 |v|}{g(v)}\, z, \qquad
   F = \sigma_0 z + \sigma_1(v)\,\dot z + F_v v, \qquad
   \sigma_1(v) = \sigma_1 e^{-(v/v_d)^2}.
$$

The fading $\sigma_1(v)$ keeps the model passive, which matters inside a feedback loop. `vd` at 0 or below is the original model, with a constant $\sigma_1$.

At a speed held over the step, $\dot z$ is linear in $z$, and `step()` takes the exact exponential $z \leftarrow z + (z_{ss} - z)(1 - e^{-a\,dt})$, with $a = \sigma_0 |v| / g(v)$ and $z_{ss} = \operatorname{sign}(v)\, g(v)/\sigma_0$. It is stable at any dt, however stiff the bristles are.

## References

- "A New Model for Control of Systems with Friction" (Canudas de Wit, Olsson, Åström, Lischinsky, 1995), IEEE TAC 40(3), https://doi.org/10.1109/9.376053
- "Friction Models and Friction Compensation" (Olsson, Åström, Canudas de Wit, Gäfvert, Lischinsky, 1998), Eur. J. Control 4(3), §3.6: the velocity-dependent σ₁
