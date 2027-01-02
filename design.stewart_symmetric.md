# design::stewart_symmetric

Designs a Stewart platform of the common symmetric hexagonal kind, its anchors placed from two radii and two half-angles.

Header <damp/kinematics/stewart.hpp>, Category Robot kinematics

## Description

- `design::stewart_symmetric(geometry);`: Designs the symmetric platform from two radii and two half-angles.

```cpp
template<typename T>
constexpr StewartResult<T> design::stewart_symmetric(
    const kinematics::SymmetricStewartGeometry<T>& geometry);
```

The base pairs are centered on 0°/120°/240° and the platform pairs on 60°/180°/300°. The two legs of a base pair go to the two platform pairs beside it, one each way round, to the anchor on their side (the classic 6-6 rig): leg 2k from 120°·k − β to 120°·k − 60° + α, leg 2k+1 from 120°·k + β to 120°·k + 60° − α, with β and α the base and platform half-angles. Every leg has the same length at home, and equal half-angles are a sound rig.

Half-angles that add up to 60°, or to 60° and a multiple of 180°, are singular and refused: the platform is then a scaled copy of the base, leg for leg. The home Jacobian's determinant times the six leg lengths goes as $\sin^3(\alpha + \beta - 60^\circ)$, so keep the sum well away from it: from 30° to 50° that falls 24 times.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `geometry` | `kinematics::SymmetricStewartGeometry<T>` | The two circles, the half-angles, the home height, and the legs' limits. |

## Output arguments

The platform, a `StewartResult` for a `kinematics::StewartPlatform` to run.

| Member | Meaning |
| --- | --- |
| `geometry` | The rig. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok; `invalid_parameter` (geometry, home outside the legs' limits) or singular (home Jacobian). |

#### Functions

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr StewartResult<U> as() const;
```

The result runs as `StewartPlatform`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A radius that is not positive, a value that is not finite, two anchors at one place, or a leg outside its limits at home. |
| `singular` | Half-angles that add up to 60°. |

## Examples

flight_simulator

Flight simulator on a Stewart platform: what the pilot should feel, the legs that give it, and one LQG for the six of them, as the firmware deploys them
