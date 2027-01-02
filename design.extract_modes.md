# design::extract_modes

Extracts the resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each.

Header <damp/identification/frequency_response.hpp>, Category System identification

## Overview

Use them to place a `design::notch`, for example. The table is the one a `FrequencyResponseEstimator` measured, its frequencies in ascending order. Each resonance is a `ResonantMode`: its frequency `.frequency` (and `.omega_n` in rad/s), its damping ratio `.damping_ratio`, its peak `.gain` (|G| there), and `.valid`.

## Example

```cpp
// frf: a FrequencyResponseEstimator whose table is measured, at kTs
const auto modes = design::extract_modes<1>(frf.table(), {.min_coherence = 0.9f});
if (modes.success) {
    // A notch on the strongest resonance, as wide as its half-power band 2ζf: Q = 1/(2ζ)
    const ResonantMode<float>& mode = modes.modes[0];
    const auto notch = design::notch(
        design::ResonanceSpec<float>{.center = mode.frequency, .Q = 1.0f / (2.0f * mode.damping_ratio)},
        static_cast<float>(kTs));
}
```

## Description

- `design::extract_modes<MaxModes>(table, spec);`: Finds at most MaxModes local maxima of |G| in the table, the highest first.

```cpp
template<size_t MaxModes, typename T = float, size_t NFreq>
constexpr ModeExtractorResult<MaxModes, T> design::extract_modes(
    const damp::array<FRFPoint<T>, NFreq>& table,
    const ModeExtractorSpec<T>& spec = {});
```

A resonance is a point whose |G| is above its left neighbor's and not below its right one's. Its frequency is the point's own, so space the table's points closely around a resonance.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `MaxModes` | template argument, `size_t` | Most resonances to keep: `extract_modes<2>(table)`. |
| `table` | `damp::array<FRFPoint<T>, NFreq>` | The measured points, in ascending order of frequency, at least 3. |
| `spec` | `ModeExtractorSpec<T>` | Which peaks are kept; left out, every one whose bandwidth the table shows. |

## Output arguments

The resonances (`ModeExtractorResult`), the highest |G| first. `success` is false when there is none.

| Member | Meaning |
| --- | --- |
| `modes` | The modes found, the first count entries: peaks from the highest \|G\| down, valleys from the lowest up. |
| `count` | Number of modes found, at most MaxModes. |
| `success` | True when at least one mode was found. |

#### Functions

- `as<U>();`: Returns the same modes in another scalar.

```cpp
template<typename U>
constexpr ModeExtractorResult<MaxModes, U> as() const;
```

## Algorithm

The damping ratio comes from the half-power bandwidth, $\zeta \approx \Delta f / (2 f_n)$, with $\Delta f$ the width of the peak where $|G| = |G|_{peak}/\sqrt{2}$, interpolated linearly between the points. It is approximate on a coarse table and holds for light damping.

## References

- "Vibration Testing: Theory and Practice" (McConnell, 1995)

## Examples

resonance_notch

A notch from a measured resonance — the nameplate, the stepped sine and its estimator, and the notch (single source of truth)
