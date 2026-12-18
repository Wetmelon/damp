# design::extract_modes

Extracts the resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each. Use them to place a `design::notch`, for example. The table is the one a `FrequencyResponseEstimator` measured, its frequencies in ascending order.

Header <damp/estimation/frequency_response.hpp>, Category Identification

## Description

- `design::extract_modes<NFreq, MaxModes>(table, cfg);`: Finds at most MaxModes local maxima of |G| in the table, the highest first.

```cpp
template<size_t NFreq, size_t MaxModes, typename T = float>
constexpr ModeExtractorResult<MaxModes, T> design::extract_modes(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorConfig<T>& cfg = {});
```

```cpp
// frf is a FrequencyResponseEstimator<41> whose table is measured
const auto modes = design::extract_modes<41, 2>(frf.table(), {.min_prominence = 0.1f}); // at most 2 of 41 points
// if (modes.success): modes.modes[0].frequency_hz, .zeta and .peak_gain are the strongest resonance's
```

A resonance is a point whose |G| is above its left neighbor's and not below its right one's. Its frequency is the point's own, so space the table's points closely around a resonance.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NFreq` | template argument, `size_t` | Number of points in the table, given before MaxModes. |
| `MaxModes` | template argument, `size_t` | Most resonances to keep. The call gives the table's length first: `extract_modes<NFreq, MaxModes>(table)`. |
| `table` | `damp::array<FrfPoint<T>, NFreq>` | The measured points, in ascending order of frequency, at least 3. |
| `cfg` | `ModeExtractorConfig<T>` | Which peaks are kept; left out, every one whose bandwidth the table shows. |

## Output arguments

The resonances (`ModeExtractorResult`), the highest |G| first. `success` is false when there is none.

| Member | Meaning |
| --- | --- |
| `modes` | The modes found, the first count entries: peaks from the highest \|G\| down, valleys from the lowest up. |
| `count` | Number of modes found, at most MaxModes. |
| `success` | True when at least one mode was found. |

## Algorithm

The damping ratio comes from the half-power bandwidth, $\zeta \approx \Delta f / (2 f_n)$, with $\Delta f$ the width of the peak where $|G| = |G|_{peak}/\sqrt{2}$, interpolated linearly between the points. It is approximate on a coarse table and holds for light damping.

## References

- "Vibration Testing: Theory and Practice" (McConnell, 1995)
