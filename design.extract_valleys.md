# design::extract_valleys

Extracts the anti-resonances of a measured frequency response, with the frequency, the damping ratio, and the gain of each. Use them to place the zeros of a two-mass model, or a `design::peaking` filter, for example. The table is the one a `FrequencyResponseEstimator` measured, its frequencies in ascending order.

Header <damp/estimation/frequency_response.hpp>, Category Identification

## Description

- `design::extract_valleys<NFreq, MaxModes>(table, cfg);`: Finds at most MaxModes local minima of |G| in the table, the deepest first.

```cpp
template<size_t NFreq, size_t MaxModes, typename T = float>
constexpr ModeExtractorResult<MaxModes, T> design::extract_valleys(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorConfig<T>& cfg = {});
```

```cpp
// frf is a FrequencyResponseEstimator<41> whose table is measured
const auto valleys = design::extract_valleys<41, 2>(frf.table(), {.max_valley_gain = 0.2f}); // at most 2 of 41 points
// if (valleys.success): valleys.modes[0].frequency_hz, .zeta and .peak_gain are the deepest one's
```

An anti-resonance is a point whose |G| is below its left neighbor's and not above its right one's. Its frequency is the point's own, so space the table's points closely around it.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NFreq` | template argument, `size_t` | Number of points in the table, given before MaxModes. |
| `MaxModes` | template argument, `size_t` | Most anti-resonances to keep. The call gives the table's length first: `extract_valleys<NFreq, MaxModes>(table)`. |
| `table` | `damp::array<FrfPoint<T>, NFreq>` | The measured points, in ascending order of frequency, at least 3. |
| `cfg` | `ModeExtractorConfig<T>` | Which valleys are kept; left out, every one whose bandwidth the table shows. |

## Output arguments

The anti-resonances (`ModeExtractorResult`), the lowest |G| first. `success` is false when there is none.

| Member | Meaning |
| --- | --- |
| `modes` | The modes found, the first count entries: peaks from the highest \|G\| down, valleys from the lowest up. |
| `count` | Number of modes found, at most MaxModes. |
| `success` | True when at least one mode was found. |

## Algorithm

The damping ratio comes from the double-power bandwidth, $\zeta \approx \Delta f / (2 f_n)$, with $\Delta f$ the width of the valley where $|G| = \sqrt{2}\,|G|_{min}$, interpolated linearly between the points.
