# ModeExtractorSpec

Sets which peaks and valleys the extraction keeps from a measured frequency response.

Header <damp/identification/frequency_response.hpp>, Category System identification

## Description

Without it every local extremum whose bandwidth the table shows is kept. On a noisy table, raise `min_prominence` or, for points measured over two blocks or more, `min_coherence`.

## Fields

```cpp
design::ModeExtractorSpec{.min_peak_gain = …, .max_valley_gain = …, .min_prominence = …, .min_coherence = …, .require_damping_ratio = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.min_peak_gain` | `T` | Smallest \|G\| of a peak that is kept (default 0). |
| `.max_valley_gain` | `T` | Largest \|G\| of a valley that is kept; 0 (default) is no limit. |
| `.min_prominence` | `T` | Least difference in \|G\| between an extremum and each of its two neighbors (default 0). |
| `.min_coherence` | `T` | Least coherence γ² of an extremum and of its two neighbors, up to 1; 0 (default) does not check it. |
| `.require_damping_ratio` | `bool` | Whether an extremum whose bandwidth the table does not show is dropped (default true); false keeps it, with ζ = 0. |

## Example call

```cpp
constexpr auto kRes = design::extract_frf_features<MaxPeaks, MaxValleys>(table, design::ModeExtractorSpec{.min_peak_gain = …, .max_valley_gain = …, .min_prominence = …, .min_coherence = …, .require_damping_ratio = …});
```

## Designs

- `design::extract_frf_features` its `spec` argument

- `design::extract_modes` its `spec` argument

- `design::extract_valleys` its `spec` argument
