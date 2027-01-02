# design::extract_frf_features

Extracts the resonances and the anti-resonances of a measured frequency response in one call.

Header <damp/identification/frequency_response.hpp>, Category System identification

## Overview

It is `design::extract_modes` and `design::extract_valleys` on the same table with the same settings, and their pages give the method.

## Example

```cpp
// frf is a FrequencyResponseEstimator<41> whose table is measured
const auto features = design::extract_frf_features<2, 2>(frf.table());
// features.peaks[i] for i < features.peak_count, features.valleys[i] for i < features.valley_count
```

## Description

- `design::extract_frf_features<MaxPeaks, MaxValleys>(table, spec);`: Finds at most MaxPeaks local maxima and MaxValleys local minima of |G| in the table.

```cpp
template<size_t MaxPeaks, size_t MaxValleys, typename T = float, size_t NFreq>
constexpr FRFFeatureResult<MaxPeaks, MaxValleys, T> design::extract_frf_features(
    const damp::array<FRFPoint<T>, NFreq>& table,
    const ModeExtractorSpec<T>& spec = {});
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `MaxPeaks` | template argument, `size_t` | Most resonances to keep: `extract_frf_features<2, 2>(table)`. |
| `MaxValleys` | template argument, `size_t` | Most anti-resonances to keep. |
| `table` | `damp::array<FRFPoint<T>, NFreq>` | The measured points, in ascending order of frequency, at least 3. |
| `spec` | `ModeExtractorSpec<T>` | Which peaks and valleys are kept; left out, every one whose bandwidth the table shows. |

## Output arguments

Both lists (`FRFFeatureResult`). `success` is false when both are empty.

| Member | Meaning |
| --- | --- |
| `peaks` | The resonances found, from the highest \|G\| down. |
| `valleys` | The anti-resonances found, from the lowest \|G\| up. |
| `peak_count` | Number of resonances found, at most MaxPeaks. |
| `valley_count` | Number of anti-resonances found, at most MaxValleys. |
| `success` | True when at least one of either was found. |

#### Functions

- `as<U>();`: Returns the same features in another scalar.

```cpp
template<typename U>
constexpr FRFFeatureResult<MaxPeaks, MaxValleys, U> as() const;
```
