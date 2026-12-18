# design::extract_frf_features

Extracts the resonances and the anti-resonances of a measured frequency response in one call. It is `design::extract_modes` and `design::extract_valleys` on the same table with the same settings, and their pages give the method.

Header <damp/estimation/frequency_response.hpp>, Category Identification

## Description

- `design::extract_frf_features<NFreq, MaxPeaks, MaxValleys>(table, cfg);`: Finds at most MaxPeaks local maxima and MaxValleys local minima of |G| in the table.

```cpp
template<size_t NFreq, size_t MaxPeaks, size_t MaxValleys, typename T = float>
constexpr FrfFeatureResult<MaxPeaks, MaxValleys, T> design::extract_frf_features(
    const damp::array<FrfPoint<T>, NFreq>& table,
    const ModeExtractorConfig<T>& cfg = {});
```

```cpp
// frf is a FrequencyResponseEstimator<41> whose table is measured
const auto features = design::extract_frf_features<41, 2, 2>(frf.table());
// features.peaks[i] for i < features.peak_count, features.valleys[i] for i < features.valley_count
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NFreq` | template argument, `size_t` | Number of points in the table, given first. |
| `MaxPeaks` | template argument, `size_t` | Most resonances to keep. The call gives the table's length first: `extract_frf_features<NFreq, MaxPeaks, MaxValleys>(table)`. |
| `MaxValleys` | template argument, `size_t` | Most anti-resonances to keep. |
| `table` | `damp::array<FrfPoint<T>, NFreq>` | The measured points, in ascending order of frequency, at least 3. |
| `cfg` | `ModeExtractorConfig<T>` | Which peaks and valleys are kept; left out, every one whose bandwidth the table shows. |

## Output arguments

Both lists (`FrfFeatureResult`). `success` is false when both are empty.

| Member | Meaning |
| --- | --- |
| `peaks` | The resonances found, from the highest \|G\| down. |
| `valleys` | The anti-resonances found, from the lowest \|G\| up. |
| `peak_count` | Number of resonances found, at most MaxPeaks. |
| `valley_count` | Number of anti-resonances found, at most MaxValleys. |
| `success` | True when at least one of either was found. |
