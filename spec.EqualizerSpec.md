# EqualizerSpec

Sets the frequency, the gain, and the quality factor of a peaking or shelving section.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

A peaking section reaches `gain_db` at `frequency`. Its band, between the two frequencies where the gain is half of `gain_db`, is frequency/Q wide, and narrower close to Nyquist: 7 % narrower at a tenth of the sample rate and a quarter narrower at a fifth.

A shelf reaches half of `gain_db` at `frequency`, its corner, and approaches all of it beyond. The default Q of 1/√2 is the steepest shelf whose gain does not overshoot next to the corner.

## Fields

```cpp
design::EqualizerSpec{.frequency = …, .gain_db = …, .Q = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequency` | `T` | [Hz] The center of the peak or the corner of the shelf, > 0 and below Nyquist. |
| `.gain_db` | `T` | [dB] The gain at the peak or on the shelf: positive boosts, negative cuts; left out, 0, a flat section. |
| `.Q` | `T` | The quality factor, > 0: a higher one narrows a peak and steepens a shelf; left out, 1/√2. |

## Example call

```cpp
constexpr auto kRes = design::peaking(design::EqualizerSpec{.frequency = …, .gain_db = …, .Q = …}, kTs);
```

## Designs

- `design::highshelf` its `spec` argument

- `design::lowshelf` its `spec` argument

- `design::peaking` its `spec` argument
