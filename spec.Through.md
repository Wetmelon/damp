# Through

Leaves a channel without a filter, a curve, or a dead zone, in the list of `design::per_channel`.

Header <damp/controllers/per_channel.hpp>, Category Cascade control

## Description

It has no state, and costs no code and no RAM.

```cpp
constexpr auto kDrive = design::series(kLqg, design::per_channel(kNotch, design::Through{})); // a notch on the first command alone
```

## Spelling

```cpp
design::Through{}
```

## Designs

- `design::per_channel` its `parts` argument
