# MeasuredOutputs

Selects the plant outputs that the outer law reads, as in `MeasuredOutputs{1}`.

Header <damp/design/close_loop.hpp>, Kind design::kind::MeasuredOutputs, Category Closed inner loops

## Description

Lists zero-based indices of the plant's outputs, each once. They become the outputs of the closed-loop model, in the listed order. Without this option, the outer law reads every output. Listing more indices than the plant has outputs does not compile. An index that is out of range or listed twice is refused with `DesignStatus::bad_output_lists`. The count is deduced from `MeasuredOutputs{1, 2}` or `MeasuredOutputs{.outputs = {1, 2}}`.

## Fields

```cpp
design::MeasuredOutputs{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.outputs` | `size_t[N]` | Indices of the plant's outputs, each once, in the outer law's order. |

## Designs

- `design::close_loop`
