# DrivenReferences

Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`.

Header <damp/design/close_loop.hpp>, Kind design::kind::DrivenReferences, Category Closed inner loops

## Description

Lists zero-based indices into the inner law's reference vector `r`, each once. Entry `k` of the outer command drives the `k`-th listed reference. The references you leave out stay yours to set, and the model holds them where they are. Without this option, the outer command drives every reference, in order. Listing more indices than the inner law has references does not compile. An index that is out of range or listed twice is refused with `DesignStatus::bad_index_lists`. The count is deduced from `DrivenReferences{0, 2}` or `DrivenReferences{.references = {0, 2}}`.

It picks among the inner law's references, where `InnerOutputs` and `OuterOutputs` pick among the plant's outputs. An inner LQ law that holds a current and a flux at its references, with the outer loop commanding the current alone, takes `DrivenReferences{0}`: the flux reference stays where you set it. The cascade on the `design::close_loop` page shows the other options at work.

## Fields

```cpp
design::DrivenReferences{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.references` | `size_t[N]` | Indices of the inner law's references, each once, in the outer command's order. |

## Designs

- `design::close_loop`
