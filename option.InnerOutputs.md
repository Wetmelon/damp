# InnerOutputs

Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}`.

Header <damp/design/close_loop.hpp>, Kind design::kind::InnerOutputs, Category Closed inner loops

## Description

Lists zero-based indices of the plant's outputs, each once, one per reading of the inner law, in the order the law reads them. Name them when the inner law reads fewer outputs than the plant has: a PID on the current of a motor whose plant also gives its speed reads `InnerOutputs{0}`. Without this option, the inner law reads every output, in order. A law on the measured state reads the state and takes no `InnerOutputs`. Only `design::close_loop` takes it: which of its readings a law holds at its reference is its own design's `TrackedOutputs`. A list of another length than the inner law's readings does not compile. An index that is out of range or listed twice is refused with `DesignStatus::bad_index_lists`. The count is deduced from `InnerOutputs{0, 1}` or `InnerOutputs{.outputs = {0, 1}}`.

```cpp
// A DC motor: x = y = [current, speed], u = voltage
constexpr StateSpace motor{
    .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
    .B = Matrix{{1000.0}, {0.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};
constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
constexpr double kTs = 1e-4; // [s] the current loop's period
static constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega = 3000.0});
// The current loop reads the current, the speed loop the speed, every 10th tick
static constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
static constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
static constinit Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade{design::InnerTicks{10}};
float current_tick(float w_ref, float w, float i) {
    return cascade.step(w_ref, w, i); // the speed loop on every 10th call, the current loop on each
}
```

## Fields

```cpp
design::InnerOutputs{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.outputs` | `size_t[N]` | Indices of the plant's outputs, each once, in the order the inner law reads them. |

## Designs

- `design::close_loop`
