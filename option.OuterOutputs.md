# OuterOutputs

Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}`.

Header <damp/design/close_loop.hpp>, Kind design::kind::OuterOutputs, Category Closed inner loops

## Description

Lists zero-based indices of the plant's outputs, each once. They become the outputs of the closed-loop model, in the listed order. Without this option, the outer law reads every output. It is the outer loop's reading in a cascade, and only `design::close_loop` takes it: a filter's readings are the plant's `C`, and an input you measure but don't command is a `MeasuredDisturbance`. Listing more indices than the plant has outputs does not compile. An index that is out of range or listed twice is refused with `DesignStatus::bad_index_lists`. The count is deduced from `OuterOutputs{1, 2}` or `OuterOutputs{.outputs = {1, 2}}`.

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
design::OuterOutputs{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.outputs` | `size_t[N]` | Indices of the plant's outputs, each once, in the outer law's order. |

## Designs

- `design::close_loop`
