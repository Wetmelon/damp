# InnerTicks

Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`.

Header <damp/design/inner_ticks.hpp>, Kind design::kind::InnerTicks, Category Closed inner loops

## Description

This is a count, not a time. The closed-loop model of `design::close_loop` is at that many inner periods, with the outer command held over those inner ticks, and `design::cascade` takes the count from the model and runs its outer law on that tick of the inner law's: the model is exact. On `design::cascade` with an inner law's own design, give it there. Without it, the outer loop runs at the inner period. You call the cascade's law at the inner period, and it ticks the outer law on the first call and every `per_outer_tick`-th after it.

```cpp
// A DC motor: x = y = [current, speed], u = voltage
constexpr StateSpace motor{
    .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
    .B = Matrix{{1000.0}, {0.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};
constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
constexpr double kTs = 1e-4; // [s] the current loop's period
constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0});
// The current loop reads the current, the speed loop the speed, every 10th tick
constexpr auto kInner = design::close_loop(
    motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});

constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
constexpr auto kDrive = design::cascade(kSpeed, kInner);
static constinit Law<kDrive, float> drive;
float current_tick(float w_ref, float w, float i) {
    return drive.step(w_ref, w, i); // the speed loop on every 10th call, the current loop on each
}
```

## Fields

```cpp
design::InnerTicks{.per_outer_tick = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.per_outer_tick` | `size_t` | Inner-loop ticks per outer-loop tick, at least 1 (default 1); 0 is refused with `invalid_parameter`. |

## Designs

- `design::cascade`

Only beside an inner law's own design, as a closed loop has its ticks already.

- `design::close_loop`
