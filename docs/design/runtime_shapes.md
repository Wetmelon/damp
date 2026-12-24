# Runtime shapes and parts

A design note for the internal layout of the runtimes: one shape value per family in place of positional size lists, and parts the runtime composes. The user-facing API (the design calls, their trailing option pack, `Law<kRes, T>` and its spellings, the ticks) does not change, except for the spelled names of runtime types.

## The problem

Each option a design takes becomes a positional template parameter. It is threaded through the result, the runtime, its core, the deduction guides, the `law_family` registration, and every part.

- `StateFeedbackResult` and `StateFeedback` each take 13 template parameters: `NX, NU, T, NI, NY, Observer/Est, NZ, NID, NM, NDU, Parts, NYP`, and `NC` on the result. Their core takes the same 13, and the parts take subsets in their own order (`LqIntegrators<NI, NXL, NC, NU, NYH, T, Store>`, `LqDemand<NX, NXL, NI, NU, T, Limit, NYP>`).
- The headers hold 119 template heads of 8 or more parameters, the longest 250 characters. The result types are spelled with their parameters about 117 times (PIDResult 28, ObserverResult 32, KalmanResult 18, StateFeedbackResult 17, MPCResult 11, MHEResult 11).
- A new dimension edits every one of those lists, and the parameters' order is the only thing that says which number is which: `LQI<2, 1, 1, double, 1>` does not say what the last 1 is.

Two families already avoid it. `PIDResult<T, Parts>` carries its structure as a value, `detail::PIDStructure` (with `SisoShape` inside), which the runtime takes as a template argument. `MPCResult<Law, Estimator, Target, NID, NH, NYP>` composes types. The LQ laws and the observers are the positional ones.

## The shape

A family's shape is a structural aggregate: the sizes and the parts that change the runtime's layout, each field named, with the quantities derived from them as member functions.

```cpp
struct LqShape {
    size_t nx{};          // plant states
    size_t nu{};          // inputs
    size_t ni{0};         // integrators
    size_t ny{nx};        // measured outputs
    size_t nz{0};         // controlled outputs of the steady-state target
    size_t nid{0};        // input delay states per input
    size_t nd{0};         // the filter's disturbance states
    size_t nm{0};         // measured-disturbance inputs
    size_t ndu{0};        // inputs with a move limit (0 or nu)
    size_t nyp{0};        // the operating point's outputs (0: no point)
    Holds  parts{Holds::none};

    constexpr size_t nxl() const { return nx + nid * nu; } // the law's model: the plant, then its delay states
    constexpr bool operator==(const LqShape&) const = default;
};
```

What stays a type parameter is what is a type: the scalar `T`, the estimator (`Observer` on the result, `Est` on the runtime), and the store. The spellings become:

| Today | With the shape |
| --- | --- |
| `StateFeedbackResult<NX, NU, T, NI, NY, Observer, NZ, NID, NM, NDU, Parts, NYP, NC>` | `StateFeedbackResult<Shape, T, Observer>` (`Shape`, since the result has a member `S`) |
| `StateFeedback<NX, NU, T, NI, NY, Est, NZ, Store, NID, NM, NDU, Parts, NYP>` | `StateFeedback<S, Est, T, Store>` |
| `StateFeedbackCore<…13…>` | `StateFeedbackCore<S, Est, T, Store>` |
| `LqIntegrators<NI, NXL, NC, NU, NYH, T, Store>` | `LqIntegrators<S, Est, T, Store>` (it reads `S.ni`, `S.nxl()`, and its NYH from the estimator) |
| `LqDemand<NX, NXL, NI, NU, T, Limit, NYP>` | `LqDemand<S, T, Limit>` (the constant specialization matches on the limit type) |
| `LQR<2, 1, float>` | `LQR<LqShape{.nx = 2, .nu = 1}, float>` |
| a member that holds a run-time design's law: the 13 parameters by hand | `runtime_t<decltype(res), float>` |
| `ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec, OP, S>` | `ObserverResult<S, T, Spec, Init>` (`KalmanResult<S, T, Init>`) |
| `KalmanFilter<NX, NU, NY, T, NW, NV, ND, Store>` | `KalmanFilter<S, T, StoreKind>` |
| `FixedGainObserver<NX, NU, NY, T, ND, Store>` | `FixedGainObserver<S, T, StoreKind>` (its shape leaves `nw` and `nv` out) |
| `HeldKalman<NX, NU, NY, T, NW, NV, Point>`, `HeldObserver<NX, NU, NY, T, Point, Parts>` | `HeldKalman`, `HeldObserver<Parts>`: the filter gives each its shape and scalar, `StoreKind::of<S, T>` |
| `KalmanFilter<2, 1, 1, float>` | `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>` |
| `MPC<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, NXC, NYC, NID, NH, NDU, Estimator, Parts, NUC>` | `MPC<S, T, Estimator, Solver>` |
| `detail::MPCCore<…17…>` | `detail::MPCCore<S, T, Estimator, Solver>` |
| `design::MPCArtifacts<NX, NU, NY, NP, NC, ND, T, NT_max, NXC, NYC, NDU, NUC>` | `design::MPCArtifacts<S, T>` |
| `design::MPCResult<Law, Estimator, Target, NID, NH, NYP>` | `design::MPCResult<Law, Estimator, Target>` (`nid`, `nz`, and the point from `Law::shape`) |
| `design::MPCLimits<NU, NXC, NYC, T, ND, NDU>` | `detail::MPCLimits<L, T>` (#701), `L` the limits' sizes alone (`detail::mpc_limits_shape<S>`) |
| `design::StateFeedbackLimits<NX, NU, T, NI, ND, NDU, NC>` | `detail::StateFeedbackLimits<L, T>`, `L` the limits' sizes alone (`detail::lq_limits_shape<S>`) |
| `MPC<2, 1, 1, 10, 4, 0, float>` | `MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>` |
| `MHE<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Solver, Parts, NDC>` | `MHE<S, T, Solver>` |
| `design::MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, Delay, Parts, NDC>` | `design::MHEResult<S, T>` |
| `design::MHELimits<NXC, T, ND>` | `detail::MHELimits<L, T>` (#701), `L` the limits' sizes alone (`detail::mhe_limits_shape<S>`) |
| `MHE<2, 1, 1, 8, float>` | `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>` |

The derived sizes the core computes today (`NXL`, `NIn`, `NM`, `NR`, `NZT`, …) become members of the shape where they depend on it alone, and stay in the core where they read the estimator's traits.

The aliases keep deduction: `LQR`, `LQI`, `LQG`, and `LQGI` become alias templates on `StateFeedback` constrained on the shape (`requires(S.ni == 0)` for `LQR`), and `LQR law{res}` deduces `S` through the alias (P1814), as it deduces the sizes today.

**Probe.** A reduced model of this (a shape with a derived member, a result and a runtime on it, a deduction guide, constrained aliases deduced from a result, a spelled shape, and `runtime_t` for a member) compiles on g++ 13.3 (the floor), g++ 14, clang 19.1, and clang 23.1.

## Parts

A part is one dimension of the law with its members and its functions, chosen by the shape. `LqIntegrators` and `LqDemand` are the first two. The core calls each part unconditionally: a part the shape leaves out is an empty specialization whose functions do nothing or return their argument, so the core's tick reads the same with or without it, and `[[no_unique_address]]` keeps it free.

A part provides what it needs of these, with these names:

| Member | What it does |
| --- | --- |
| `static admits(design)` | Whether a design fits the part's store (a `::Tunable` refuses a structure it does not have) |
| `take(design)` | Installs a design's part: its matrices, its slots, its limits |
| `take_gain(K)` | Re-forms what the part derives from the gain, for `set_gains(K)` |
| `limits()`, `set(limits)` | The limit the part holds, where it holds one |
| `place(point)` | Moves what the part holds about the operating point, where a point moves it |
| `reset()` | Clears its memory |
| its tick hooks | The stage of the tick the part is (`integrate`, `move_asked`, `preload` for the integrators; `command` for the limit on a state's reference) |

The tick is then the same sequence of stages in every law: the operating point in, the estimate, the reference, the law itself (K·x, the PID terms, or the QP), the limit on a state's reference, the command (clamp, move limit, fade), the record, the memory (anti-windup), and the point out. Only the law stage belongs to one family. A later step shares the command stage across the SISO laws (`SisoCommand`), the LQ core, and MPC's fallback clamp, and the anti-windup rule between PID's hold and `LqIntegrators`; this note does not do that.

```mermaid
flowchart LR
    call["design::state_feedback(plant, Ts, cost, opts...)"] --> res["StateFeedbackResult&lt;S, T, Observer&gt;"]
    res --> law["Law&lt;kRes, T&gt; / ::Tunable / ::Dense<br/>runtime_t&lt;Result, T&gt;"]
    law --> rt["StateFeedback&lt;S, Est, T, Store&gt;"]
    rt --> core["StateFeedbackCore&lt;S, Est, T, Store&gt;"]
    core --> parts["LqIntegrators&lt;S, Est, T, Store&gt;<br/>LqDemand&lt;S, T, Limit&gt;<br/>…"]
```

## Plan

1. **StateFeedback first.** Introduce `LqShape`; move `StateFeedbackResult`, `StateFeedback`, its core, its two parts, the aliases, the deduction guides, `law_family`, and `lq_design_of` onto it; give the design calls a shape to return; add `runtime_t`. The tests' 90 spelled runtime types move to the shape (the examples spell none).
2. **Checks for that step:** every codegen dump byte-identical in instructions (symbol names change), every law's size unchanged, the LQ suites, a clang 19 build of the LQ tests and the g++ 13.3 floor, and the misuse messages diffed against develop (the refusals that name sizes).
3. **Then the observers** (`ObserverResult`, `KalmanFilter`, `FixedGainObserver`, 10 positional parameters; done, `ObserverShape`), MPC (`MPC` and `MPCCore`, 17, and `MPCArtifacts`, 12; done, `MpcShape`), MHE (`MHEResult` and `MHE`, 13 and 14; done, `MheShape`), and the model inverses, if step 1 shows the cost is what it looks like. PID is already structural. The model inverses are next: they carry the same `auto` point parameter the filters had (`InversePlant`, or `false`).

## Open questions

- **Error messages** print the shape as `LqShape{4, 1, 0, 4, 0, 0, 0, 0, 0, 0, 1, Holds::none}` (fields in order, unnamed). That is no worse than today's thirteen numbers, but no better either; a refusal that names a size should keep naming it in words.
- **Compile time and the constexpr budget** may move with class-type template arguments; the clang constexpr budget checks of the sketches will say.
- **The site and REFERENCE.md** print runtime types with their template parameters; the pages that show `LQR<NX, NU, …>` change with them.

## Lessons from the LQ family (done: 671d211c, 805fe51e)

- Every codegen row, every law's size, and every misuse message's first error stayed as they were; `test_lqg.cpp` compiles in the same time. Template heads of 8 or more parameters went from 119 to 108, and the LQ type spellings with 8 or more arguments from 47 to 0.
- `LqShape` is in `damp::` beside `Holds`, in its own header (`controllers/lq_shape.hpp`): a public type with member functions in `controllers/` is a runtime to `make site`, so a shape is a block of its topic.
- A deduction guide that refuses another kind's design reads the shape in its own return type (`lq_design_of<R>::shape`), never inside a `consteval` body: clang 19 reads a failed lookup there as a hard error.
- An old alias default that tied one size to another (`LQI`'s `NZ = NI`) is written out in the shape where the tests spell the type.
- `runtime_t<Result, T>` is generic, in law.hpp, on `law_dense`: it already names PID's and the Kalman filter's dense runtimes.
- The core and the result keep their size names as local constants (`NX = S.nx`), so only their heads changed; the next family can do the same.

## Lessons from the observers (done: ObserverShape)

- `ObserverShape{nx, nu, ny, nw, nv, nd, nxp, nup, nidp}` is one shape for the result and both runtimes. `nw` and `nv` default to one per state and per reading, as `KalmanFilter` defaulted them; a result whose model names no noise inputs (a gain placed or given) writes `.nw = 0, .nv = 0`. `FixedGainObserver` reads no noise, so its shape leaves them out (a static_assert says so), and `detail::fixed_gain_shape(S)` gives it from a design's.
- The `auto OP` parameter (`false`, or a `detail::PointPlant`) became three fields, the plant the point is of, zeros for none: sizes that change the layout go in the shape, so `ObserverResult` lost its only `auto` parameter and the stores took the shape (`HeldKalman<S, T>`, `HeldObserver<S, T, Parts>`, until the next step below). `about_point`, `plant_about`, `same_about`, `point_parameter`, and `about_plant` went with it; `point_plant(S)` and `same_point(a, b)` replace them.
- `Spec` stays a type parameter, and `FilterStart` (renamed `Init`, since `S` is the shape) stays the result's own: it sizes what the result holds, not what a runtime holds, since both stores always hold the start.
- g++ cannot mangle a call on a class-type parameter in a function template's signature (`KalmanResult<with_disturbance(S, ND), T>` as a return type: "sorry, unimplemented: mangling view_convert_expr"). Such functions return `auto`; a member access (`S.nx`, `Matrix<S.nu, S.nx, T>`) mangles.
- A store that takes the shape repeats it where a type is written out with its store: `FixedGainObserver<ObserverShape{…}, T, detail::HeldObserver<ObserverShape{…}, T, Parts>>`. The tests' spelled observer types went from 7090 to 11929 characters, the designated fields being longer than positional numbers; none of them takes 8 or more arguments now (5 did). The template heads of 8 or more parameters went from 126 to 109 by the same count that gives 139 to 126 for the LQ step.
- Every codegen row and instruction stream, every filter's and law's size, and every misuse message's first error (g++ and clang 19) stayed as they were.
- A store takes what the shape does not say. The filter's last argument names only that, `HeldObserver<Parts>` its parts and `HeldKalman` nothing, and the filter reads `StoreKind::of<S, T>`, the store on its own shape and scalar, once in its preamble (`using Store = …`), so no body changed. A `constexpr` design's store (`ObserverStore`, `ConstantKalman`) names its design and gives itself there: one rule for every store, as the LQ law's `HeldGains` takes none of the law's sizes. The tests' spelled observer types went from 11929 to 10165 characters, and none repeats a shape now (13 did, and 9 in the library). Codegen, sizes, and first errors stayed the same again; clang 19 echoes the failed requirement of one refusal as `of<S, float>::fitted` where it read `HeldObserver<S, float, 3>::fitted`.

## Lessons from MPC (done: MpcShape)

- `MpcShape{nx, nu, ny, np, nc, nz, nd, nm, nmp, nid, nuc, ndu, nyc, nxc, ncl, nclp, nui, nh, nt_max, parts}` is one shape for the runtime, its core, and the QP (`MPCArtifacts<S, T>`), and the result reads it from its QP. `nx` is the plant's states, as `LqShape::nx` (the old `NX` was the model's), `nxl()` the law's model, `ndm()` the disturbance channels, and `about_point()` the point (`parts`, `Holds::point`).
- One name per quantity: `ND` (`.nd`) is the filter's disturbance states everywhere (`MPC::NDE` and the core's `NDE` became `ND`), `NM` (`.nm`) the measured-disturbance inputs (the old template parameter `ND`), and `NDM` (`ndm()`) the two together, the channels [d̂; d] (`MPCArtifacts`' old `ND`, and `NDQ` in three places). In the core, as in `StateFeedbackCore`, `NX` is the plant's states (was `NXP`) and `NXL` the law's model (was `NXM`, and `NX` in three places).
- The shape holds `nd` though the filter gives it too: the QP's layout and the limits' d̂ box depend on it, and `MPCArtifacts` holds no filter. The core and the result `static_assert` that the two agree, so a filtered MPC written out names `.nd` in both shapes (two test spellings).
- `MPCResult` keeps its composed types and reads `nid`, `nz`, and the point from its QP's shape: `MPCResult<Law, Estimator, Target>` lost its three sizes.
- `MPCLimits<L, T>` takes the limits' sizes alone, `detail::mpc_limits_shape<S>` (`nu`, `nd`, `ndu`, `nyc`, `nxc`, `ncl`), so the `Law` and the `::Dense` of one design, which differ in `nuc`, take the same limits, and so do laws of other horizons. The QP's own copy is the same template on its rows' sizes (`.nu = nuc`, no d̂ box), as its `NUC` and `ND = 0` were. `MPCConstraintSet` keeps its six sizes: the design forms it from the options before the law's shape is known.
- The types stay types: `T`, the `Estimator`, and the `Solver`, in that order, the estimator being the design's (deduced with the shape) and the solver the runtime's choice, which `MPC law{res, AdmmSolver{}}` names. A `Store` comes last, `void` for members, which only `Law<kRes, T>` names: the QP's data as constants of the type (#487). The filter carries its own.
- `nz` defaults to 0, the design without `TrackedOutputs`, where `MPC` defaulted `NH = NY`: the spelled types write `.nz = 1`, as `LqShape` writes an old alias default out.
- g++ 13.3 crashed (`lvalue_kind`) on `law_family`'s alias `with<T, Estimator, MpcShape S = Art::shape>`; the three stores are written out, the shape of a `Law` without u rows a variable template (`mpc_law_shape<Res>`). `mpc_first_move_gain` names its return type through `MPCArtifacts<S, T>::NXL` (a call on the shape in a signature does not mangle), and the design's helpers deduce the model's size and the channels where their signatures need them, with the shape's members for the rest.
- Every codegen row and instruction stream, every MPC law's and design's size (11 designs, 8 spellings), and every misuse message's first error (g++ and clang 19) stayed as they were; clang 19 echoes a failed requirement with the shape's fields where it printed numbers. Template heads of 8 or more parameters went from 119 to 97; the dispatch of `design::mpc` (`mpc_with`, `mpc_measured`, `mpc_estimated_design`, 11, 17, and 21) takes the call's types and keeps its heads. The tests' spelled MPC types went from 19 to 10 and from 814 to 848 characters, `test_mpc_preview.cpp` naming its ten identical ones with one alias, and none takes 8 or more arguments now (5 did).

## Lessons from the LQ limits (done: StateFeedbackLimits on LqShape)

- `LqShape` holds `nd`, the filter's disturbance states, as `MpcShape` does: the limits' d̂ box depends on it, so `StateFeedbackLimits` reads the shape alone. The design fills it from the filter it designed (`estimator_traits<…>::ND`), the core and the result `static_assert` that the two agree, and the law of a design an alias refuses has none (`refused_lq_shape`), as its filter (`refused_lq_filter`) has none.
- `StateFeedbackLimits<L, T>` takes `detail::lq_limits_shape<S>` (`nx`, `nu`, `ni`, `nd`, `ndu`, `nc`), so laws that differ in a target, a delay, a measured disturbance, a point, or a filter without d̂ take the same limits. The design forms its limits before the filter, on a shape with `nd` 0, and `with_limits` copies them into the result's field by field; `LQRResult::limits` (`matlab::dlqr`, `matlab::lqgreg`) is `StateFeedbackLimits<LqShape{.nx = NX, .nu = NU}, T>`, an LQR's.
- A spelled LQG with a disturbance model names `.nd` in both shapes, as a filtered MPC does: 8 test spellings and one `requires` clause. A law whose shape leaves out its filter's d̂, which compiled, is refused.
- Every codegen row and instruction stream, the size of every LQ law, result, and limits (11 designs), and the words of every misuse message's first error (g++ and clang 19) stayed as they were; the printed shape has one more field, and clang prints a limits mismatch with the shapes where it named `NX aka 2`.
- #561 is not settled by this: `nd` was one of the two sizes the law's shape could not give its filter. The other is an `OutputDelay`'s late-reading states (the filter's `NXE − NXL`: `kLqgLate`'s filter is on 3 states where the law's model has 2), and a filter kind the law completes needs it too (an `nod` in `LqShape`, or in the kind).

## Lessons from the MHE (done: MheShape)

- `MheShape{nx, nu, ny, nh, nd, nm, nid, nod, nxc, ndc, delay, parts}` is one shape for the result and the runtime. `delay` (who holds the input delay states, `InputDelayStates`, which moved into `mhe_shape.hpp`) and `parts` (`Holds::point`, `Holds::recursive_arrival` for the covariance a RecursiveArrival propagates, and `Holds::start_covariance` for the P₀ it starts from) change the window's states, its inputs, the point, and the arrival, so they are fields; `ndc`, the rows on d̂, defaults to `nd` and is 0 on the Law of a `constexpr` design without a DisturbanceLimits, as `MpcShape::nuc`. The types stay types: `T` and the `Solver`, which `MHE estimator{res, AdmmSolver{}}` names.
- One name per quantity: `nxk()` (`MHE::NXK`) is the filter's states [x; v; late readings; d], what `state()` returns, as `placed_filter.hpp` and the MPC core's filter traits call it (the result's `nxe` and `MHE::NXE` before); `nxe()` (`MHE::NXE`) the model before d (`NXE − ND` before); `nxl()` (`NXL`) the plant with its input delay states (`kLate` before); and `nxr()` the late readings' states. The result's `nxl`, the late readings' states past the first of each output, is gone: `mhe_model_index<S>` forms it where it reads it. `nxd()`, `nxw()`, `nut()`, and `nuw()` keep their names.
- `MHEResult` drops its 18 lowercase constants for `shape`, keeping the QP's sizes (`NXW`, `NUW`, `NV`, `NS`, `NZ`, `NIB`, `NDB`, `NI`), as `MPCArtifacts` does: a test reads `Art::shape.nxk()` where it read `Art::nxe`. `MHE` names its parameter `Shape`, since `S_` and the `S` of `weigh_arrival` and `reset(x0, P0)` are the arrival covariance's factor, and keeps its sizes as local constants (`NX = Shape.nx`), so no body changed but for the renames.
- `MHELimits<L, T>` takes `detail::mhe_limits_shape<S>` (`nxc`, `nd`), so a Law and its `::Dense`, which differ in `ndc`, take the same limits. What the window holds rows for is the same template on its rows' sizes, `mhe_held_limits_shape<S>` (`nd = ndc`), `HeldLimits` on the result and the runtime alike; `mhe_box_bounds` takes `typename MHEResult<S, T>::HeldLimits`. `MHEStateSet` keeps its size, formed from the options before the design's shape is known.
- `law_family` writes its two stores out, the Law's shape a variable template (`mhe_law_shape<Res>`), as MPC's; it and `WithoutUnboundedRows` match `MHEResult<S, T>` constrained on `S.ndc == S.nd`. The design's helpers read the shape's fields in their parameter types (`StateSpace<NXK, S.nu, S.ny, T, NW, NV>`), which mangle, and return `auto` where the type would call a member function of the shape (`mhe_window_of`, `mhe_with`, whose shape is a variable template, `mhe_shape_of`). g++ 13.3 compiled all of it.
- Every codegen row and instruction stream (137), the size of the MHE and its result on 12 designs (limits, delays, late readings, a measured disturbance, a disturbance model, a point, a start, an arrival cost, and every spelling), and the first error of 12 refusals on g++ and clang 19 stayed as they were; clang echoes a failed requirement with the shape's fields. Template heads of 8 or more parameters went from 102 to 92: `mhe_with` and `mhe_filter_model` take the call's types and keep theirs. The tests' spelled MHE types went from 26 to 19 and from 674 to 1213 characters, `test_contract.cpp` naming its eight identical ones with one alias, and none takes 8 or more arguments now (3 did).
- `MheShape::nh` is the horizon, the `NH` of `design::mhe<NH>`, as `MpcShape::np` is the MPC's. The MPC's outputs held at y_ref, first named `nh` too, are `nz` (`NZ`), as `LqShape::nz`, and its QP's moves, `nc·nu`, are `NMOVES`, where `NZ` named them; the MHE's QP decision size, the window states then the slack, is `NZ1`, as the MPC's, where `NZ` named it too: one name, one quantity across the three families.
