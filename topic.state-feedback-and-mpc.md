# State feedback and MPC

LQ controllers, model-predictive control, model inverses for reference trajectory generation, and inner loops closed for a cascade.

## Designs

| Design | What it does |
| --- | --- |
| `state_feedback` | Designs a linear state-feedback law, `u = u* − K·(x − x*)`, about zero or about a steady state that holds `y_ref`. |
| `mpc` | Designs a model-predictive controller (MPC), which plans the moves `Δu` each tick by solving a quadratic program (QP) within the limits on the plant. |
| `state_feedforward` | Computes the feedforward input for a state reference by inverting the model. |
| `output_inverse` | Computes a stable inverse of a model, which gives the state and the input that make its outputs follow a reference. |
| `close_loop` | Closes a designed inner law on its plant, and gives the closed loop as the plant of an outer design. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Law` | Gives the runtime a design deploys as, from the design's result: `Law<kRes, float> law;`. |
| `StateFeedback` | Runs a state-feedback law, `u = u* − K·(x̂ − x*)`, on the measured state or on an estimator's estimate of it. |
| `MPC` | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it. |
| `StateFeedforward` | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next. |
| `OutputInverse` | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview. |

## More functions

| Function | What it does |
| --- | --- |
| `discretize_lqr_cost` | Converts a continuous LQ cost to the weights per step that give the same cost when the input is held over each period. |
| `suggest_mpc_horizon` | Suggests the prediction and control horizons, `NP` and `NC`, of a `design::mpc`. |
| `maximal_invariant_set` | Computes the largest set of states from which a closed loop keeps its limits at every later step. |

## Options

| Option | What it does |
| --- | --- |
| `OutputLimits` |  |
| `DemandLimit` |  |
| `IntegralAction` |  |
| `Handover` |  |
| `DrivenReferences` |  |
| `MeasuredOutputs` |  |
| `InnerTicks` |  |
| `DareCost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default). |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to NT_max hard rows. |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it. |

## Specs

| Spec | What it does |
| --- | --- |
| `LQRCost` | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant. |
| `JordanPoles` | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective. |
| `Gain` | Gives the state-feedback gain K directly, in place of an LQ cost or poles. |
| `MPCCost` |  |

These are the ones only this topic's designs take. The rest are under options and specs.
