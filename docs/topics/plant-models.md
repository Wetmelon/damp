One model of the plant is what a design takes, what a simulation runs a law on, and what a filter predicts with. Write it the way physics gives it to you, in continuous time: a design takes the continuous plant with the sample time, `design::state_feedback(plant, kTs, …)`, and samples it itself, exactly for a command held over each period. A plant that is already discrete, such as an identified model, goes in without the sample time. [Getting started](getting-started.html#state-feedback) walks through one.

| What you have | Topic |
| --- | --- |
| A linear plant, as matrices (`StateSpace`), as a datasheet's transfer function (`TransferFunction`), or as poles and zeros (`ZPK`), to convert, connect, or sample | [LTI models](topic.lti-models.html) |
| A plant as its equations, ẋ = f(x, u), to linearize where it rests (`design::trim`, `design::linearize`), or friction to model | [Nonlinear models](topic.nonlinear-models.html) |
| A linear model to test before a design (stable, controllable, and observable), or to cut the states that carry little | [Model checks and reduction](topic.model-checks-and-reduction.html) |

The example below goes through all three on two tanks: it trims and linearizes them, checks the linear model, and designs a law on it.
