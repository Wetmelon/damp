A switch fails on its junction temperature, which no sensor reads. The thermistor beside it reads the case, and the junction is hotter by the loss times the thermal impedance between the two. A [`thermal::JunctionEstimator`](block.junction-temperature-and-derating.html) adds that rise to the reading each tick.

It takes two models. The loss comes from the current, the bus voltage, and the last temperature, by a [`power::FETLossModel`](block.junction-temperature-and-derating.html) or a model of your own. The rise comes from a [thermal network](block.thermal-networks.html), a plant like any other, which you sample with `discretize`:

| What you have | Use |
| --- | --- |
| The R and τ pairs of a datasheet's transient impedance curve | `thermal::foster_network`, the rise above the case |
| The resistances and the heat capacities of each layer | `thermal::cauer_network`, the rise above a reference |
| The same, with the ambient as an input and a reading at a node of your choice | `thermal::cauer_ambient_network`. `design::kalman` on it estimates the junction from that reading |

`thermal::Derating` then turns the temperature into a factor on the current limit, by a curve of your own or a `derate_window`, and into a fault above a threshold. A temperature that is not finite, such as a broken sensor's, is a fault too.
