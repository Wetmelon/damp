A loop inside another, such as a current loop inside a speed loop, deploys as one [`Law`](runtime.Law.html) with one `step`, whose memory holds while the inner loop is on a limit.

| What you want | What to use |
| --- | --- |
| An outer loop around an inner one, such as a speed loop around a current loop | [`design::cascade`](design.cascade.html) |
| The model that the outer law is designed on | [`design::close_loop`](design.close_loop.html) |

[`design::cascade`](design.cascade.html) runs an outer law around an inner one, each of any kind and any number of inputs, as one `Law`: the outer law's commands are the inner law's references. Design the outer law on the closed inner loop that [`design::close_loop`](design.close_loop.html) returns, and give the cascade that loop. It runs each law at its period, and while the inner law is on a limit, on its command or on a state or an output, the outer law holds where the inner loop is, so neither winds up. A [`Separation`](option.Separation.html) refuses a cascade whose inner loop is not some times faster than its outer one.
