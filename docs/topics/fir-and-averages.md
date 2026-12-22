These filters work on a window of the last N samples: a FIR filter's taps, an average, a median, or a delay line. A FIR filter from `design::fir` has linear phase: it delays every frequency by the same (N − 1)/2 samples, so a pulse or a step keeps its shape through it. A [biquad](topic.biquads-and-cascades.html) of the same cutoff costs five multiplies where a FIR costs N, and cuts off sharper, but it bends the phase near its corner. Reach for a FIR where the waveform's shape matters, as in a measurement you compare with another, and for a biquad where only the cost and the cutoff do.

| What you have | What to use |
| --- | --- |
| Noise above a cutoff, or a band, to filter with linear phase | A [`FirFilter`](runtime.FirFilter.html) on the taps of [`design::fir`](design.fir.html) |
| A ripple at a known frequency and its harmonics, such as a rectifier's DC bus | A [`MovingAverage`](runtime.MovingAverage.html) whose window `comb_notch_window` sets to the ripple's period, which nulls every harmonic for one add and one subtract a tick |
| Spikes, such as an ADC's glitch or a range finder's dropout | A [`MedianFilter`](runtime.MedianFilter.html) of 3 to 9 samples, which removes them where an average would smear them |
| A signal to delay by whole samples | A [`Delay`](runtime.Delay.html). A delay of the plant goes in the law's design instead, as an `InputDelay` |
| A desired signal to learn from, to identify an impulse response or to cancel an interference | An [`NlmsFilter`](runtime.NlmsFilter.html) |

A FIR, an average, and a median each delay what they pass by (N − 1)/2 samples, N odd for a median, so a chain of them delays by the sum. The example below despikes and filters a current, then delays its reference by the chain's delay, so that the two can be compared sample by sample. None of them allocates, and a tick's time is bounded by its window: N multiply-adds for a FIR, an add and a subtract for an average, with a sum of the window once every N ticks, and an insertion sort of N samples for a median.
