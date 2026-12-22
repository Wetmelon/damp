A filter is designed once, at its sample time, and runs with `step(x)` once per sample: `design::notch({.center = 50.0, .Q = 5.0}, kTs)` gives the coefficients, and `Law<kNotch, float>` runs them as constants of its type. Design in double and run in float: the IIR filters run as sections, which keep their gain at DC in float far below the sample rate. The same design call without `kTs` gives the filter in s, to analyze a loop with, and `set_gains` on the runtime itself retunes a filter while it runs.

| What you want | What to use |
| --- | --- |
| A noisy reading smoothed | [`lowpass_1st`](design.lowpass_1st.html), the RC filter or the EMA, or a steeper [`lowpass_2nd`](design.lowpass_2nd.html) or Butterworth [`lowpass<N>`](design.lowpass.html) |
| An offset or a slow drift removed | [`highpass_1st`](design.highpass_1st.html), the DC blocker |
| Mains hum at 50 or 60 Hz removed | A [`notch`](design.notch.html), or a [`MovingAverage`](runtime.MovingAverage.html) one period of the hum long, which removes its harmonics too |
| A mechanical resonance kept out of a loop | A [`notch`](design.notch.html) on it, which `set_gains` moves when the resonance moves |
| One band kept | A [`bandpass`](design.bandpass.html) |
| A filter you have as coefficients in z | [`second_order_sections`](design.second_order_sections.html) |
| A linear phase, which delays every frequency alike | [`fir`](design.fir.html) |
| The average of the last n samples | [`MovingAverage`](runtime.MovingAverage.html) |
| A spike dropped | [`MedianFilter`](runtime.MedianFilter.html) |
| A signal delayed by whole samples | [`Delay`](runtime.Delay.html) |
| The phase and the frequency of a sine, a grid's or a motor's, from one phase or three | A [`pll`](design.pll.html), or [`sogi_fll`](design.sogi_fll.html) for a tone whose frequency you know only roughly |
