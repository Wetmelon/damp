A filter is designed at its sample time, `design::notch({.center = 50.0, .Q = 5.0}, kTs)`, and runs with `step(x)`. First-order sections smooth or remove drift; biquads and their cascades give the second-order shapes and the higher orders, and hold their gain at DC in float far below the sample rate; FIR filters, moving averages, medians, and delays work on a window of samples.

PLLs and SOGI lock onto a sine: a grid's phase and frequency, or a motor's, from one phase or three.
