# Reading the timing tables

The unit of analysis changes between files. Tables covering multiple reductions and tests often describe the same photons. Do not sum their row counts as independent events.

## Keys and clocks

* `kic` or `kepid` identifies a Kepler target star. `koi` or `target` includes the decimal suffix identifying a signal. `perturber` is the transiting neighbor tested against the target clock. Missing planet names can reflect catalog name mismatches.
* `hol` and `rowe` refer to the two timing catalogs. `quarter` and `q` in the event tables run from 0 to 17. Detector season is quarter modulo four.
* Dates use BKJD. Orbital and modulation periods are in days. The event tables use integer `epoch` relative to the KOI reference ephemeris. In the box-search tables `epoch` instead gives the trial center in BKJD.
* `phase` in the paired timing tables is the fractional cadence number, in cycles. In `sample_clock.csv`, `spacecraft_days` is TIME minus TIMECORR, with the same additive origin as the original TIME. The vector X, Y, Z is in light travel days along equatorial axes. Add its dot product with the target unit vector to interpolate from expected barycentric time to cadence number.
* Blank numerical cells generally mean no available value or an inapplicable comparison. A zero shared-event count in `replications.csv` means the object did not qualify for the paired screen.

## Measurement differences

| Product | Interpretation |
|---|---|
| [difference.csv](difference.csv) | `diff` denotes Rowe minus Holczer evaluated at common events, including the linear ephemeris difference. Fourier coefficients and errors are minutes. `norm` is the projection norm divided by at least the residual scatter factor. `tag` here means flagged by a single-catalog cadence test. |
| [quarter_null.csv](quarter_null.csv) | One row per matched KOI, including negative controls. `represented` counts quarters with nonzero contributions. `screen` marks the predictive screen. `exceed` counts sign configurations at least as extreme, including equality. `p_bonf` is capped at one. `q_bh` is the Benjamini–Hochberg adjusted value. |
| [models.csv](models.csv) and [transfer.csv](transfer.csv) | The two signed coefficients predict a difference in seconds. Use sine then cosine of 2π times sample phase. `late` uses BKJD ≥1080 and `loo` leaves the predicted observation’s whole quarter out. RMS residuals have a line removed. |
| [clocks_a.csv](clocks_a.csv) and [clocks_b.csv](clocks_b.csv) | Same layout split at KOI 100. `delta_s` removes an overall linear trend for display. `train_prediction_s` predicts only the phase term. The performance test instead removes separate trends on each side of the split. |
| [geometry.csv](geometry.csv) | `T14` and `width` are in cadence units. `sin_s` and `cos_s` are in seconds. `sine` and `cosine` scale these coefficients by the norm of the quarterly contributions. |

## Screen diagnostics

* In `free_*.csv`, `sampling_cases.csv` and `difference.csv`, amplitudes are in minutes. The late score projects onto the fixed early phase. `phase_cos` compares the two separately fitted phase vectors. `gain` is the fractional weighted residual power removed by the unchanged early sinusoid. It can be negative. `leverage` reports the largest fractional contribution of any later timing to squared predictor length. In `replications.csv`, columns R, H and dif refer to Rowe, Holczer and their difference.
* In `*_signed.csv`, `m` and `se` are signed template coefficients and uncertainties expressed in Earth-mass equivalents. `mref` is the Hadden & Lithwick reference field. `j` is the removed resonant harmonic. `quad` is an out-of-phase diagnostic. `noncentral` is the inverse sum of squared normalized leverage. `scale` is the residual noise multiplier before the heteroscedasticity check. `old` is the host-level catalog tag.
* In [shapes.csv](shapes.csv), `t_mid` is the fitted center at transit index `mid_n`. Duration is in hours. Ingress is a fraction of total duration. Depth is in parts per million. In [flux_alternatives.csv](flux_alternatives.csv), A and B multiply the sine and cosine of the phase calculated using event index times orbital period divided by modulation period. Their units are minutes. Convert to a common time origin before comparing two signals.
* In [extra_peaks.csv](extra_peaks.csv), sign +1 tests dips and −1 tests brightenings. `duration` is in hours and `depth` is ppm. `formal` uses a white-noise model. `n2` counts events with two or more points and `support` counts those with the expected sign. `leave_peak` drops the window with the largest sum of signed contrasts. [extra_vet.csv](extra_vet.csv) additionally requires local comparison data.
