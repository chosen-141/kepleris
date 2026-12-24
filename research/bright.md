# Repeated brightenings in four Kepler apertures

> **Follow-up** [Additional quarters and matched comparisons](oscillations/README.md) test the frequency sums discussed below.

**The most persuasive evidence for several persistent oscillations is in KIC 5395645.** Large positive excursions occur at preferred phases in all four targets. Their changing amplitudes, broad profiles and recurrence motivate oscillation and binary models before interpreting them as flares or separate outbursts. No new source or physical class is established.

The [measurements](bright.csv) reanalyze eight quarter light curves already counted in the [Kepler survey](catalog.md). We picked four targets after viewing that survey. Quarters are Q2 and Q11 except for KIC 9848000, which uses Q2 and Q12. Each target fell on different detector channels at the two epochs.

| KIC | Accepted peaks | Median local excess (%) | Largest local excess (%) | BKJD of largest excess | Peak phase concentration R |
|---|---:|---:|---:|---:|---:|
| 5545866 | 20 / 33 | 15.62 / 15.68 | 24.22 / 27.05 | 197.903 / 1073.275 | 0.846 / 0.820 |
| 5395645 | 27 / 24 | 3.61 / 3.84 | 10.26 / 10.14 | 246.985 / 1086.699 | 0.762 / 0.831 |
| 5567130 | 18 / 35 | 9.43 / 8.12 | 18.02 / 22.71 | 219.216 / 1091.767 | 0.775 / 0.850 |
| 9848000 | 26 / 16 | 2.91 / 3.80 | 7.46 / 7.21 | 229.657 / 1169.536 | 0.720 / 0.845 |

All 199 peaks have positive local excess in both SAP and PDCSAP. These are reductions of the same exposures. Of those, only 64 peaks have uninterrupted half-height crossings on both sides. Their quarterly median widths range from 7.85 to 12.01 h. Widths depend on baseline choice and observing gaps. Peak counts are threshold-dependent and cannot be used as flare rates.

## Which model predicts later data?

We fitted the first two thirds of each quarter and predicted the remaining third without re-fitting the oscillations. Both models have three sine/cosine pairs. One imposes a fundamental and two integer harmonics. The other allows three separately optimized frequencies. The latter has two additional frequency parameters. Skill equals one minus the ratio of residual to observed sums of squares after removing a line separately from held-out data and prediction. Negative skill means a flat detrended baseline performed better.

| KIC | Three harmonics, early / late | Three free frequencies, early / late | Interpretation |
|---|---:|---:|---|
| 5545866 | −0.456 / 0.125 | −0.731 / 0.572 | Both fail in Q2. Closely spaced frequencies near 0.45, 0.47 and 0.50 cycles/day recur. |
| 5395645 | 0.419 / 0.341 | 0.698 / 0.573 | The three-frequency model predicts both test intervals better. |
| 5567130 | 0.402 / 0.568 | 0.552 / 0.585 | Dominant frequency near 0.5736 cycles/day persists, but secondary peaks change. |
| 9848000 | 0.419 / 0.315 | 0.230 / 0.095 | Harmonics work better in both quarters. Two fitted frequencies are near the resolving limit. |

For **KIC 5395645**, independent full-quarter fits return 0.53742, 0.33363 and 0.60151 cycles/day in Q2 and 0.53740, 0.33329 and 0.60110 in Q11. A sinusoid at the sum of the first two frequencies has fitted semiamplitude 0.574% in Q2 and 0.627% in Q11. The phase of this component minus the two input phases is −0.124 and −0.095 rad. This is consistent with a repeatable combination frequency. Nonlinear stellar variability, blended signals and data processing still need to be distinguished. Refit the same frequencies and phases in other quarters without selecting new peaks.

For **KIC 5545866**, the [Gaia DR3 crosswalk](../candidates/gaia.csv) gives a non-single-star flag of 2. Check the Gaia solution and test an orbital model explicitly. For **KIC 5567130**, CROWDSAP is 0.928 and 0.942 and the largest local centroid displacements at the selected highest peaks are 12.5 and 14.6 millipixels. For **KIC 9848000**, Q12 centroid power reaches 0.097 at the fitted primary frequency. Both warrant pixel localization. Gaia flags 5545866, 5567130 and 9848000 as variable. The unavailable flag for 5395645 says nothing about novelty. These targets lack direct KIC matches in the Kirk binary export used here. Literature coverage and pixel checks remain incomplete.

## Measurement and controls

- Keep SAP_QUALITY zero with finite time and both fluxes. BKJD equals BJD minus 2454833. Divide each flux series by its quarter median. Select local PDCSAP maxima separated by at least 24 retained samples, with prominence at least 30% of the 0.5–99.5 percentile range. Require a positive peak above the quarter median and positive contrast between the median within ±0.035 d and the average of shoulder medians 0.35–0.55 d on each side. Require three central and six samples per shoulder. Width uses the first samples below half this contrast and stops at gaps over 0.035 d.
- Identify peaks before folding. R is the magnitude of the mean unit phasor at the fitted primary frequency. One means all selected peaks fall at the same phase. Missing and rejected peaks lengthen measured separations. R uses the same data for frequency fitting and receives no probability interpretation.
- Search linearly detrended flux by iterative Lomb–Scargle peak subtraction from 0.15 to 3 cycles/day, then jointly refine frequencies within 0.4 inverse spans of each seed. The reported full-quarter frequencies differ from the single-frequency survey estimates. The approximate resolution is 0.010–0.012 cycles/day. Decimal precision is for reproducibility. Add twice the primary and the first two frequencies' sum for a descriptive amplitude fit unless the second frequency is indistinguishable from twice the first. In that case leave combination fields blank. The sum-amplitude 5th and 95th percentiles use 199 fixed-frequency, four-day block sign resamples of residuals. These omit model selection and frequency uncertainty.
- Background Lomb–Scargle power stays below 0.002 at the primary frequencies. At the same frequencies, up to four other cached apertures within approximately 1.5° on the same detector channel show power below 0.022. These comparison stars were also selected for anomalous variability. This argues against a common detector oscillation but cannot exclude contamination in one aperture. Flux powers, shape scores and prediction skill are descriptive. No family-wise false-alarm test was run for these four selected stars.

## Coincident brightenings

At the two highest local peaks of KIC 5395645, one other comparison aperture in each quarter also had substantial positive local contrast. In Q2 the largest comparison excess was 9.20% in KIC 5310435, a known eclipsing binary. In Q11 it was 5.43% in KIC 5567130. The two selected comparison series had full-quarter zero-lag correlations of 0.058 and 0.016 with KIC 5395645. Across circular shifts of their detrended PDCSAP series, 64.6% and 82.0% of shifts produced at least those absolute correlations. This weakens a shared whole-quarter explanation but leaves the individual peaks open to scrutiny.

For each quarter we used the largest signed local contrast in another aperture at the target's strongest event. We matched by cadence number, retained the masks in circular shifts and recomputed Pearson correlation on overlapping samples at every lag. The shift fraction includes zero lag and is descriptive because we selected the comparison after viewing its local excess. The local comparison uses the same shoulder windows with at least two central and five samples per shoulder. The auxiliary table reports background contrast in the archive's SAP_BKG units, centroid offsets in thousandths of a pixel, frequencies in cycles/day and BKJD as BJD minus 2454833.

## Reproduce offline

After the first two commands for feature and light-curve analysis in [the survey](catalog.md), run the following with the same cache. It reads ranked.csv, details.csv and local long-cadence FITS files. Additional successful downloads can change the selected comparison stars.

```bash
OPENBLAS_NUM_THREADS=1 python -m kepleris.anomalies.bright --cache "$cache" --output "$out/bright.csv"
```
