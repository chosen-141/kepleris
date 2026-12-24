# TIC 231090784 · Do the pulses follow the rotation?

**The Sector 97 brightenings are consistent with stellar flares in the target system. The data do not establish a repeating source.** The three nearly equally spaced peaks sample very different points in the star’s apparent rotation. A fourth brightening falls outside that sequence. We found more pulses per observed day in the later seasons, although the contrast weakens when restricted to larger events.

This follow-up obtained the [Sector 97 pixel file](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2025258001959-s0097-0000000231090784-0294-s_tp.fits) and twelve comparison curves on retry. It updates the earlier [three-target study](../focus/README.md) and [timing investigation](../../candidates/TIC231090784.md). All tests below were developed after seeing the unusual spacing. No event here has established novelty.

![Sector 97 difference images and pulse phases](localization.svg)

Each image shows a 5 × 5 pixel crop of the change in flux. The cyan circle marks the target system, the white cross marks TIC 231090782 and the dark plus marks the excess-light centroid. Black indicates zero or negative excess. Each linear colour scale ends at the peak indicated below its panel. The numbered marks in the lower plot are the three selected peaks.

## Where did the extra light come from?

| Peak BTJD | Distance to target (pixels) | Distance to neighbour (pixels) | Core PDCSAP increase | Rotation phase |
|---:|---:|---:|---:|---:|
| 3945.993500 | 0.062 | 0.363 | 5.73% | 0.040 |
| 3953.040687 | 0.127 | 0.310 | 1.81% | 0.340 |
| 3960.086459 | 0.045 | 0.470 | 2.48% | 0.639 |
| 3973.521056 | 0.083 | 0.483 | 1.80% | 0.025 |

BTJD is BJD in TDB minus 2,457,000 days. Core values are median increases, so they are smaller than the single-sample maxima in the timing investigation. The 21-arcsecond TESS pixels blend the target with nearby light.

**Image test.** For each pixel, we fitted a quadratic in time and two spacecraft pointing corrections to quality-zero cadences between −0.110 and −0.018 days and +0.060 and +0.110 days relative to each peak. We averaged actual minus predicted flux within ±0.006 day. We used signed differences in the SPOC optimal aperture and independently repeated the centroid calculation within 2.5 pixels of the target. Both masks place all four centroids closer to the target. Pixel-by-pixel correlations of the difference and baseline images within the aperture range from 0.954 to 0.979. Median change per pixel beyond 3.5 pixels was under 0.14 electrons/s in absolute value.

[Pixel estimates](pixels.csv) include the 2.5th and 97.5th percentiles of 2,000 bootstrap centroids per event. We resampled contiguous three-cadence residual blocks jointly across pixels for both the event and baseline fit. These intervals cover random scatter conditional on the selected windows. They omit systematic astrometric errors. For example, the first pulse’s nominal target row lies outside its bootstrap interval. We used Gaia DR3 sources 4656643472638236416 and 4656643472638235520, propagated from 2016.0 to 2025.8 by linear proper motion and projected through the stamp WCS. A distorted pixel response, fixed mask, orbital motion and source blending can all shift the centroid. Gaia reports an astrometric orbital solution for the target. We cannot identify which component flared.

**Detector comparison.** We selected the nearest twelve other targets with T magnitude 9–14 on camera 4, CCD 2 from the [MIT list](https://tess.mit.edu/public/target_lists/2m/all_targets_S097_v1.csv), using a tangent-plane approximation. Separations range from 19.6 to 64.5 arcmin. We aligned spacecraft cadence numbers, fitted a quadratic to clean points 15–54 cadences away on both sides, and computed the median relative excess within four cadences. The corrected target excursions are 4.67–15.47 times the local scaled median absolute deviation of individual points. The largest absolute ratio among the [48 comparison measurements](controls.csv) is 1.39. These descriptive ratios disfavor a detector-wide event. The same pixels feed SAP and PDCSAP, so agreement between them is a consistency check.

## Do the times trace a common stellar longitude?

The [Sector 97 modulation period](activity.csv) is about 3.064 d. The trial 7.04648 d spacing advances the phase by approximately 0.30 cycle per pulse. We cannot explain the three timings as repeated appearances at a single fixed phase of this modulation. The modulation itself may evolve or trace a different component.

For each of 21 sectors we fitted a sinusoid at that sector’s strongest Lomb–Scargle frequency in the [original scan](../focus/sectors.csv). Three least-squares fits with four-scaled-MAD residual clipping reduce the impact of flares. Phase zero means fitted minimum. For the [27 selected peaks](phases.csv), the lengths of the mean unit vectors at the fundamental and twice the frequency were 0.350 and 0.138 for PDCSAP. Taking the larger length in each of 50,000 null trials accounts for testing both harmonics.

- Drawing eligible times independently within each sector, with sector counts held fixed, gave 3,464 trials as concentrated as observed.
- Randomizing one phase offset per sector retained the within-sector pulse separations. This gave 4,665 trials as concentrated. That control does not preserve the exposure pattern in rotational phase.
- Repeating the tests with SAP gave 2,744 and 3,721 trials. None establishes a preferred phase. The sample is small and the activity pattern may change during a sector.

**Timing sensitivity.** The absolute difference between successive intervals changes from 2.04 minutes at the raw maxima to 6.04 and 10.04 minutes for centred five- and seven-sample means. The centroid of positive flux above a local quadratic gives 3.23 minutes in corrected flux. The [timing table](timing.csv) uses ±19-minute windows and fits the baseline 36–104 minutes away. Perturbing each measured shape with three-point blocks of baseline residuals in 10,000 trials gives a central 95% mismatch range of 0.04–12.04 minutes. This sensitivity test adds noise to already noisy profiles. It is not an error distribution for the true peaks. The [missed predictions](../../results/predictions.csv) carry more weight than the exact spacing.

## Did the activity level change?

| Screen | Sectors 1–13, 250.925 eligible days | Sectors 87–97, 186.733 eligible days | Later / earlier rate and 95% interval |
|---|---:|---:|---:|
| Original selection | 9 pulses | 18 pulses | 2.69 (1.15–6.79) |
| ≥4% corrected residual | 7 pulses | 10 pulses | 1.92 (0.66–5.94) |

Only observed sectors contribute. We counted two-minute quality-zero samples eligible for peak selection after the [gap and edge cuts](../focus/README.md). The inverted light curves produced zero corresponding negative pulses. From the [results](results.json), the conditional two-sided binomial tests under independent stationary Poisson arrivals give p = 0.0178 and 0.222. We transformed exact binomial intervals using the exposure ratio. As a sensitivity check, 859 and 29,162 of the 203,490 possible allocations of eight entire sectors to the later group gave absolute rate differences at least as large. Treating sectors as exchangeable ignores temporal correlations and pipeline changes. These exploratory comparisons have no study-wide multiplicity correction.

We ran **2,100 synthetic pulse injections** separately from the transit benchmarks. We added four exponential pulses per batch, one per amplitude, at clean eligible times separated by over 0.30 d and over 0.15 d from detected pulses. The e-folding times were 3 minutes on the rise and 12 on the decline. We scaled the SAP increase by CROWDSAP. We reran the full pulse screen and counted a recovery within 0.007 d. The [recovery table](recovery.csv) contains 25 batches per sector.

| Injected amplitude | Earlier recovered / 325 | Later recovered / 200 |
|---|---:|---:|
| 2% | 9 | 7 |
| 3% | 299 | 187 |
| 4% | 324 | 199 |
| 6% | 324 | 200 |

The two epochs recover similar fractions for this pulse shape. The steep change near threshold means that a small amplitude shift can affect the overall count. The experiment omits sub-cadence offsets, other pulse shapes and losses before archive processing. A longer campaign with a fixed 4% threshold, measured live time, multiple injected profiles and an independent aperture is needed before claiming a change in stellar activity.

## Reproduce

Run from the installed repository root. The first command is needed only if the three-target archive cache and analysis are missing. The additional downloads are about 140 MB. The scripts check the frozen S97 pixel hash and [control hashes](controls_manifest.csv).

```bash
python -m kepleris.validation.focus --cache .cache/focus
python research/rotation/run.py
python research/rotation/controls.py
python research/rotation/clock_test.py
python research/rotation/recovery.py
python research/rotation/figure.py
```

For alternate caches, pass `--focus PATH` to the first four rotation scripts and `--cache PATH` to run.py, controls.py and figure.py. The clock test prints its perturbation quantiles and saves the individual time estimators.
