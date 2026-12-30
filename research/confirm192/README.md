# Kepler-192 under independent scrutiny

**The 33.33925-day pattern remains unverified.** A shared detector dip and an eclipse on one specific faint star look less plausible. Neither result establishes a transit. Independent TESS data have little power at the reported depth. Some short-cadence exposures go in the opposite direction, but the same diagnostic also struggles on known planets.

Kepler-192 is KIC 9146018, KOI-584 and TIC 158626833. Capital A, B and C label **search peaks** in the [earlier survey](../newplanets/README.md). Lowercase b, c and d denote established planets. We fixed the [three fitted periods, epochs and durations](../newplanets/fits192.csv) and the [known planet clocks](../k192/known.csv) before examining the follow-up scores. The [test plan](TESTS.md) distinguishes the primary test B from secondary and exploratory checks. The prior use of Kepler data means no Kepler-only score here is a fresh discovery significance.

![Kepler-192 source decomposition, short-cadence checks, TESS evidence and power](evidence.svg)

[Nearby-star search and KIC 9145984](FIELD.md) reports a further 3,044,718,519 grid cells and tests the 37.998 d result against repeated full-grid searches on randomized data. Its measured shape is intriguing. Comparable peaks occur in the noise experiments.

## What changed

- We reprocessed all **17 Kepler pixel quarters** with a calibrated point response. Four quarters, Q13–16, expand the [previous pixel work](../k192/README.md). We found the likely resolved counterpart of the reported neighbor in Gaia DR3.
- We recovered three previously missing short-cadence files, bringing the total to 12 months, and three previously missing TESS two-minute products. We obtained cutouts in all 13 sectors returned by TESSCut. Eleven contain useful stellar light. Seven lack overlapping two-minute coverage in this audit.
- We analyzed 695 additional long-cadence files for 41 comparison stars. The 2,323,715 accepted exposures include 2,033,585 measurements simultaneous with Kepler-192 on the same detector output. They directly test shared instrumental changes.
- The [input log](inputs/products.csv), [comparison logs](inputs/control0.csv) [and continuation](inputs/control1.csv) contain 773 product and catalog records with checksums. [Six earlier catalogs](inputs/crossmatches.csv) support the nearby-star checks, bringing the total to 779. The [exposure ledger](exposures.csv) distinguishes usable points from raw samples. Rows in different instruments or extraction methods can overlap.

## Can the known neighbor explain B?

The archived [Robo-AO finding](https://doi.org/10.3847/0004-6256/152/1/18) compiled in [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=158626833) gives separation 1.83 ± 0.05 arcsec, position angle 137 ± 1° and LP600 contrast 4.10 ± 0.12 mag. [Gaia DR3](gaia_pair.csv) sources 2130243550494676480 and 2130243550490848384 have [separation 1.868 arcsec and position angle 134.86°](pair_metrics.csv) at epoch 2016.0. The next Gaia source brighter than G = 20 lies over 23 arcsec away in our [cone](local_gaia.csv). The geometry makes the faint Gaia source a plausible identification. The 5.221 mag G contrast and LP600 contrast would require [eclipses of 1.14% and 0.41%](dilution.csv) respectively to mimic 92.3 ppm, assuming full throughput for both stars. Neither filter exactly reproduces Kepler.

The nominal projected separation is 1,220 au at the bright star’s inverse-parallax distance of 653 pc. The parallax difference is −0.353 ± 0.335 mas. Conditioning the two Gaia proper motions on equal parallax, using their reported within-source covariances, gives transverse speed 2.73 ± 1.32 km/s. The [escape speed](binding.csv) is at most 1.48 km/s at that projected separation for an illustrative total mass of 1.5 solar masses. The difference is too small relative to the error to resolve binding. The faint star has a six-parameter solution. We ignore spatially correlated errors, parallax zero points and unresolved multiplicity. A uniform-density field estimate of 1.2% for a chance alignment this close is sensitive to crowding, selection and completeness. It is not a binding probability.

### Difference images

We measured the signed loss in each observed pixel on either side of every accepted prediction, using local baselines and an exposure-integrated transit template. Each quarter uses its [detector geometry](geometry.csv) and the three surrounding nodes of the official [Kepler PRF calibration](https://archive.stsci.edu/missions/kepler/fpc/prf/). We fit the median image for registration, intensity and background with the measured LP600 contrast as an approximate flux ratio. The companion is about 0.46 pixel from the primary. A quadratic model of the reference pointing coordinates, trained on successive differences away from all six clocks, suppresses image motion. The tables in [pixels](pixels/) include raw and corrected losses.

| B measurement | Loss in aperture ppm | Noise scale in ppm |
|---|---:|---:|
| Aperture sum, 27 windows in 16 quarters | 81.6 | 17.9 |
| Joint fit, primary | 94.9 | 25.3 |
| Joint fit, companion | −17.4 | 18.4 |
| Companion with summed-noise constraint | −13.2 | 18.7 |
| Same constraint, optimal aperture pixels only | −21.1 | 21.0 |
| Same constraint, without pointing correction | 10.7 | 31.0 |
| Separate half-quarter calibration, Gaia position | −13.8 | 21.4 |

The [joint fit](source_scores.csv) uses generalized least squares with covariance estimated from off-event windows and a diagonal shrinkage term. Each response is normalized to one unit of aperture loss. Component-specific inverse variance weights mean that final components need not sum exactly to the tabulated aperture estimate. A negative estimate is allowed.

The constrained fit adds a nuisance column equal to the noise covariance times the aperture vector. In that model an accidental dip in summed flux need not appear in the companion coefficient. In the [cross-check](crosscheck.csv) the covariance comes from the opposite half of each quarter. Blank windows on the test half estimate the residual scatter. The empirical correlation with the summed loss is −0.046 for B’s companion coefficient, but +0.285 for the primary coefficient. Independence is approximate. The nominal and split tests each use 8,192 resampled stacks per measurement, with reused windows. These are conditional noise experiments.

The Gaia-position model gives a **conditional one-sided 95% upper estimate of 24.8 ppm** assigned to the companion. We subtract the fifth percentile of the blank stacks and divide by the smallest response in five trials at the Gaia location and ±0.04 pixel along each axis. This is a model sensitivity estimate. The split fits assign 29.9, 11.8 and 22.7 ppm to the companion for known b, c and d. Such leakage and the poorer result without pointing correction limit any absolute exclusion. [Further Kepler stress tests](FIELD.md) include a quarter-level correlated-noise model and flag-based vetoes. The surviving possibilities include target-specific noise, a different unresolved source and a real signal on the bright star.

## A detector-wide artifact?

[Selection](controls.csv) used the prior DR25 stellar table. We required a baseline longer than 1,300 days, duty cycle above 0.70 and six-hour CDPP below 250 ppm. We took the 32 nearest eligible stars, then 32 additional non-KOI, zero-TCE candidates within 50 arcmin ranked by scaled distance in magnitude, temperature, log gravity and CDPP. The list contained 1,086 possible files. We obtained 695 before repeated HTTP 503 responses interrupted the download. The realized sample contains all 32 nearest stars (1.12–4.88 arcmin) and nine of the additional set. Forty have same-channel data. File availability is a selection effect.

For each target cadence we retained exact cadence-number matches on the same channel, removed a 73-observation running median from each comparison light curve and took the median across stars. [Coverage](controls_coverage.csv) requires at least three stars and 40% of those on the channel that quarter. The [median series](controls_stack.csv) gives **0.12 ± 4.28 ppm** in the 27 B windows. The nearest-only and property-matched subsets give 1.29 ± 6.32 and −4.46 ± 7.10 ppm. Subtracting the median leaves 100.0 ± 12.4 ppm in the target. Errors here measure event-to-event scatter. The [individual controls](controls_singles.csv) vary widely. A common field-wide feature of comparable amplitude is disfavored. Isolated pixel, target and catalog-selection effects can remain.

## Short cadence exposes a limitation

Of 466,928 good short-cadence points, 30,378 fall outside the half-exposure of retained long cadences. The matching [overview](overlap.csv) precedes further transit and baseline cuts. The more conservative [residual test](sc_residual.csv) requires centers more than 0.52 long cadences away. The two subsets share local baselines. For B, 171 short exposures survive in four omitted cores, all associated with just [seven flagged long cadences](sc_flagged.csv) carrying quality words 128, 8192 or 32800. All four cores brighten relative to their local lines.

The combined B loss is **−129.7 ± 83.1 ppm**. We drew 16,384 sets of comparison windows from the same quarters with similar effective missing coverage and uncertainty in the shared core. The lower tail for an assumed 92.3 ppm signal is 0.006. This [test](sc_test.csv) also gives 0.005 for c at its catalog depth. The omitted-minus-shared test gives 0.012 for B and 0.007 for d. Small numbers of flagged cadences, shape and timing mismatch, earlier inspection of a subset, and selection on the shared data prevent a clean rejection. See [quality diagnostics](quality.csv), [individual events](sc_events.csv) and [matched windows](sc_matched.csv).

## What TESS could detect

TESS sectors 26 and 81 returned overscan cutouts with peak median flux below 0.1 electron per second. We used sectors 14, 15, 40, 41, 53, 54 and 55 from full-frame images, and the SPOC two-minute series for 74, 75, 80 and 82. This yields **84,507 retained samples** in the preferred nonduplicated extraction. The other four useful cutouts are checks on overlapping exposures. Sector 82 had been inspected before and does not supply an accepted A, B or C event. TESS counts use BTJD + 2167 to match Kepler BKJD.

| Fixed clock | Usable windows | TESS loss ± empirical noise, ppm | Reference, ppm | One-sided phase rank |
|---|---:|---:|---:|---:|
| A | 4 | 1,401 ± 569 | 85.5 | 0.0049 |
| B | 5 | 666 ± 580 | 92.3 | 0.128 |
| C | 5 | 167 ± 693 | 129.3 | 0.386 |
| b | 23 | 720 ± 273 | 725.5 | 0.0010 |
| c | 10 | 356 ± 331 | 582.9 | 0.151 |
| d | 36 | 250 ± 186 | 116.9 | 0.131 |

A has the most unusual positive result of the three trials. Its nominal depth is about 16 times the Kepler depth. [Leaving out one sector](tess_loo.csv) spans 852–2,049 ppm. The alternate extraction gives 919 ppm and the all-cutout check gives 921 ± 504 ppm. These are correlated estimates. The phase rank is conditional on one test and sensitive to the aperture and available windows. It cannot demonstrate recurrence at the Kepler depth.

For B the [predicted timing scatter](fixed_events.csv) at TESS epochs is roughly 1.5–2.5 hours from the earlier quarter deletions. Broadening the model without optimizing the shift gives 1,005 ppm with a formal white-noise error of 536 ppm. [Alternate baselines](tess_model.csv) give 433–719 ppm for the fixed timing. At a 1% empirical threshold, the [recovery experiment](recovery.csv) recovers a B-size signal on 2.44% of slides and a 2,000 ppm signal on 96.8%. TESS provides little leverage at 92 ppm.

### How to read the scores

We required zero quality flags and finite measurements. The cutout extraction sums pixels within 1.30 pixels of the target, subtracts a sky estimate and fits a robust nuisance model from distant-pixel principal components and sky terms away from the six clocks. The alternate aperture uses Gaussian weights. For pipeline products we use corrected flux and check the original aperture flux. We veto extreme outliers relative to a six-hour running median, with a 1,800 ppm minimum cutoff. Crowding and throughput differences persist.

We mask ±1.05 durations of the other known planets, fit a local line at 0.75–1.75 durations on either side, require 40% core and at least a quarter duration and two samples on each flank, then integrate a trapezoid with 5% ramps across each exposure. [Scores](fixed_scores.csv) combine windows by inverse formal variance. The empirical error is the formal error times the robust scale of normalized phase slides. The ranks use a plus-one correction and require at least half as many events as observed. Adjacent slides overlap. The 30,595 additive recovery evaluations reuse the same eligible slides at five depths per clock. The fixed linear estimator makes adding depth to the extracted statistic equivalent to adding its matching template to the retained flux. These trials omit pipeline losses, refitting of nuisance coefficients, clock errors and the original search process.

The [NASA PS extract](nasa_ps.csv) contains 34 entries across b, c and d. The [additional OpenAlex searches](searches.csv) include unrelated hits and incomplete coverage because some requests returned 429. See the [earlier catalog and literature audit](../k192/README.md). These checks cannot establish novelty.

[Reproduction and verification](REPRODUCE.md)
