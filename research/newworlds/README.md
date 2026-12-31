# Transit widths across two missions and a timing test of KOI-319

**Three 2024 transit times of Kepler-2004 b are consistent with the existing ExoFOP ephemeris.** Their apparent preference for one of two proposed companions depends strongly on how the published orbital periods are interpreted. A separate analysis of Kepler-13 Ab finds that the transit continues to widen. Its slower apparent growth in TESS is compatible with the transit chord approaching the stellar center under a previously published model. Both results concern known systems. Neither establishes a new planet, an unreported first observation or a change in the rate of orbital precession.

![Kepler-13 Ab transit width relative to separate mission templates, with two TESS transits of Kepler-2004 b below](widths.svg)

The upper panels use separate zero points for Kepler and TESS. Lines illustrate the measured slopes through the mean plotted positions. The lower panels show 30-minute means of detrended PDCSAP flux with standard errors and individual fits to the two-minute data. One part per thousand is 1,000 ppm.

## Kepler-2004 b • KOI-319.01 • KIC 8684730

We searched at the Kepler-only DR25 epoch and period, before consulting the later ExoFOP measurements. The initial TESS search recovered consecutive transits in sectors 74 and 75. A shorter local baseline admitted a third event in sector 80. The latter is a sensitivity test selected after the primary analysis. Times below use the PDC grid fits. Intervals are the 16th and 84th percentiles of circular residual shifts, conditional on the chosen profile. The time digits retain the four-minute grid alignment.

| Sector | Midpoint BJD TDB | Lower and upper offsets (min) | Observed minus DR25 (min) | Observed minus ExoFOP (min) |
|---|---:|---:|---:|---:|
| 74 | 2460316.99676 | −12, +16 | −24 | +2.61 |
| 75 | 2460363.15629 | −16, +16 | −12 | +5.04 |
| 80 | 2460501.62377 | −20, +20 | +8 | −3.66 |

[Late times](late_times.csv) retains both flux products. Raw aperture and pipeline-corrected estimates coincide on this timing grid. They share the same photons. Across three window lengths and three background-polynomial orders, continuous PDC fits put the first offset between −26.5 and −15.3 min and the second between −15.8 and −12.2 min ([checks](timing.csv)). Kepler's fitted width was 310.8 min. Two TESS transits yield 331.5 [306.5, 356.5] min, overlapping the Kepler estimate and close to a simple linear extrapolation of 357 min. Three transits on shorter baselines give 346.5 [326.5, 371.5] min. Common timing shifts in the stacked fits can smear changes between epochs. This precision does not establish a long-term duration trend.

The NASA Exoplanet Archive `ps` table already lists ExoFOP's reference time 2460316.994953 and period 46.15783883903 d. This is a consistency check against a potentially overlapping data reduction. Searching arXiv metadata by the two names found [Nesvorný et al. 2014](https://arxiv.org/abs/1405.2060). A name search cannot establish priority or exclude later timings in catalog papers.

### Can these times distinguish the two proposed orbits?

The paper describes solutions near 80.099 d (M1) and 109.20 d (M2) for the outer planet. Its Table of KOI-319 parameters quotes **osculating periods** at a specific epoch. Using them as constant mean periods over fifteen years can generate a spurious preference.

We fit 28 retained Kepler transit times with a linear ephemeris and two through six Fourier harmonics of a trial frequency f in cycles per inner orbit. Only the Kepler data enter each fit. At integer transit numbers, f and 1 − f give identical predictions with the sine coefficients reversed. The code tests this identity numerically. For the two-harmonic fit, f = 0.42510 maps to effective periods of 80.28 and 108.57 days. This alias is intrinsic to unconstrained harmonic fitting. Gravitational dynamics can constrain relative amplitudes and phases beyond what these fits allow.

| Late data | M1 minus M2 predictive log likelihood, fixed periods | Allow nearby frequencies |
|---|---:|---:|
| Sectors 74 and 75, PDC | +2.01 to +2.49 | −0.05 to +0.29 |
| All three, PDC | +2.93 to +3.33 | −0.03 to +0.33 |

[Full comparison](alias_delta.csv) · [Kepler fits](alias_fit.csv) · [Predictions in minutes](alias_forecast.csv)

For the sensitivity check we sample f from 0.411 to 0.435 at 0.00005 spacing. At each frequency we solve weighted least squares, propagate its full coefficient covariance into the late epochs and inflate it by at least unity using reduced chi-square. The late likelihood adds diagonal errors from half the residual-shift interval. We average likelihoods using the Kepler profile likelihood with the best-fit noise scale and Gaussian windows in effective period of widths 0.056 and 0.265 d based on the reported errors. The published values depend on some of the same Kepler observations. The windows illustrate sensitivity, with **no interpretation as independent priors, Bayes factors, a physical posterior or a dynamical refit**. The Kepler residuals already disfavor the fixed-frequency approximations. The late data do not resolve the two physical modes in this test. A comparison using the original correlated orbital-element samples, full integrations and independent velocities could go further.

## Kepler-13 Ab • KOI-13.01 • KIC 9941662

We fitted 545 Kepler and 154 TESS primary windows. We measured a width from the separation of ingress and egress, allowing the two missions different transit profiles. No absolute duration offset between missions is required. Slopes in minutes per year follow.

| Method | Kepler, 18 quarters | TESS, 12 sectors |
|---|---:|---:|
| Empirical template, pipeline flux | +0.553 ± 0.016 | +0.379 ± 0.116 |
| Empirical template, aperture flux | +0.537 ± 0.013 | +0.373 ± 0.126 |
| Pipeline flux at roughly 30-minute resolution | +0.553 ± 0.016 | +0.346 ± 0.169 |
| Fully integrated model with free shape, pipeline flux | +0.565 ± 0.045 | +0.220 ± 0.129 |

The native empirical rates differ by about 1.5 combined standard errors. Allowing the edge shape to change makes the apparent difference larger. The evidence for a change in the slope is model dependent. [Szabó et al.](https://arxiv.org/abs/1911.11399) previously inferred an impact parameter near 0.19 in early TESS and a decline near 0.011 per year. Setting this value at BKJD 3875 and scaling a straight chord proportional to √(1 − b²) to the median fitted width in each mission gives slopes of **+0.579 and +0.327** sampled like our data ([calculation](chord.csv)). As the chord approaches the stellar diameter, a constant change in impact parameter adds progressively less width. This geometrical check ignores stellar oblateness, changes in projected speed and gravity darkening. Its input model shares earlier data.

[Empirical checks](edge_rates.csv) include noiseless injections through actual cadence windows. A constant profile gives apparent slopes below 0.009 min/yr in absolute value. An injected 0.56 gives 0.558–0.573. These isolate sampling effects. They do not calibrate stellar variability. The smoothed TESS test averages 15 consecutive two-minute samples, rejecting gapped stretches and allowing for correlated overlapping averages in the error floor. Eclipse fits at phase 0.5 use 585 Kepler and 152 TESS windows and recover aggregate PDC depths of about 90 and 296 ppm. TESS SAP gives 151 ppm. Different dilution and bandpass, weak sector-level eclipse fits and orbital brightness variations preclude a physical comparison of depths or a claim of apsidal motion.

## Wider search and limitations

We screened 295,187 published transit rows from [Holczer et al. 2016](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/225/9) against NASA's cumulative KOI catalog. Flagged overlaps, outliers, very large fractional width excursions and poor precision are excluded. At least 20 retained durations, 10 approximate quarters and 1,150 days of coverage were required. A robust weighted trend with four seasonal offsets ranked [466 eligible KOIs](screen0.csv), including 385 confirmed, 48 candidate and 33 false-positive entries. We remeasured the six highest absolute width scores on the original photometry. All six correspond to known planets. Selection on prior Kepler measurements makes the Kepler refits correlated with the screen.

| Other target | Kepler PDC width slope (min/yr) | SAP slope | TESS test |
|---|---:|---:|---|
| Kepler-1710 b | +7.50 ± 0.98 | +6.17 | Four windows, weak recovery |
| Kepler-46 b | +5.80 ± 1.25 | +6.02 | Two windows, weak recovery |
| Kepler-9 c | −4.12 ± 0.77 | −4.21 | No recovery at extrapolated phase |
| Kepler-9 b | +0.83 ± 0.46 | +0.66 | No recovery at extrapolated phase |
| Kepler-2004 b | +3.61 ± 1.39 | +3.29 | Strong two-window recovery |

[Transfer scores](transfer.csv) compare a constant Kepler width with a linearly extrapolated width at common timing offsets from −60 to +60 min in 10-minute steps. Only 12 windows passed coverage cuts. For each window, 175 same-sector control centers away from predicted transits supply 5,000 random combinations. We repeat the same maximum over both models and shifts. The two-event Kepler-2004 b PDC score of 9.57 exceeded all combinations. The finite, overlapping control bank limits that rank's interpretation. Kepler-1710 b and Kepler-46 b score below 4, with little ability to discriminate width evolution. Kepler-9 timing variations can exceed the search window by many hours. Its nulls say nothing about whether transits ceased. No search score is a Gaussian significance. The wider profile scans are exploratory. There is no new source localization, independent contamination analysis or catalog-wide false-alarm claim.

## Data, estimators and replay

[Files and SHA-256](files.csv) identify 88 Kepler long-cadence and 27 two-minute TESS SPOC FITS products on STScI's public AWS archive, plus the sector and object listings used to find them. [Catalogs](sources.csv) include the NASA composite TIC cross-match and [literature inputs](literature.csv) identify the source paper, KOI-319 archive query and arXiv metadata searches. The discovery listings can change. Replay uses exact product URLs. The cumulative KOI and planetary systems tables also change, so reproducing the exact run may require the matching archived catalogs. SHA-256 checks fail on changes. Inputs are credited to NASA Kepler, NASA TESS, MAST/STScI, the NASA Exoplanet Archive, CDS/VizieR and the cited authors.

* [Inventory](inventory.csv) retains 737,273 of 867,128 cadences after requiring quality zero, a finite time and finite positive SAP and PDCSAP flux. These are stream counts before window selection. Time columns use BJD TDB minus 2454833 except the explicitly labeled absolute BJD columns. TESS receives +2167 d. Depths are ppm, fitted time shifts and widths are minutes and slope denominators are Julian years.
* [Kepler-13 segment fits](k13.csv) and [individual Kepler fits](others.csv) use local quadratic backgrounds projected out for each trial model. A cubic test, free or fixed ingress and curvature, separate aperture and corrected flux and [fully integrated profiles](exact.csv) test sensitivity. The baseline model averages the trapezoidal part over the exposure then applies the quadratic weight at mid exposure. The exact version integrates their product. Width denotes the separation of geometric ramp midpoints before curvature. It differs from first-to-last contact duration. Other planets' Kepler fits use Holczer times to find windows and refit centers. Kepler-13 uses a common catalog ephemeris. [Profiles](profiles.csv) pool segments, so their segment field labels only the first contributing segment.
* [Trend errors](trends.csv) use the larger of a leave-one-segment-out jackknife and a weighted residual error with a formal floor. Kepler results quoted above include quarter modulo four intercepts. The empirical estimator derives a smoothed folded template per mission and flux product, then fits the template and its timing and width derivatives while removing individual backgrounds. The template is estimated from the same data. Formal errors exclude competing models and unmeasured systematics. The screen and fit scores are descriptive.
* [TESS grid fits](epoch.csv) and the [short-window check](short.csv) fix profile curvature and ramp to Kepler estimates, scan shifts of ±100 min at 4 min spacing and widths from 60% to just under 175% of the Kepler value at 5 min spacing. We refit 800 circular residual shifts for each result. These intervals assume approximately stationary residuals and a stable template. Sector 0 means pooled events here. The edge column records the fraction reaching a grid boundary. The main windows extend 2.6 catalog durations each way. The short variant extends 1.9. We use only the short S80 event alongside the main S74 and S75 fits for the three-epoch timing comparison.

Run from this directory with Python 3.12, NumPy, pandas, SciPy, Astropy, requests and Matplotlib. The first command checks the saved tables offline. Each script in the loop writes local outputs. The raw cache defaults to `cache/` or can be redirected with `V`. Existing shared catalog inputs are read from `DYNAMICS` if provided.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python verify.py
for script in fetch screen reduce measure trends exact edges chord predictions epoch timing third aliases plot
do
    python "${script}.py"
done
python verify.py --raw
```
