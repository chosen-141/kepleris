# KIC 11295026 and a 500-day orbit hidden by starspots

**Kepler's eclipse times follow the orbit measured independently by Gaia.** We find a 99.6 ± 8.4 second projected light travel time scale for this known contact binary. Gaia's orbit gives a corresponding photocenter scale of 101.9 seconds. In the last 54 weekly bins, using the orbit cuts the root mean square timing error from 69.1 to 34.5 seconds. This supports a hierarchical triple in which the close pair orbits a third star.

Both the inner binary and Gaia's outer orbit were already public. The contribution is the comparison, the tests of competing explanations and a quantitative prediction for spectroscopy. We have not established priority for identifying the triple or for a joint solution. **No new planet is claimed.**

![Weekly Kepler timing shifts, prediction from the Gaia orbit, a comparison with 973 binary timing series and conditional third-star mass estimates](geometry.svg)

**A** shows the timing shifts of both eclipses after fitting separate straight lines. **B** shows their mean relative to the linear component of the early three-parameter fit. The dark curve uses the Gaia orbit, with sign and amplitude fitted on the first 150 bins. The shaded interval contains 54 later bins. **C** uses the fixed waveform on other stars. **D** assumes a light travel delay, with the uncertainty experiment described below.

## Finding the system

KIC 11295026 is [TIC 417658388](https://exofop.ipac.caltech.edu/tess/target.php?id=417658388), also known as KID 11295026 in the [variable-star index](https://vsx.aavso.org/index.php?view=detail.top&oid=244385). Its [Gaia DR3 source](orbit.csv) is 2129561440969123200, at RA 290.828713°, Dec +49.035536° at epoch J2016.0. The 0.2908549-day orbit in the [Kepler binary catalog](https://doi.org/10.3847/0004-6256/151/3/68) takes just under seven hours. The system has a history of [spot-related variability](https://doi.org/10.1093/mnras/stv031).

We retrieved **7,804,813 published timing measurements for 1,274 KIC identifiers** in the [Conroy et al. timing catalog](https://doi.org/10.1088/0004-6256/147/2/45). Their whole-orbit, primary and secondary series share observations. These counts do not increase the number of light curves or count independent eclipses. The [screen](screen.csv) retains all 1,274 targets. We grouped the measurements into seven-day intervals starting at BJD 2,454,950. Each retained bin needed two or more entries in each stream. **974 binaries** had at least 80 usable bins before BJD 2,456,010 and 25 later bins. KIC 11295026 had 13,597 entries and 204 usable bins.

We fitted a quadratic timing trend and sine and cosine on a grid of 500 frequencies from 1/650 to 1/28 cycles per day, using the early whole-orbit bins. The test against the later observations compares the full prediction with its own polynomial component. In a retrospective check on 28 eligible targets with published Conroy outer periods in that range, 27 fitted periods agreed to within 10% and 24 also reduced late squared errors. This tests recovery of features in the same catalog, with shared data and selection. The run comprised 487,000 frequency fits.

**The simple sinusoid was inadequate for KIC 11295026.** Its strongest period was 495.57 days, but the late squared error increased by 8.2%. The two eclipse streams were anticorrelated. An independent astrometric orbit motivated testing an eccentric light travel time model.

## Why the average matters

A dark patch rotating across a stellar disk can shift one apparent eclipse minimum earlier and another later. A change in the distance to the observer moves both minima in the same direction. For each calendar bin we took the mean of the primary and secondary median timing residuals. Half their difference provides a diagnostic for activity.

We obtained 1,272 entries in the [Gaia–Kepler crossmatch](https://gaia-kepler.fun/). We queried the [Gaia DR3 non-single-star archive](nss_receipts.csv) for the 28 entries with the astrometric bit set. Five have two-body orbital solutions with periods above 100 days. Four match previously studied Kepler triples. For all five, we used the Gaia period, eccentricity, periastron epoch and orbital geometry to calculate the time dependence of the line-of-sight motion. Only a straight-line ephemeris and one signed coefficient were fitted to the timings. The nominal sign is arbitrary because the astrometric node is ambiguous.

| Kepler ID | Gaia period (d) | Absolute correlation with mean eclipse timing | Fitted scale (s) |
|---|---:|---:|---:|
| **11295026** | **500.16** | **0.908** | **99.6** |
| 8043961 | 487.90 | 0.905 | 172.5 |
| 8330092 | 549.93 | 0.931 | 117.4 |
| 9665086 | 856.41 | 0.914 | 551.1 |
| 10991989 | 550.64 | 0.927 | 248.4 |

[Weekly data](weekly.csv) · [All five fits](comparisons.csv) · [Ranks against other binaries](ranks.csv)

The common timing coefficient for KIC 11295026 is 100.2 seconds in the first 150 bins and 109.4 seconds when separately fitted to the last 54. Using the early line and coefficient on the later bins gives the 34.5-second error quoted above. Fixing the coefficient magnitude to the Gaia photocenter scale and using only the early sign and baseline gives 34.6 seconds. The separate whole-orbit series gives 95.7 seconds over the full interval. Primary and secondary alone give 39.2 and 160.1 seconds. The asymmetry is substantial. These tests are retrospective. The later interval influenced target assessment, and earlier examinations used the full catalog.

## Checks that could have overturned the association

- **Does Kepler favor a different orbit?** A [local Kepler-only fit](timing_fit.csv) to the mean series near the selected period gives 505 ± 12 days, eccentricity 0.645 ± 0.094 and a scale of 103 ± 17 seconds. The corresponding Gaia values are 500.16 ± 4.38 days and 0.604 ± 0.046. Periastron at BJD − 2,400,000 = 55,756 ± 25 is consistent with 55,745 from Gaia projected back three cycles. The timing errors delete 120-day blocks. The fit uses no Gaia phase or eccentricity constraint, but follows selection of the period and target.
- **Could another binary fit as well?** Applying the same fixed Gaia shape to all 973 other eligible stars gives a maximum absolute correlation of 0.815. The differential component is much less distinctive, with 131 other stars at least as correlated. This is a ranking, not a false-alarm probability. The catalog spans heterogeneous baselines, morphologies and errors.
- **Could spots or spacecraft motion explain it?** Adding the differential timing as a nuisance term changes the scale to 99.1 seconds. Fitting sinusoids at 90, 365.25 or 372.53 days yields 99.7 seconds to rounding. Fitting separate quarter offsets and the spot proxy reduces the fitted scale to 83.9 seconds. [Nuisance tests](nuisance.csv) and [baseline choices](sensitivity.csv).
- **Does the answer depend on binning?** Thirty [binning and pairing tests](rebin.csv), including pairing a primary with the next secondary before binning, give 97.8–100.4 seconds. Deleting calendar blocks gives scale errors of 6.1–9.2 seconds. The 8.4 seconds used above deletes 70-day blocks with the Gaia orbit fixed. [Errors](delete_blocks.csv)
- **Could red noise imitate it?** With 14 consecutive 105-day blocks, only two of 16,384 sign choices give as large an absolute projection of the line-adjusted timings. At 210 days the result is two of 128. The [sign tests](sign_test.csv) assume independent block signs. Long-lived activity, shared detrending and target selection limit the interpretation.
- **Would a comparable signal always be detectable?** We added scaled copies of this Gaia time dependence to the common series of 739 comparison stars without matches in the selected prior lists. Both signs at four scales give **5,912 placements**. A retrospective rule required absolute correlation at least 0.8 and at least a 50% reduction in late mean squared error versus an early straight-line fit. The [recovery counts](injection.csv) at 25, 50, 100 and 200 seconds are 27, 114, 396 and 777 out of 1,478 each. None of 739 blanks passed. These are tests on existing weekly timings with shared controls, not a survey completeness or planet sensitivity estimate.

## Physical interpretation and a testable prediction

We formed the two-by-two matrix of Gaia Thiele–Innes elements with rows (A,F) and (B,G). Its larger singular value gives a photocenter semimajor axis of 0.773 milliarcsecond. Its determinant divided by the squared larger singular value gives cos(i), yielding 46.45°. The smaller right singular vector specifies the direction projected along the line of sight up to sign. We solved Kepler's equation and projected (cos E − e, √(1 − e²) sin E) onto that vector. The scale is a projected semimajor axis divided by light speed. It differs from the peak-to-peak excursion.

The astrometric parallax of 2.743 mas and the eclipse timing fit imply respective physical axes of 0.282 AU for the photocenter and 0.275 AU for the eclipsing pair. **If the entire common timing component is due to light travel time**, the mass function is 0.00424 solar masses. The inner pair's total mass is unknown. Assumed totals of 1.2, 1.6 and 2.0 solar masses would imply a third mass of 0.292, 0.348 and 0.400 solar masses, respectively. These are conditional stellar scales.

Let B be the third component's fraction of total mass, β its fraction of Gaia light and R the ratio of photocenter to binary axis. Then R = |1 − β/B|. The nominal R = 1.023 slightly exceeds unity. For an assumed 1.6-solar-mass binary, one solution is consistent with negligible third light, while the reversed photocenter solution permits about 36%. Negative trial fractions illustrate noise or model tension and are unphysical. A unique luminosity cannot be inferred.

[Physical sensitivity](physical_scales.csv) combines 8,192 Gaussian draws using the Gaia parameter errors and lower-triangle correlation vector with coherent residual sign perturbations on 28, 70 or 140-day blocks. Gaia's orbital goodness-of-fit statistic of 5.89 and flag value 64 warrant caution. Under the 70-day exercise, the modeled systemic velocity semiamplitude has a central value of 5.45 km/s and 16th–84th percentiles of 4.90–5.97 km/s. These sensitivity intervals omit model errors and are not posterior credible intervals.

**Test with spectroscopy.** Fit the inner binary's velocity curve over complete seven-hour cycles on multiple nights at each epoch. The predicted systemic velocity on 1 May 2028 is 5.90 km/s lower than on 1 September 2027. A 4,096-draw [velocity-difference check](differences.csv) gives a central 90% range of −6.73 to −4.76 km/s for that example. The [monthly forecast](forecast.csv) differentiates the delay curve. Timing drift can make apparently larger contrasts less reliable. These are planning estimates in barycentric time. Check visibility and revise the ephemeris before observing. None of these velocities have been measured here.

## Limits and prior work

The [source records](prior.csv) include the TIC and Gaia field, VSX, and the [literature search log](literature.csv). A source about 5.9″ away is 3.43 G magnitudes fainter. We could not re-extract raw Kepler or TESS photometry or independently localize the fading light. Archive requests returned HTTP 503. SIMBAD queries also failed. Some measured offsets could arise from profile changes, blends or dynamical delays. A bright third star can even reverse the photocenter direction.

The coarse prior flag in the screen matches Conroy Table 4, [Gies et al.](https://doi.org/10.1088/0004-6256/150/6/178) Table 1, [Borkovits et al. 2016](https://doi.org/10.1093/mnras/stv2530) Table 2 or any isolated matching KIC number in the [2025 Borkovits et al. preprint](https://arxiv.org/abs/2502.09480). This includes comparison stars without triple classifications. A missing flag is weak evidence. The [2024 Inácio et al. study](https://doi.org/10.1093/mnras/stae357), Gaia-selected triple surveys, later releases and unindexed tables require additional checks. The timing comparison is scientifically useful even if others already know the association.

## Reproduction

Use Python 3.12, the repository's pinned packages and Poppler's `pdftotext`. From the repository root run the following. The first two Python commands work offline. The full sequence uses a dedicated public-data cache. Allow about 600 MB free. [Source URLs and original hashes](receipts.csv) record the exact 40 timing partitions. VizieR metadata headers can change between requests.

```bash
cd research/ebtiming
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python check.py
python graphics.py
python fetch.py
python search.py force
python nss.py
python validate.py
python physics.py
python stress.py
python release.py
python forecast.py
python graphics.py
python check.py
```

The default cache is `../../.cache/ebtiming`. Set `KEB_CACHE` to use another directory. The check recomputes the primary scientific result from the included Gaia row and weekly data. Screen columns `per`, `train_r2` and `test_gain` refer to the early whole-orbit sine search. The three correlation columns compare every system with the orbit of KIC 11295026. The [astrometric query log](nss_receipts.csv) gives exact Gaia identifiers. The metadata and literature searches document a snapshot and are separate from the numerical replay. All analysis and interpretation in this chapter were AI-generated.
