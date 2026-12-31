# A 17-hour change in OGLE-LMC-ECL-14013

> **Literature update.** [Zasche et al. (2020)](https://arxiv.org/abs/2008.08362) reported apsidal motion in OGLE-LMC-ECL-14013 and estimated a 40.1 ± 11.1 year cycle. The 17-hour change below remeasures a known effect. [Our comparison of 342 published solutions](../priority/README.md) finds prior work on 23 of the 68 systems and tests three candidate period revisions.

**Status** · Measured timing anomaly in a known binary. A rotating eccentric orbit predicts observations beyond the fit. A unique physical solution and priority remain unestablished.

The centre of the first dip remains within about 0.016 cycles of the catalogue phase in seven accepted windows. The second moves from phase 0.6324 to 0.3425. Thus the separation shrinks from 0.64771 to 0.33287 of a 2.2730841-day orbit between mean HJD 2452580 and 2458410. The change is **17.18 hours over 15.96 years**. The endpoint error scales are 0.00324 and 0.00222 cycles. These are clustered local fit sensitivities. Using them alone in quadrature would give about 0.21 hours of uncertainty. They omit shape, timing-model and selection errors.

![Seven timing estimators and withheld photometry of OGLE-LMC-ECL-14013](rapid.svg)

The shaded region is outside the earlier I fit. The open diamond is an illustration of the thin late fold, which fails the usual coverage cut. It is excluded from the seven measurements. The all-I curve uses late points. The right plot compares binned predictions against actual V and later I observations for the earlier fit. Bars show sample scatter divided by the square root of the count where available. Individual bins may be sparse.

## How this target entered the study

The [transfer protocol](TRANSFER.md) deliberately ranked stars for which the late OGLE-IV I window had fewer than 90 points. This one is rank 15 of the 100 [follow-up priorities](priorities.csv). It has 85 late measurements. Its catalogue coordinates are 80.620542°, −68.081917°. Its older III identifier is the same. The nearest *other eclipsing or ellipsoidal catalogue entry* is 32 arcsec away. Uncatalogued blends remain possible.

For each of the 100, [sparse.py](sparse.py) selected five distinct comparisons from the remaining 22,983 by Cloud and availability of an older identifier, then proximity in magnitude, log period, and early and late coverage. We looked for older I measurements after fixing the ranking. Among 46 priorities with an earlier identifier, 36 passed the positional match, coverage and fit tests. For 31 of those 36 the separation differed by at least 0.020 cycles between III and early IV. The corresponding control count was 17 of 209 evaluable from 500. Counts above five error scales including a 0.003-cycle floor were 28 and 13. The selected targets may have intrinsically more asymmetric profiles, and detection efficiency may differ. This comparison cannot establish an incidence rate. The [priorities](sparse_prior.csv) and [controls](sparse_control.csv) retain failures.

[Stress tests](sparse_stress.csv) used a cubic exponential eclipse profile with extra smooth orbital terms. Of 36 older comparisons, 35 allowed this second measurement and 29 clear the 0.020 threshold in both models with consistent direction. No priority passed the nominal late Gaussian timing criteria, including this target. [Seven detailed follow-ups](sparse_times.csv) split the curves into shorter intervals. The gap in 14013 was particularly striking. The three broad I intervals, III, early IV and intermediate IV, yield 0.6010, 0.4612 and 0.3368. The alternative profile gives 0.5984, 0.4595 and 0.3376. Other striking cases are OGLE-LMC-ECL-01916 and OGLE-LMC-ECL-19727. Their broad sequences run 0.578 → 0.481 → 0.411 and 0.436 → 0.524 → 0.584 respectively.

## A direct test using individual measurements

[orbit14013.py](orbit14013.py) fits 1,262 I exposures before HJD 2459000. For edge-on conjunctions use true anomalies f = π/2 − ω and f + π. Compute eccentric anomaly E with atan2(√(1−e²) sin f, e + cos f) and mean anomaly M = E − e sin E. Add the wrapped displacement (M − f)/(2π) to each nominal dip center with a common free linear ephemeris correction. The argument ω changes uniformly. We hold it fixed within the instantaneous calculation. Phase width varies inversely with 1 ± e sin ω. Fits use two Gaussian profiles, free amplitudes and widths, separate I survey offsets and a robust loss. We also fit a cubic exponential, constant widths, independent linear centers and parallel linear centers. This approximate conjunction model ignores the stars' radii in computing the centers, changing impact parameters, limb darkening, perturbations and timing delays. Its eccentricity is descriptive.

|Earlier I model|Later I RMS|V RMS|Later I RMS excluding primary|Later correlation excluding primary|
|---|---:|---:|---:|---:|
|Uniform apsidal motion|0.0235|0.0097|0.0160|0.867|
|Same, cubic profile|0.0264|0.0093|0.0157|0.872|
|Same, fixed widths|0.0258|0.0098|0.0187|0.832|
|Independent linear centers|0.0569|0.0126|0.0430|−0.051|
|Parallel linear centers|0.0517|0.0255|0.0338|−0.036|

The metric is RMS of zero-mean fractional flux residuals, without rescaling the predicted amplitude. Full test samples comprise 85 late I points and 125 IV V points. [Removing ±0.14 cycles around the primary](outside14013.csv) leaves 64 and 94 respectively. Only five late points are predicted to lose more than 6% outside the primary. The centered correlation for the V subset is 0.970 for the eccentric model. The [binned measurements](holdout14013.csv) show the limited depth coverage. Flexible timing curves are examined below. Other explanations remain possible. Target selection and prior inspection of the late folds mean these are retrospective predictions.

In [orbit14013.csv](orbit14013.csv), omit = −2 denotes the earlier I fit and −1 the all-I fit. Nonnegative values omit a 550-day block from the earlier fit. For the main model the earlier solution implies e ≈ 0.330 and a 59.0-year rotation period. Omitting blocks gives 55.8–62.3 years, and changing the profile gives 57.8–62.4. Adding the 85 late I points shifts the solution to 51.7 years. The period field U has no meaning for linear comparisons. In [curves14013.csv](curves14013.csv), p and q are phase predictions and gap is q − p.

**A falsifiable prediction.** Near HJD 2461700, the earlier and all-I fits give gaps of 0.303 and 0.339. Around HJD 2463200 they diverge to 0.344 and 0.407, about 3.4 hours apart. Time both eclipses, ideally over several orbits in the same season, and report the gap independent of the absolute ephemeris. A precision of 0.005 cycle means about 16 minutes. Compare with an independent radial-velocity orbit and higher-resolution images. The original catalogue and OGLE-III notes alone cannot establish priority. The exact OpenAlex lookup failed with HTTP 503.

### Additional curvature control

After seeing the linear comparison, we fitted [independent quadratic and cubic trends](flex.py) to both eclipse centers using the same early I flux, constant widths, survey offsets and robust loss. The [later I errors](flex.csv) were 0.0532 and 0.0335 for Gaussian eclipses, or 0.0549 and 0.0409 for cubic exponential profiles. The strongest of these flexible comparisons reached 0.0280 RMS outside the primary with Gaussian eclipses and 0.0264 with cubic exponential profiles. Holding widths constant even in the eccentric model still gives 0.0187 there. This test supports more investigation of precession, subject to the same post-selection and sparse-coverage limitations.

### Can one visit drive the advantage?

We recomputed prediction errors after dropping single observations or entire 15-day and 60-day blocks. For the 64 late points outside the primary, all 64 individual deletions, 33 occupied 15-day deletions and 11 occupied 60-day deletions still favor the earlier eccentric model over both cubic timing controls. Against cubic timing with cubic exponential profiles, the smallest 60-day deletion advantage in RMS is about 0.00795. Resampling whole 60-day blocks gives a 2.5th–97.5th percentile advantage of 0.00218–0.01858, holding the trained models fixed.

**A negative control on interpretation.** In V outside the primary, the cubic timing and cubic profile achieve slightly smaller RMS than the eccentric Gaussian model, 0.00852 versus 0.00876. The difference is fragile to block resampling. V supports the existence of the pattern but does not select the orbital explanation. The [full deletion and resampling checks](leverage.csv) use [leverage.py](leverage.py). They do not cover model or target selection.
