# A 5.75-year eclipse timing cycle across three decades

**KEPLERIS research note for independent review** · Project direction by Ritvik Nayak. AI performed the computations, literature checks, software development and writing. This work has not been peer reviewed.

**OGLE-LMC-ECL-20642 is the strongest target.** The two stars eclipse on a 1.344-day clock. Both eclipses drift together, by roughly 33 minutes each way, with a period near 2,100 days. A fit using only older measurements predicts the later timing pattern. Under the light travel time explanation, the centre-of-mass velocity of the eclipsing pair should rise by about **40 km/s between January 2027 and January 2030**. That prediction can fail. A spectroscopic campaign could decide whether this specific explanation works.

[Interactive atlas](https://chosen-141.github.io/kepleris/#orbitTest) · [45 field records](research/clocktest/fields.csv) · [JSON](research/clocktest/fields.json) · [Methods](research/clocktest/README.md) · [Run in Colab](https://colab.research.google.com/github/chosen-141/kepleris/blob/main/notebooks/predictions.ipynb)

## Scope and scientific status

| Measure for this campaign | Result |
|---|---|
| Distinct targets screened | 34,936 OGLE identifiers, including 23,125 in the Large and 7,305 in the Small Magellanic Cloud, 2,997 in the Galactic disk and 1,509 in the bulge |
| Light curves processed | 35,841 survey, band or sector series with 110,526,691 input rows. Includes reanalysis and overlapping exposures. See [inventory](research/clocktest/counts.csv). |
| Space and historical observations | 123 usable TESS target-sectors with 678,002 retained cadences, 15 Gaia sources with three bands, nine MACHO targets with two colours, and OGLE generations II through IV |
| Artificial timing recovery | 30,850 of 32,000 shifts recovered within 300 seconds. Separate noise experiments used 2 million simulated series and 131,072 bootstrap refits. |
| Planet search status | This extension tested binaries. Zero new planet recoveries or planetary candidates. The [earlier positive controls](research/extend/depth.csv) gave 27 known planet recoveries in at least one mission, 24 in both, at the supplied ephemerides and five local errors. |
| Follow-up | Three priority timing cycles, one additional short-baseline test and three apparent period reversals in seven known binaries. One apparent table inconsistency concerns one of those seven. |
| Discovery status | **Zero independently confirmed new discoveries.** The data support repeatable timing patterns. Companion identities, physical causes and precedence remain open. |

The counts overlap earlier KEPLERIS studies. Each catalogue ID can represent blended light from several stars. The unit of scientific evidence here is a repeatable measurement or a testable forecast. No organization has been contacted. The analysis used public archives and existing compute with no additional paid service.

## Ten findings and checks

### 1 · The oldest light curves recover the slow clock in LMC-20642

At RA 84.233583°, Dec −69.552389°, the OGLE source lies 0.154 arcsec from Gaia DR3 4657654817218732672. Its OGLE-III identification connects it to MACHO 81.9126.80. The measurements extend from 1992 to 2025. Fitting 37 OGLE I time bins yields a 2,101.4-day period and a 1,965-second timing semiamplitude. The two orbital halves correlate with the full timing model at 0.984 and 0.983. The halves share the fitted reference.

A [separate frequency search on each half](research/clocktest/halves.csv) finds 2,101 and 2,094 days. Applying the first half’s cycle to the other half gives a median absolute timing error of 200 seconds, compared with 1,280 seconds for steady timing and 2,831 seconds if the shift is reversed. The reverse transfer gives 213, 1,544 and 2,850 seconds. This disfavours a simple explanation in which the two eclipses shift in opposite directions as the orbit rotates. Common timing trends can have other causes.

![Timing from the older MACHO data against the OGLE prediction](research/clocktest/decades.svg)

MACHO colours share exposures. Their seasonal means favour the OGLE prediction over the constant-period clock in seven of eight seasons. In relative flux units the red RMS drops from 0.02026 to 0.01721 across 935 measurements, and blue from 0.02456 to 0.02148 across 957. Gaia G gives 0.01439 versus 0.00990 across 40 visits. The quadratic also loses in all three. Gaia RP does worse under the cycle. The MACHO curves prefer small additional time shifts of roughly four to five minutes. Phase calibration, changing shape and colour dependence remain concerns.

[Observed shifts](research/clocktest/cloud_shifts.csv) · [Fitted clocks](research/clocktest/cloud_models.csv) · [Historical seasons](research/clocktest/historical.csv) · [Band tests](research/clocktest/external.csv) · [Field matches](research/clocktest/mc_near.csv)

### 2 · Earlier data predict later OGLE observations

To test the direction of the extrapolation we rebuilt the brightness template from OGLE III alone. We searched 500 to 6,000 days using its timing shifts plus older MACHO seasons when available. We then scored OGLE IV. With eight Fourier harmonics, the LMC-20642 fit returns 2,097 days and a correlation of 0.985 with 5,789 later flux measurements. The median absolute timing error falls from 29.6 minutes under the steady clock to **2.3 minutes**. With four or six harmonics the cycle also wins. Its largest eight-harmonic miss is about 15 minutes. This is retrospective because the target selection and supplied catalogue ephemeris already used later information.

![Predictions from early photometry against later OGLE-IV shifts](research/clocktest/forward.svg)

| Binary | Later bins | Steady error | Quadratic error | Cycle error | Cycle beats both |
|---|---:|---:|---:|---:|---:|
| LMC-20642 | 23 | 1,778 s | 1,272 s | 138 s | 18 |
| LMC-05057 | 23 | 464 s | 686 s | 271 s | 13 |
| SMC-02828 | 19 | 583 s | 2,939 s | 99 s | 16 |

[Training coefficients](research/clocktest/early_coeff.csv) · [Later predictions and observations](research/clocktest/early_epochs.csv) · [All template orders](research/clocktest/early_test.csv) · [Reverse and forward checks with a shared template](research/clocktest/eras.csv)

### 3 · Two clocks survive additional TESS sectors

After examining an initial sample, we [recorded the comparison and fits](https://github.com/chosen-141/kepleris/commit/a9665e43ce181d8a9b96a71dd8a1f64838c74ec4) before obtaining the remaining sectors. Of 64 additional products, 59 passed extraction. At fixed phase the cycle has higher correlation with flux loss than both alternatives in **23/26** sectors for LMC-20642 and **29/33** for LMC-05057. The median gains against a steady clock are 0.01431 and 0.00383. The other three reductions give the same win counts against steady timing. One loses an additional comparison against the quadratic for LMC-05057.

![Correlation difference from the better simple clock by additional sector](research/clocktest/transfer.svg)

The 304,509 additional cadences come from overlapping observing years. The median gain against the better alternative is positive in five of six year groups for each star. LMC-20642 loses in sectors 35, 36 and 38, LMC-05057 in 10, 11, 12 and 69. The extra data were unseen by this step of the analysis, yet often cover the same slow phases. A binomial significance calculation using 59 independent trials would be misleading.

[Selection and rejected files](research/clocktest/selection.csv) · [First sample](research/clocktest/cloud_tess.csv) · [Extra sample](research/clocktest/second_tess.csv) · [Scores](research/clocktest/holdout.csv) · [Year groups](research/clocktest/years.csv)

### 4 · A prediction for spectroscopy survives model changes

If moving toward and away from Earth creates the delay, the rate of change of path length gives a velocity. For LMC-20642 the circular OGLE fit implies a semiamplitude of 20.39 km/s and a mass function of 1.85 solar masses. This quantity depends on multiple masses and inclination. It cannot identify a companion.

![Predicted changes in systemic velocity under the orbital interpretation](research/clocktest/speeds.svg)

Twelve variants give **+38.9 to +40.7 km/s** from 15 January 2027 to 15 January 2030. That range describes model choices. In a separate circular-model residual bootstrap, the envelope of the individual central 95% ranges is approximately +36 to +42 km/s. This excludes uncertainties about the cause, frequency selection and persistent systematic errors.

Measure the velocity of the pair at two well-separated epochs with several spectra near opposite quadratures during each epoch. For Paranal, two illustrative slots are 8 January 2027 at 02:15 UTC and 14 January at 03:30 UTC. At G ≈ 16.3 this requires a feasibility assessment. Recheck phase, visibility and exposure times. Fit the inner orbit jointly, with a common velocity for each epoch. A small or negative change measured precisely would challenge the proposed orbital explanation.

[Mass functions](research/clocktest/physics.csv) · [Model variants](research/clocktest/velocity.csv) · [Bin deletions](research/clocktest/cloud_leave.csv) · [Bootstrap](research/clocktest/wild.csv) · [48 illustrative observing slots](research/clocktest/windows.csv)

### 5 · SMC-02828 and LMC-05057 have different weaknesses

**SMC-02828** shows a 2,205-day cycle with 765-second semiamplitude. The Gaia G RMS falls from 0.03926 to 0.01361. Six of seven TESS sectors favour the cycle over steady timing, but the median gain is only 0.00028. A subsequent position search found MACHO 207.16199.863 at 0.52 arcsec. The already fitted cycle reduces RMS from 0.0600 to 0.0478 in red and from 0.0595 to 0.0462 in blue, across 1,697 usable measurements. Five of seven seasonal means favour the cycle over the line, with a timing correlation of 0.971. The crowded field and nearly equal eclipse depths leave blending and a half-period ambiguity. The earlier-only test in finding 2 omits these newly acquired data.

A second position match, SMC-01775 at 0.08 arcsec from MACHO 212.15966.318, also favours its cycle in both colours. Six of seven seasons are closer. Older OGLE-II I photometry favours a quadratic, and changing the timing zero point could alter the comparison. Keep this as a lower-priority check. We could not retrieve MACHO field 203 for SMC-03437.

[Position search](research/clocktest/smc_positions.csv) · [Photometry receipts](research/clocktest/smc_files.csv) · [New MACHO results](research/clocktest/smc_check.csv) · [Seven seasons per target](research/clocktest/smc_seasons.csv)

**LMC-05057** shows a 1,925-day cycle with 833-second semiamplitude. Both MACHO colours and Gaia G favour it. In the earlier-only reconstruction the constant-period model wins slightly on later flux correlation despite losing on median timing error. Fitting only the later shifts predicts older timings poorly. Some eccentric solutions reach the imposed limit of 0.7. These disagreements are reasons to keep it below LMC-20642.

![Two independent sets of half-orbit shifts against fitted curves](research/clocktest/clouds.svg)

Simple Gaussian fits to all 89 TESS modulation maps give median separations of 1.55, 1.74 and 2.24 arcsec for LMC-20642, LMC-05057 and SMC-02828 respectively. One half of sector 66 for LMC-05057 peaks far away, with a fitted offset of 66 arcsec. These fits use roughly 21-arcsec pixels. The summed mean G flux of catalogued neighbours within 5 arcsec is 7.2% of the LMC-20642 source, against a 15.8% span between its 5th and 95th percentiles. This weakens a simple nearby contaminant explanation. Unresolved sources, outer neighbours and TESS bandpass effects remain possible.

[Image positions](research/clocktest/centers.csv) · [Gaia flux comparison](research/clocktest/crowd.csv) · [Gaia metadata](research/clocktest/astrometry.csv)

#### A faster test for a fourth target

**OGLE-SMC-ECL-03437** at RA 14.125333°, Dec −72.048833°, Gaia DR3 4689067276019771392, has a 0.6990317-day inner period. The two eclipse halves separately select the same grid point near 597 days. The full fit gives a 596.25-day cycle with a 16.1-minute timing semiamplitude. The model also improves on both simpler clocks in all three Gaia bands. On the other hand, earlier OGLE III alone predicts the later timing with only a modest gain, and its inferred period varies with the assumed shape.

![Timing data and a shorter spectroscopic test for SMC-03437](research/clocktest/quick.svg)

In an exploratory search for useful observing dates across five systems, eight orbital variants for SMC-03437 predict **+65 to +68 km/s between 15 January and 15 October 2027**. The dates were selected to maximize agreement on a large difference. The central 95% ranges of conditional circular-model resampling collectively span about +60 to +76 km/s. The models share the same photometry and may all be wrong. This is a prediction about the common velocity of the pair. No such velocity was observed. Obtain updated eclipse timings before attempting spectroscopy.

[Monthly predictions](research/clocktest/short_velocity.csv) · [All tested date pairs](research/clocktest/short_pairs.csv) · [Resampling](research/clocktest/quick.csv) · [Example dates in Chile](research/clocktest/quick_windows.csv)

### 6 · Three apparent periods move against forecasts

[Hong et al. (2024)](https://doi.org/10.3847/1538-3881/ad10aa) selected 32 possible stellar merger systems. We reconstructed their timing curves and separately measured local periods in two later stretches of OGLE data. Of 31 with sufficient coverage, 28 have period changes above the historical expectation. These three show particularly clear differences in direction.

| OGLE-BLG-ECL | Observed change | Predicted change | Separation of July 2027 eclipse forecasts |
|---|---:|---:|---:|
| 218952 | +1.480 s | −2.045 s | 2.79 h |
| 314826 | +2.391 s | −3.25 s | 5.78 h |
| 151250 | +1.844 s | −1.195 s | 2.00 h |

![Directly fitted periods and expected changes](research/clocktest/period.svg)

For 218952 the local error is 0.133 s. Removing one season per interval gives +1.33 to +1.54 s. Fitting the two halves separately gives +1.37 and +1.45 s. Periods measured through brightness can reflect path length, spots or evolving eclipse shape. This evidence does not determine which stars will merge.

[Local measurements](research/clocktest/periods.csv) · [Differences](research/clocktest/period_change.csv) · [Season omissions](research/clocktest/leave.csv) · [Predicted dates](research/clocktest/forecast.csv)

### 7 · BLG-314826 gives two precise checks

At HJD 2452453.8304 and 2453184.9741 the published electronic cycle labels −5690 and −4775 appear inconsistent with the model times. Testing −5690.5 and −4775.5 reduces the RMS for 39 rows from 4,741 to 2.26 seconds without changing any recorded time. The photometry is mixed about which eclipse occurred. **This is a question about the table representation.** The authors could have used the correct values internally.

![Two possible half-cycle labels in the published timing table](research/clocktest/audit.svg)

Near TESS sectors 91 and 92 the OGLE update predicts arrival delays of 3.50 and 3.56 hours. Nearest-branch fits give 3.34 and 3.99 hours. Even without choosing a branch, fixed-phase correlations improve from −0.062 and −0.081 to +0.136 and +0.092. The sector 91 peak lies 122 arcsec away. Sector 92 peaks within seven arcsec. Resolved multi-night photometry of both eclipses is needed.

[Original reconstruction](research/clocktest/initial_reconstruction.csv) · [Cycle audit](research/clocktest/cycle_audit.csv) · [Eclipse identities](research/clocktest/label_test.csv) · [Fixed phases](research/clocktest/forced.csv) · [Fitted phases](research/clocktest/satellite_phase.csv)

### 8 · Extrapolating extreme rates tends to overshoot

In all 32 systems the new test dates begin after the last of 1,536 published timings. In 28 systems the median eclipse arrives late. Across systems the median absolute error is 945 seconds. Continuing at the instantaneous secular period at day 9400 while retaining any outer light delay lowers this to 502 seconds and wins in 26 systems. This comparison uses an exploratory date.

![Late residuals and recovery of injected shifts](research/clocktest/group.svg)

From [Hong et al. (2022)](https://doi.org/10.3847/1538-3881/ac4e98) we took 100 extreme rates in each direction outside the 32. Under a strict continuity cut, 25 of 32 decreasing systems arrived late and 49 of 58 increasing systems arrived early. The counts change with phase ambiguity cuts. Selecting extreme historical trends alone can make extrapolation overshoot in both directions. The zero-shift experiment gives positive shifts in 4,016 of 8,000 trials, with no comparable direction bias.

[Reconstruction](research/clocktest/reconstruction.csv) · [Arrival errors](research/clocktest/stress.csv) · [Comparison sample](research/clocktest/direction.csv) · [Direct period controls](research/clocktest/controls_period.csv) · [Synthetic recovery](research/clocktest/recovery.csv)

### 9 · BLG-200302 needs more than the central published delay

The [Hajdu et al. (2019)](https://doi.org/10.1093/mnras/stz592) solution for a possible brown dwarf lists a projected scale of 15.5 solar radii, or about 36 light-seconds. The excursion of any single Keplerian delay at that scale is bounded by 72 seconds. In three windows the middle lies 225.5 seconds above the endpoint line. The central model gives −10.4 seconds. The two eclipse halves give about 253 and 199 seconds.

An additional four-window contrast cancels an arbitrary quadratic timing baseline. With absolute weights summing to one, the same physical bound becomes 36 seconds. We measure **106.4 seconds** with resampled limits 88.6 to 124.2. This challenges the sufficiency of the central model. It leaves open a companion with different parameters, another source of variability or systematic shifts. The windows were explored after examining the object.

[Window checks](research/clocktest/chords.csv) · [Contrast and sensitivities](research/clocktest/contrast.csv) · [Physical bounds](research/clocktest/bounds.csv)

### 10 · Good historical fits lose predictive power

We recovered 987 active numerical solutions in the Hajdu source and measured 37,892 timing bins. Of 758 eligible systems, 19 contain an additional parabolic term. In the remaining 739, **729** central orbital solutions beat a linear ephemeris on early dates, falling to **443** on later dates. The respective later median errors are 760 and 825 seconds. The later win rate is about 60%, with a rough field-resampling range of 55–63% from only seven groups. Errors in printed parameters accumulate with extrapolation.

![Comparison of early fit and later prediction across the historical samples](research/clocktest/published.svg)

A separate test at the reported periods of Hong et al. (2022) favours a sinusoid over a straight line in 149 of 286 eligible systems. **Correction to our earlier work** — BLG-280041 appears in their Table 3 with a 9.5 ± 0.3 year cycle. Treat that signal as a recovery. The publication history of BLG-194940 is still unresolved.

[Source crosswalk](research/clocktest/crosswalk.csv) · [Eligibility](research/clocktest/coverage.csv) · [Ensemble](research/clocktest/ensemble.csv) · [Recurrence](research/clocktest/recurrence.csv) · [Other long cycles](research/clocktest/long_test.csv)

## What failed and what remains

Of 225 ranked Cloud targets, ten passed two photometric comparisons used in selection. Among the weaker cases, LMC-17823 favours a quadratic and its scan statistic is easily reproduced by noise. LMC-15444 loses against the steady clock in both MACHO bands. LMC-11658 has prior [inclination work](https://arxiv.org/abs/1709.08087) and a roughly 1,224-day modulation susceptible to changing shape. BLG-264774 is sensitive to cycle wrapping. A rejected clock does not mean the object is constant.

[All 225 comparisons](research/clocktest/cloud_test.csv) · [Correlated noise tests](research/clocktest/redness.csv) · [Candidate panels one](research/clocktest/gallery.svg) · [Candidate panels two](research/clocktest/gallery2.svg)

The next scientific step is a specialist audit of the identifiers, raw timestamps and independent fits. Then seek resolved spectra or existing velocities for LMC-20642 and new eclipse times for BLG-218952 and BLG-314826. The narrowest immediate question concerns the two cycle labels. No general discovery announcement is warranted. See the [unsent drafts](research/clocktest/DRAFTS.md) and [student lab](research/clocktest/LAB.md).
