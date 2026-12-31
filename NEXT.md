# A four-hour eclipse shift and a revised orbital clock

**KEPLERIS research note · archival analysis · preliminary**

[Interactive atlas](https://chosen-141.github.io/kepleris/#crosscheck) · [46 field records](research/next/FIELDS.md) · [81-field catalogue](research/next/all_fields.csv) · [JSON](research/next/all_fields.json) · [Reproduction](research/next/README.md) · [Independent exercises](research/next/LAB.md)

**Two systems merit specialist review.** In OGLE-BLG-ECL-116892 the interval from the first to the second eclipse shortened from 22.74 to 18.51 hours. The second eclipse now falls before the midpoint of an orbit. In OGLE-SMC-ECL-04686 the measurements favor an apsidal period near 47 years, substantially longer than the published central estimate of 29.8 years. Both are known binaries. Publication priority remains open. We found **zero confirmed new planets, zero compelling new planetary candidates and zero independently confirmed new discoveries** in this extension.

![Comparing eclipse gaps against predictions in two fields](research/next/prediction.svg)

## Why two eclipses matter

In a binary, two stars can pass in front of each other once each per orbit. In an eccentric orbit, the gap between eclipses depends on the direction of the orbital ellipse. Its gradual rotation is called apsidal motion. A changing orbital period can move both minima together. A gap that changes while the minima move in opposite directions provides a separate test. Evolving stellar surfaces, light from neighbours and dynamical perturbations can complicate this interpretation.

We compared folded photometry, predicted brightness and positions of the changing light. For the geometric test we solved Kepler's equation at each observation, projected the orbit on the sky and integrated the overlap of two discs with an approximate limb-darkening law. The free depth scales absorb uncertain flux fractions. Star shapes, atmospheric properties, surface structures and extra bodies are incompletely modeled. Spectroscopy and a full binary solution are needed for absolute parameters.

## Ten findings, with limits

### 1. A midpoint crossing in OGLE-BLG-ECL-116892

The first of 14 [nonoverlapping time windows](research/next/seasons.csv) centred on HJD 2452888 gives a gap of 0.5821 cycles. All 13 successive comparisons decrease. The late [OGLE-only test](research/next/recent.csv) gives 0.48426 near HJD 2460305. The primary period is 1.6273819 days. At TESS sector 92 the gap was 0.47400, a **4.22-hour change across 21.7 years** relative to the first OGLE window. The 82-minute difference of whole-era averages mixes dates and understates the endpoint change.

A model fitted only to 8,222 I measurements before HJD 2458400 predicted the later observations. Among 1,245 later I measurements the residual RMS was 0.00421 in relative flux. On 220 V points the predicted versus measured correlation was 0.996. V dates can overlap training. The two TESS loss centres are approximately 0.8 and 1.7 arcseconds from the requested position, well inside a 21-arcsecond pixel. This cannot rule out a blend.

| TESS sector | Mean day¹ | Early OGLE prediction | TESS gap | Local error |
|---|---:|---:|---:|---:|
| 39 | 9375 | 0.50185 | 0.50107 | 0.00057 |
| 91 | 10786 | 0.47532 | 0.47505 | 0.00054 |
| 92 | 10816 | 0.47478 | 0.47400 | 0.00117 |

¹ Day means JD minus 2450000. The ground-based times are heliocentric. TESS times have an approximate conversion. [TESS fits](research/next/bgap.csv) · [Predictions](research/next/bspace.csv) · [Geometry](research/next/blgmodel.csv) · [Yearly refits](research/next/years.csv).

The full I fit gives eccentricity 0.129 and U about 76.2 years. The midpoint crossing near HJD 2459447 is an interpolation. Coverage is shorter than one complete apsidal cycle. The 2027 forecast below is a practical test of continued change.

### 2. A longer clock in OGLE-SMC-ECL-04686

[Hong et al. 2015](https://doi.org/10.1088/0004-6256/150/1/1) reported 29.8 ± 2.3 years. The OGLE-III field key and sky position agree with the OGLE-IV identification. Both original rates use years. We fitted two geometric models on the same 1,403 early measurements, allowing both fits to adjust eccentricity, orientation, inclination, phase drift, size and depth scales. One model held the published period fixed. The other estimated it.

| Test | U fixed at 29.8 yr | U fitted at 47.81 yr |
|---|---:|---:|
| Later I RMS, 1,664 points | 0.0444 | 0.0160 |
| Later I correlation | 0.501 | 0.937 |
| V correlation | 0.814 | 0.970 |
| Predicted gap near day 10900 | 0.4366 | 0.5288 |

TESS measured **0.5284 ± 0.0047** near day 10894. A separate grid search yielded 0.529 with a central 95% two-day block resampling range of 0.519–0.537. The equivalent difference between the two forecasts is about 4.4 hours. Sectors 94, 95 and 96 each preferred the revised early template. All 48 combinations of sector, training subset, template shape and aperture did too. These checks reuse photons from just three sectors.

The combined survey timing fit gives 46.46 years. The all-I geometry gives 46.78. The model family is consistent with a substantial revision, subject to the possibility of a superseding publication or unmodeled astrophysics. This comparison does not rerun the original authors' complete physical model. [Prior work and controls](research/priority/README.md) · [Geometric fits](research/next/disks.csv) · [Resampling](research/next/grid.csv) · [Sector comparisons](research/next/contrast.csv).

### 3. OGLE-LMC-ECL-07352 goes through a reversal

TESS measured a change from 0.5354 ± 0.0035 to 0.4770 ± 0.0053 cycles. The OGLE timing model predicted 0.5360 and 0.4742 over those windows. A joint fit gives about 15.16 years and the all-I geometric fit 15.24. This is the best short-cycle example to monitor. The MACHO alias is 23.4150.200. No priority claim follows from the limited crossmatch.

### 4. OGLE-LMC-ECL-14013 is a known case with an updated test

[Zasche et al. 2020](https://arxiv.org/abs/2008.08362) reported apsidal motion and 40.1 ± 11.1 years. Our earlier 17.18-hour interval change remeasures that known effect. The late TESS spacing of 0.3092 ± 0.0022 is below the earlier all-I template forecast of 0.3182. The current geometric solution gives 51.3 years. A combined gap-only solution gives 55.7 years. Interpreting that spread as a narrow uncertainty would be misleading.

![Measurements in the Clouds and Galactic disk with geometric and timing curves](research/next/turns.svg)

### 5. GD-004850 and GD-005577 change direction

The disk screen produced 51 systems passing both profile checks. Of the top 16, 13 have a usable TESS timing interval under the stated local cuts. For GD-004850 a leave-last-group-out timing curve predicted 0.54778 compared with 0.54673 observed. GD-005577 gave 0.51076 versus 0.50946. Trial periods around 59 and 32 years describe the gaps. Quadratic trends remain competitive. For GD-004520 the short-cycle forecast **failed**, predicting 0.5191 versus 0.4871. We retain this negative result. [Ranked pairs](research/next/gdsplit.csv) · [All direct TESS fits](research/next/gdtime.csv) · [Alternatives](research/next/gdjoint.csv).

### 6. Two other published SMC clocks warrant a second look

For 02454 and 05247, [Hong et al. 2016](https://doi.org/10.1093/mnras/stw955) give 95 ± 6 and 92 ± 3 years. The new all-I geometric fits give 43.13 and 47.68 years. The timing and flux tests on OGLE both favor shorter periods. TESS has ambiguous or unstable fits in both fields. The secondary image in 05247 is displaced by roughly 15 arcseconds in declination, with large uncertainty. These two leads have weaker independent support than 04686.

### 7. Additional periodic light in GD-001749

Both OGLE phases and eight usable TESS sectors exhibit a 2.12641 cycle/day signal after subtracting the main orbit. The two-frequency fold at 0.94055 days has alternating depths. This is a possible doubled period, not an established second orbit. The main and residual centres agree within TESS resolution. Gaia DR3 5241466285787840000 lies approximately 0.14 arcseconds from the catalogue position and has RUWE 5.95. A poor astrometric fit alone cannot identify a companion. Check for pulsation, rotation and unresolved stars with high-resolution imaging and spectroscopy.

**A test of the alternating depths.** We used OGLE alone to estimate the phase of the weaker 0.940551-day component and checked for a component in that direction in TESS. In seven of eight sectors its projection exceeds four local errors with both two-day and five-day noise groups. The seven phase offsets are within 0.052 cycles of the OGLE phase. Sector 11 is inconclusive. The weaker component and the main binary have fitted light centres about 0.66 arcseconds apart, less than the positional uncertainty. This strengthens the case for a repeated waveform. Physical association remains open. Target choice followed earlier TESS inspection. [Measurements and known comparison](research/next/octave.csv) · [Three frequency maps](research/next/halfmap.csv).

**How sensitive is this check?** In [synthetic tests at the known frequency](research/next/halfnull.csv), the full OGLE amplitude ratio was recovered in 4,094/4,096 trials with two-day noise blocks and 3,818/4,096 with five-day blocks. At half strength the counts fell to 2,764 and 1,389. Zero of 4,096 blank tests in each case reached the actual measured median projection. This is conditional on target and frequency, and on the noise model. It cannot distinguish a bound companion from another unresolved source.

### 8. A recovery that looked novel under a different ID

The second period of GD-000259 agrees with 0.6449106 days listed by [Zasche et al. 2019](https://arxiv.org/abs/1910.07108) as GD-ECL-00259, citing Pietrukowicz et al. 2013. The modern remarks field alone misses this history. Seven TESS sectors recover the extra signal. A Gaia neighbour is only 1.06 arcseconds away. The primary shifts in phase when folded at one catalogue period. For GD-005656 our simple alias ranking did not recover the listed second period. [Literature comparisons](research/next/known.csv) · [Spatial fits](research/next/diskmap.csv) · [Gaia neighbours](research/next/gaiafield.csv).

![OGLE and TESS waveforms at two trial periods in each of two disk fields](research/next/two.svg)

### 9. Kepler-13 Ab continues to widen

The measured transit width increased by 0.553 ± 0.016 minutes/year in Kepler and 0.379 ± 0.116 in TESS. The apparent slowdown is compatible with previously published chord evolution. There is no secure evidence for a changed precession rate. [Measurement details and known-planet comparisons](research/newworlds/README.md).

### 10. Kepler-2004 b gives three useful timings, no unique companion

TESS sectors 74, 75 and 80 place transits within about five minutes of an existing ExoFOP ephemeris. The third recovery used a shorter exploratory baseline. A preference for one proposed companion orbit disappears when the trial frequencies vary. A harmonic sensitivity test cannot select a dynamical solution. The KOI screen recovered known planets. It produced no defensible new world. [Transit times](research/newworlds/late_times.csv) · [Width measurements](research/newworlds/widths.svg).

## Scope and validation

* The five bulk Galactic archives yielded **337,140,593** retained measurements, **2,009,651** band-by-survey series with at least two usable rows and **1,093,094** distinct OGLE identifiers. A periodic harmonic fit succeeded on 725,200 series across 674,369 IDs. The rest received basic screening. The additional 127 bulge light curves contain 810,944 rows. These counts concern catalogue sources. Blending can put several stars behind one ID.
* In the primary study we requested 419 TESS sector cutouts across 46 fields, retained 393 and excluded 26 poor or empty products. A separate planet investigation analyzed 115 Kepler and TESS light-curve products for five hosts, retaining 737,273 cadences. Of 295,187 published transit rows screened, 466 KOIs qualified for a width-trend fit. We remeasured six known planets. Earlier project totals and repeated fits are excluded from these counts.
* In a separate experiment, we completed **49,152 fixed-frequency injections** across GD-001749 and the GD-000259 comparison, with shared noise draws across three amplitudes. All **256 geometric injection trials** recovered the nearer of two specified apsidal rates. Both starting solutions were given to the optimizer. This checks separation for four selected systems under the assumed model. It cannot calibrate the probability that an arbitrary detection is real. We also ran 180,000 grid resamples and 121 geometry fits with block omissions and other controls. [Audit](research/next/audit.json) · [Recovery](research/next/recovery.csv) · [Model sensitivity](research/next/robustness.csv).
* The [literature audit](research/priority/README.md) found 342 solutions for 328 systems, including 23 of 68 in the earlier rotation list. Some individual catalogue requests failed. The absence of a match establishes no priority. Selection is retrospective, even where data after a cutoff were omitted from a fit.
* Additional cautions include GD-004520's forecast failure, only noisy evidence for a changing second pair in LMC-06746, zero survivors of the stricter bulge II–III screen and no secure disappearance among the raw amplitude rankings. The [previous report](ACCELERATIONS.md) records the Kepler-100 detector artifact and unresolved Kepler-192 signal.

## Separate test on 35 more disk fields

We [recorded the scoring rules on GitHub](https://github.com/chosen-141/kepleris/commit/835534f8a6259bb1b0a4da96bb7b7170645e98fd) before requesting new TESS data for ranks 17–51. This second sample adds 211 cutouts, 197 usable, across 35 distinct fields. The **combined total is 630 TESS cutouts across 81 fields, with 590 retained**. Selection used OGLE and the test used archival TESS data. The two surveys can overlap in date.

All 35 had enough points in the last time window. Ten failed the local timing criteria. Among the remaining 25, extending the OGLE trend had median absolute error **0.00499 cycles** compared with **0.01503** for holding the last gap fixed. Yet the trend won only **13 of 25** head-to-head comparisons (two-sided sign test p = 1.00). The two medians can differ even when the win count is balanced. One should not expect a straight line to win reliably for individual systems.

In the secondary checks the trend was closer in 18/23 early and 15/17 middle windows. For 16/20 systems with usable early and late TESS data, the direction of motion matched OGLE (nominal p = 0.0118). That direction count changes to 14/19 with a different aperture. The tests share stars, some fields share sectors and we tried several variants. These are conditional comparisons, with no survey-wide discovery significance.

[Protocol](research/next/HOLDOUT.md) · [Results including alternate reductions](research/next/reserved_results.csv) · [All paired errors](research/next/reserved_pairs.csv) · [Additional 35 field records](research/next/reserved_catalog.csv)

![Paired errors in 25 fields and a post-selection investigation of the largest error](research/next/reversal.svg)

### A third follow-up target from the biggest miss

**OGLE-GD-ECL-005881** has a 1.8191424-day orbit. The two OGLE estimates increased from 0.5218 to 0.5897 cycles. Extrapolation predicted 0.64094. The actual late TESS gap was **0.50893 ± 0.00308**, a 5.76-hour forecast miss. Within TESS alone the gap shrank from 0.58101 ± 0.00267 to 0.50893, or **3.15 hours in about 6.4 years**. Four reductions give decreases of 0.0718 to 0.0748 cycles after rounding. The middle group failed the primary depth threshold. Four of seven individual sectors pass, including sectors 10, 11, 63 and 99. The two minima move in opposite directions.

A geometric fit to all 1,816 OGLE I measurements gives a trial apsidal period of 42.3 years and gap 0.50824 near day 10948. That fit also predicts 0.6008 for sector 10, too high relative to 0.5814 ± 0.0024. Fitting only the earlier 1,788 points gives 37.9 years and a late prediction of 0.4686. Removing one late point at a time barely changes the full fit. Removing the 27 points in days 10000–10499 changes the forecast to 0.4688. This is a **post-selection investigation**. Neither period is secure. All block deletions predict a gap below 0.475 by day 11700, a testable model prediction.

The two TESS difference-image centres lie 0.89 and 2.35 arcseconds from the catalogue position. The secondary's eastward jackknife scatter is 5.9 arcseconds. Gaia DR3 lists sources at 0.15 and 0.90 arcseconds and another variable at 4.16 arcseconds. TESS cannot isolate these sources. Obtain resolved photometry through both eclipses before interpreting the signal as orbital evolution. Prior publication of this behaviour remains unresolved.

[Seven sector fits](research/next/reversal_tess.csv) · [Geometric models](research/next/reversal_models.csv) · [36 omission tests](research/next/influence.csv) · [Position fits](research/next/reserved_positions.csv) · [Gaia neighbours](research/next/reserved_gaia.csv)

## What would settle the two strongest cases?

Obtain resolved, multicolour minima on successive nights, fit both stars jointly with spectroscopy, and check competing light-travel-time and surface-brightness models. Around HJD 2461700 the nominal gap predictions are 0.4586 for BLG-116892 and 0.5018 for SMC-04686. [Four forecast epochs per system](research/next/forecast.csv) include sensitivity to time-block omissions and depth assumptions. These are approximate heliocentric times with no visibility or observatory corrections. They require an updated ephemeris before scheduling.

**Provenance.** Public observations from OGLE, NASA Kepler and TESS via MAST, Gaia DR3 and cited catalogues. See [methods, input hashes and bibliography](research/next/README.md). The project owner requested the research and set the goals. AI agents performed all new coding, fits, checks, graphics and writing. No personal research credit is assigned for work the project owner has not done. No one has been contacted. [Review drafts](research/next/DRAFTS.md).
