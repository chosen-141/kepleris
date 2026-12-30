# Kepler timing differences and the pulsations of KOI-972

**KEPLERIS • Ritvik Nayak • Exploratory research note**

When two catalogs time the same transit, subtracting their measurements cancels the common physical event time. Across **173,684 matched transits of 1,277 Kepler objects on 1,065 stars**, the position of a transit within Kepler’s 29.424-minute sampling interval predicted a large share of the disagreement in nine objects. An early fit removed **49.5–75.2% of later weighted residual power** in those nine. A second test, correcting for the 1,277 comparisons, found evidence for sampling dependence in 17 objects. Eight passed both tests.

The release includes a [table and units guide](FIELDS.md), [phase models](models.csv), an [offline calculator](translate.py), [per-object multiple-testing results](quarter_null.csv), and a [pulsator case study](#a-stellar-pulsation-mimics-a-planetary-timing-signal). It does not establish a new planet. The scientific contributions here are the paired measurements, predictive tests, and specific signal diagnoses. Sampling aliases, gravitational timing signals and pulsations in KOI-972 have existing literature. Priority for these particular results remains unverified.

![Two catalog differences compared with early predictions, a light-travel-time test and later residuals](sampling.svg)

## What the two clocks measure

We ingested 295,187 rows from [Holczer et al. 2016, Table 3](https://doi.org/10.26093/cds/vizier.22250009) and 1,945,900 rows from [Rowe et al. 2015, Table 2](https://doi.org/10.26093/cds/vizier.22170016). **These 2,241,087 records overlap.** Both reductions use Kepler photons. All dates here are BKJD, the barycentric Julian date minus 2,454,833. We added 67 d to the tables’ expected centers and converted Rowe residuals and errors from days to minutes. Although the Rowe column label calls the center measured, it follows a straight line in transit index to within 0.00014 min in the accepted multi-planet series. The table extends into Q17 despite the article’s Q1–Q12 title. See the [inventory](inventory.json) and [reader](sample.py).

We matched unique KOI and integer epochs, rejected separations over 5% of the orbital period and required at least 24 early and 12 later observations. We removed flagged Holczer outliers and overlaps, invalid or day-scale errors and offsets, and exceptionally uncertain events. We excluded Exoplanet Archive false positives. For two centers t and timing residuals y, the difference in minutes is

```
D = 1440 (t_Rowe − t_Holczer) + y_Rowe − y_Holczer
```

We reconstructed spacecraft times by subtracting TIMECORR from TIME for three stars and solving for the three spatial components of the light travel correction at 66,388 common cadence numbers. We projected this vector onto each target’s sky direction and interpolated the fractional cadence at the expected Holczer center. On two separate test stars, the maximum disagreement was [0.151 and 1.222 seconds](clock.json) over 66,387 timestamps each. The test concerns **sample number**. A one-second error in the sampling grid does not imply the same error in the transit measurement.

### Test 1 • Predict later differences

We fitted sine and cosine of the fractional cadence and a linear trend before BKJD 1080. The phase and amplitude were then held fixed. Each segment has a separate linear baseline. Inverse-error weights use the quadrature sum of the reported errors, floored at half the segment median. Timing residuals are clipped about the segment median at five times the larger of the median error and scaled median absolute deviation. The errors of the two catalogs are correlated. Formal scores serve as screening statistics.

We required an early score ≥4, a later projection ≥3, cosine of the phase difference ≥0.8, positive predictive gain and maximum later leverage below 0.25. We reduced the scores when fitted scatter or heteroscedasticity indicated larger errors. The gain is one minus the ratio of weighted residual sums of squares with and without the early prediction on the later data. The nine successes have 4,649 shared events, including 1,563 later events. The RMS columns use the **unweighted**, unclipped differences after a linear fit. See [all predictions](transfer.csv), [early and late fits](difference.csv), [phase bins](difference_phase.csv), and individual events [A](clocks_a.csv) and [B](clocks_b.csv).

| Planet | Shared events | Gain | Later RMS before → after, s |
|---|---:|---:|---:|
| Kepler-2 b | 541 | 74.7% | 16.84 → 9.50 |
| Kepler-13 b | 648 | 75.2% | 24.87 → 17.30 |
| Kepler-77 b | 336 | 67.9% | 15.02 → 9.00 |
| Kepler-423 b | 457 | 65.1% | 15.05 → 10.97 |
| Kepler-41 b | 653 | 62.9% | 17.38 → 10.80 |
| Kepler-17 b | 627 | 67.6% | 30.84 → 19.18 |
| Kepler-71 b | 313 | 68.8% | 18.23 → 10.57 |
| Kepler-45 b | 490 | 73.1% | 14.03 → 7.24 |
| Kepler-785 b | 584 | 49.5% | 22.59 → 18.21 |

None of [100 artificial sampling rates](difference_rates.csv), offset from the reconstructed phase by ±1 to ±50 times 0.00987 cycles/day, produced a success under these criteria. In a separate [diagnostic](barycentric.csv), we multiplied the measured light travel correction by factors from −1 through 3. The [mean gain for the nine](bary_grid.csv) was 46.6% at zero and peaked at **67.2% at exactly 1.00**, the measured scale. This is physically informative because the motion of the observatory changes the sampling phase over the year. It is a post-selection check. The nine were chosen for success at the true phase. Whole-mission ephemerides and quality flags also enter the analysis.

### Test 2 • Allow correlated errors within quarters

For each matched KOI we independently removed a line from the discrepancy and both basis functions in every quarter with at least four matches. We measured the squared two-component projection of the whole residual series. We then reversed the signs of complete quarterly contributions in all 65,536 combinations up to a common sign. The randomization is exact **under independent sign symmetry of quarter residuals**. Correlations between quarters, flag selection, and phase-dependent model errors can violate that assumption.

[Seventeen objects](quarter_null.csv) covering 9,710 matched events passed a Bonferroni threshold of 0.05/1,277. Thirteen had one exceedance including the observed arrangement and four had two. The correction applies to this frequency and family only. Kepler-17 b passed Test 1 but had only 14 usable quarters, making that threshold unreachable by the sign test. Thirty-one objects passed a less conservative Benjamini–Hochberg screen at 5%. The two tests share data. Repeating the within-quarter screen at [100 shifted rates](quarter_controls.csv) produced zero detections at 97 rates and one at each of the remaining three. To certify a negative decision quickly, the code counts single-quarter reversals first. Two such exceedances plus the original statistic already exceed the allowed count. All other cases receive full enumeration.

A plausible mechanism is a symmetric mismatch between the sampled transit edges and the fitted shape. Its first harmonic predicts a reversal of sign as the separation between the two limb crossings changes by one cadence. The [geometric rule](GEOMETRY.md) agreed with the fitted direction in 15 of 16 selected objects with usable geometry. Those cases motivated the test. In the [other 1,229 objects](geometry.csv) the mean aligned score was 0.039 with 95% host bootstrap interval −0.010 to 0.087 and one-sided sign-flip [p = 0.058](geometry_test.csv). The evidence does not justify a universal correction from geometry.

### Applying the calibration

Run `python translate.py 2.01 132.382147` from this directory with NumPy installed. The inputs are KOI and expected Holczer BKJD. The result is the early fit’s signed, phase-dependent contribution to Rowe minus Holczer, in seconds. The compact [clock](sample_clock.csv) reproduces the full interpolation to within 0.095 s of sampling time on the modeled events. The [18 models](models.csv) are the union of both screens. Check the individual [later and leave-one-quarter-out gains](transfer.csv) before applying a model. Subtracting this term from a Rowe timing is a way to compare with the Holczer scale. It cannot establish which catalog is correct or remove a common error. Neither a cadence match alone nor a reduction-dependent signal invalidates a planet.

## A stellar pulsation mimics a planetary timing signal

![Two cleaned transit profiles, raw and simulated timing signals, and an interaction test](pulsator.svg)

KIC 11013201 is a bright, rapidly rotating δ Scuti pulsator. KOI-972.01 matches the archived [TOI-4588 b entry](identity.json) in position and period. The second object, KOI-972.02, is an existing catalog candidate. The [earlier short-cadence study by Myers, Barnes & Ahlers](https://doi.org/10.3847/PSJ/abdb2e) measured a 16.2-hour rotation period and numerous pulsation frequencies. We used its approximate intrinsic frequencies. The long-cadence data alone permit reflected frequencies above and below the Nyquist limit.

In our survey of fixed planetary timing waveforms, KOI-972.01 had the most negative score in both catalogs, −5.85 and −4.45. A physically negative perturbing mass would make no sense. At each 13.119-day transit, the dominant [out-of-transit peak](pulsations.csv) at 15.522878 cycles/day samples a 36.856-day alias. The predicted second harmonic of the 7.822-day neighbor samples a 37.014-day alias. Their difference accumulates just 0.17 cycle over the data.

We masked both transit trains, subtracted a smoothed baseline, and fitted 14 oscillations in roughly 24-day segments, with linear changes in the sine and cosine coefficients of the first six. Outside the transits, the scatter dropped from 250 to 45 ppm. We refitted exposure-integrated trapezoids with a fixed approximate limb-darkening envelope, a slope and intercept per event, and a shared shape. A forward test then added only the fitted oscillations to perfectly periodic model transits on the actual observing grid.

| Series | Signed 37-day sine component, min |
|---|---:|
| Holczer timing catalog | −16.06 ± 2.45 |
| Rowe timing catalog | −13.88 ± 3.19 |
| Our original 82 timings | −11.01 ± 3.00 |
| Periodic transits with fitted stellar oscillations | −10.80 ± 3.21 |
| Our cleaned 82 timings | −0.06 ± 0.49 |

The [simulated clock](koi972_clock.csv) correlated at r = 0.746 with 81 [shared Holczer residuals](koi972_shared.csv). Its correlation with Rowe was lower, 0.359 for the nonlinear fit and 0.653 for the linearized estimator. The [sine coefficients](koi972_response.csv) include a free cosine, ephemeris and first harmonic. Their errors include a scatter floor. The raw and synthetic fits use cleaned timing weights, so their unscaled χ² values are not calibrated. The effect persists in [alternative extractions](sine_controls.csv). Twelve [injections](timing_injections.csv) shifted the transits in the actual light curve by 2, 10 or 20 minutes at four phases. Recovery was 97.8–113.8% of the input amplitude. This test checks attenuation at the suspect frequency for that shape and mask.

### The smaller transit persists

The secondary signal has a fitted [period of 7.821925 ± 0.000038 d](shapes.csv), epoch 890.03774 ± 0.00215 BKJD, depth **38.55 ± 2.09 ppm** and duration 5.63 ± 0.31 h. Errors are local, event-cluster estimates. Of 138 well-covered [events](koi972_depths.csv), 130 are dimmer. Odd and even mean contrasts are 40.1 ± 3.0 and 36.7 ± 2.6 ppm. The [four detector seasons](event_checks.csv) give means of 36.5–42.2 ppm. The alternate SAP aperture fit gives 36.22 ± 1.83 ppm. Repeating the pulsation subtraction with [69 displaced masks](sham_depths.csv) gave no equal-depth event train. The opposite-phase contrast was 1.49 ± 2.29 ppm. This checks a known period and does not estimate a blind detection probability.

There are reasons for caution. The archived candidate score is zero with LPP_ALT and CENT_SATURATED flags. The [pipeline offsets](tce_context.csv) from difference images are 3.85 ± 1.70 arcsec for the secondary and 5.21 ± 1.52 arcsec even for the primary. The secondary shows no strong [seasonal moment shift](centroids.csv) after pointing correction, but saturation limits localization. For an undiluted, uniform disk with radius 1.55 solar radii and mass 1.684 solar masses from Myers et al., the secondary would imply a [radius ratio of 0.00621](sizes.csv), about 1.05 Earth radii at 0.0917 au. Its fitted duration exceeds the 4.73 h maximum for a circular central transit under those assumptions. A model with ingress fixed to 1% of the duration gives 4.68 h but increases χ² by 10.5. Limb darkening, geometry, timing scatter and dilution affect these estimates. The host assignment and planetary nature remain unresolved.

### An interaction hint fails stronger controls

At the predicted 5:3 beat period of 414.57 d, the [nonlinear flux fits](flux_alternatives.csv) give timing amplitudes of 1.06 and 8.71 min. The [linear timing responses](mutual.csv) have a phase cosine of −0.997. This motivated the [mutual test](MUTUAL.md) after seeing the data. Its [quarter sign test](mutual_null.csv) gives a fixed-period tail fraction of 0.0331, rising to about 0.14 after allowing a Kepler-year component and 0.15 for SAP. For 433 tested frequencies, 96.4% of controls reached the observed beat power somewhere. The [single-train tests](flux_timing.csv) also lack exceptional maxima. The analogous Kepler-1050 clocks are almost in phase at their 173.75-day beat. Neither result yields a dynamical confirmation.

The archive’s composite TOI-4588 b epoch is 19.74 min later than a long extrapolation from the cleaned Kepler fit. The catalog entry is not an independent measured transit with a verified uncertainty. We did not count it as timing evidence.

### Six hundred apparent dips can still be a stellar signal

We scanned 268,015 periods from 0.55 to 360 d per star and sign after masking transits, for **1,072,060 period and sign evaluations** on KOI-972 and Kepler-1050. A box search over four durations at each period produced high formal white-noise scores. Inverted light curves produced [higher maxima on both stars](extra_search.csv). Several long-period events sit near gaps. For instance, the deepest event of the 230.51 d trial has 17 in-window points and no valid local comparison points on either side. See [ranked peaks](extra_peaks.csv), [event support](long_events.csv), and [local remeasurements](extra_vet.csv).

One apparent 2.138 d train covered 607 windows. Four short-period peaks had a more direct explanation. We fitted the dominant intrinsic stellar frequencies on early data, using the Myers et al. short-cadence identifications to choose the frequency neighborhoods. The difference between 33.416177 and 27.972375 cycles/day predicts a [5.4438023 cycles/day component](combinations.csv) with early and late semiamplitudes 9.64 and 9.09 ppm. Myers et al. already list a nearby 63.02353 μHz oscillation in a short segment. The frequency match supports a combination signal. It cannot distinguish nonlinear stellar coupling from instrumental mixing.

Subtracting a sinusoid fitted to early data at this difference frequency reduced later box contrasts at 0.734775 and 0.551086 d from **9.82 and 7.84 ppm to 1.14 and −1.10 ppm**. A separate [residual peak](residual_power.csv) near 0.936 cycles/day similarly reduced later contrasts at 2.137646 and 1.068941 d to 0.61 and −3.37 ppm. The original box periods used the full mission. These [signal attribution tests](notch.csv) quantify the sensitivity to stellar frequencies.

## How the survey led to these tests

The [original design](PROTOCOL.md) tested the chopping signal from conjunctions between neighboring transiting planets. The [free-frequency search](FREE_FREQUENCY.md), [sampling test](SAMPLING.md), [geometric model](GEOMETRY.md), and [mutual timing test](MUTUAL.md) were exploratory extensions. None was externally registered. The following counts describe different selections of the same underlying data.

### Timings at planetary conjunctions

![Mean signed response for neighboring planets among the full sample, previously tagged systems and controls](neighbors.svg)

Among non-false-positive multi-planet KOIs with periods above 0.25 d, positive durations and stellar mass estimates, we tested adjacent pairs with period ratios from 1.2 through 3.5. We required at least 24 acceptable timings of the affected planet. We masked predicted overlaps with every other transiting object on the star. A signed fit used the first 20 circular coplanar harmonics from [Deck & Agol 2015](https://arxiv.org/abs/1411.0004), with clock phases determined by the catalog. We removed a linear ephemeris and allowed an unconstrained sine and cosine for the sampled harmonic nearest first-order resonance. The model simultaneously fits eligible adjacent perturbers of each target. We bounded weights and used the largest of the formal, residual-scatter and heteroscedastic errors. The score is the fitted coefficient divided by this error. We averaged scores within each host, then used whole-host sign reversals and bootstrap intervals.

| Timing reduction | Directed tests | Hosts | Distinct retained timing rows | All-host mean ± SE | Tagged | Untagged |
|---|---:|---:|---:|---:|---:|---:|
| [Holczer](hol_signed.csv) | 872 | 411 | 64,763 | 0.123 ± 0.045 | 0.252 ± 0.065 | 0.027 ± 0.062 |
| [Rowe](rowe_signed.csv) | 1,402 | 538 | 182,589 | 0.051 ± 0.037 | 0.217 ± 0.060 | −0.038 ± 0.045 |

A host was tagged if any member had a Holczer V flag, an [Ofir et al. 2018](https://doi.org/10.26093/cds/vizier.22340009) or [Hadden & Lithwick 2017](https://doi.org/10.26093/cds/vizier.51540005) match, an archive TTV flag or any reported mass field in the retrieved Kepler-name planetary systems rows. Name and catalog coverage are incomplete. A tag does not guarantee a robust measurement. The signed excess was concentrated among tagged systems, with one-sided sign-flip p of 0.000050 and 0.000170 for Holczer and Rowe. Untagged results had p of 0.334 and 0.798. The all-host results had p of 0.003 and 0.080. See [all tests and intervals](population.csv), [early and late scores](split.csv), and [mask, trend and alias sensitivity](sensitivity.csv). H17 in the figure denotes a matched perturbing planet, and tight cuts require scale below two, at least 35 timings and at least 14 effective leverage-weighted observations.

**The fitted mass-scale coefficients are diagnostics.** Sixteen weak circular synthetic responses from independent [Newtonian integrations](experiments.py) recovered both signs and amplitudes within 0.11%. At larger masses and finite eccentricities the approximations can fail badly. A Kepler-9-like configuration returned the wrong sign even on circular initial orbits. On real data the simple Kepler-9 b coefficient was about 14,042 Earth masses with residual scale 119, while the Hadden & Lithwick reference is 43.5. Kepler-177 b gave 6.39 ± 0.98 and 5.98 ± 0.81 Earth-mass equivalents against 5.4 in that reference. These fits neither replace photodynamical mass analyses nor establish additional planets. See [all numerical injections](dynamical_injections.csv) and [Ofir, Yoffe & Aharonson](https://arxiv.org/abs/2410.11401) for broader context.

### Looking for extra clocks

The [free-frequency search](free_search.py) used a weighted Fourier fit with a floating line and one sinusoid on transit indices before BKJD 1080, from two early cycles through just below the sampling Nyquist frequency. We fixed the sinusoid for the later segment. The same early and late thresholds as Test 1 produced [22 Holczer and 37 Rowe successes](free_counts.csv) from 2,882,422 trial frequencies. That search involved 1,308 and 2,721 objects and 901,296 timing rows in aggregate. Public extracts retain early scores ≥4 or both scores ≥2.75 for [Holczer](free_hol.csv) and [Rowe](free_rowe.csv). Their alias columns give absolute mission-cycle offsets from the nearest of five harmonics of another known planet, cadence or [catalog rotation period](https://doi.org/10.26093/cds/vizier.22110024), when available. Missing values indicate missing comparisons.

Here the tag is per object and uses the Holczer V, Ofir and archive timing flags. Eleven untagged Rowe cases passed, versus zero untagged Holczer cases. Five of the eleven also passed the first-harmonic detector test on the Rowe series. The remaining six require caution. In particular, Kepler-1171 b has a strong 15.47 d Rowe modulation, while the strongest early Holczer peak is at 3.15 d. A clock in only one reduction cannot establish an unseen planet.

Seven of the eleven untagged cases had enough [common events](replications.csv) to refit the early Rowe waveform at its selected period and test it in both later reductions. **Only Kepler-1739 b, KOI-1170.01, improved both**. Across 93 shared events, the 203.90 d early model reduced later weighted error power by 20.8% in Rowe and 14.0% in Holczer. On the full respective series, [quarter sign reversals](candidate1739.csv) with a frequency search gave a Rowe amplitude of 7.42 min and within-series tail fraction of 0.00061. The Holczer amplitude was 3.86 min with a search tail fraction of 1.00. Allowing half a Kepler year as an additional nuisance period weakened the Rowe result to 0.0061. Even the smaller tail fraction fails Bonferroni correction across the 2,721 Rowe searches. The catalog discrepancy, shared photons and prior selection leave this as a follow-up lead only.

After restricting to the spacecraft reconstruction interval, **13 Rowe series and one Holczer series** passed the [sampling test](sampling_cases.csv), compared with at most two at each [artificial rate](sampling_counts.csv). The test on shared-event discrepancies above was developed to reduce confusion with true orbital signals. For example, Kepler-18 c has a strong physical timing signal near a cadence alias and passes the single-catalog test. It fails the paired prediction thresholds. The free searches do not place exclusion limits on low-mass companions.

## Reproduce and audit

The downloadable [inputs](sources.csv) include exact archive URLs, byte counts and SHA-256 digests. We read [36 new Kepler light curves](products.csv) with 139,556 rows, retaining 113,526 finite quality-zero measurements, and used [51 previously archived light curves](clock_sources.csv) as timing references. The [literature and archive ledger](literature.csv) lists zero-byte entries for requests that failed with upstream HTTP 503. In particular, new TESS, Gaia, SIMBAD and some literature queries failed. We could not retrieve seven attempted short-cadence products. We used the available Kepler data, NASA Exoplanet Archive catalogs, the [published TESS timing study](https://arxiv.org/abs/2207.08917) for context and [reference papers](references.csv). We have no independently measured TESS epoch or pixel localization for the two systems here. The results do not imply complete literature coverage.

Run the following in this directory with Python 3.12. The first check uses the public tables and no network. The full replay downloads the analytical inputs into a cache and writes outputs to a separate `rebuilt` directory.

```sh
python -m pip install -r requirements.txt
python verify.py
export DYNAMICS=/tmp/kepleris-dynamics
python reproduce.py --fetch
```

Use `--group pairing`, `--group gravity` or `--group light` with [reproduce.py](reproduce.py) for subsets. Omit `--fetch` to reuse an existing cache. Live queries can change, including timestamped VizieR headers. The replay records retrieved hashes and warns on differences. Add `--strict` to stop on discrepancies. With the original source cache, `python verify.py --raw` checks all 106 source digests including optional reading material. The [verification code](verify.py) also checks catalog arithmetic, bootstrap products, test overlaps, interpolation, injections and figures. Raw astronomical files stay outside the published directory.

The two archived extracts do not provide statistically independent confirmation. Numerical tail fractions are conditional on the listed assumptions and selections. Further independent reductions, a short-cadence check, fresh ephemerides and source localization would be particularly valuable before interpreting any remaining anomaly as a planet.
