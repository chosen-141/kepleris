# A second transit signal at KOI-972 across Kepler and TESS

**A 7.82-day dip recurs at the phase predicted from Kepler, with moderate support from independent TESS photometry.** The target is KIC 11013201, TIC 48031665. The well-established 13.12-day signal is TOI-4588 b. The inner signal is the existing candidate KOI-972.02. The contribution here is a test on later observations, a check of pulsation leakage, a pixel constraint and a test of orbital geometry. The host and the planetary nature of the inner signal remain open.

![Flux around the time predicted by Kepler](holdout.svg)

## What the independent data say

I applied the earlier [Kepler-only ephemeris and trapezoid](frozen.csv) to all twelve available two-minute TESS sectors for this star. I fixed the period at 7.82192464025 days and the center at BJD 2455723.037737362. The template lasts 5.62574 hours with each ingress or egress lasting 17.21% of the total duration. The fixed-phase test fits only the depth and local baselines. TESS did not enter that template, though the processing and follow-up checks here are exploratory.

| Data and reduction | Usable dips | Depth in ppm | Removing one quarter or sector |
|---|---:|---:|---:|
| Kepler long cadence | 123 | 35.86 ± 2.18 | 34.95–37.33 |
| Kepler short cadence | 20 | 35.69 ± 6.81 | 32.30–44.78 |
| TESS corrected flux | 30 | 54.13 ± 16.15 | 45.96–59.97 |
| TESS simple aperture | 30 | 69.27 ± 19.72 | 56.12–77.51 |
| TESS corrected, inner train unmasked | 30 | 55.65 ± 12.26 | 49.80–60.97 |
| TESS local line and pulsations only | 29 | 43.30 ± 20.13 | 29.19–52.49 |
| TESS local quadratic and pulsations only | 29 | 38.79 ± 17.77 | 29.88–45.93 |

These are errors grouped by quarter or sector. Kepler long and short cadence share photons. All TESS variants reuse the same sectors. The [event measurements](events.csv), [fit summaries](holdout.csv), [processing controls](vetoes.csv) and [local fits](independent.csv) allow direct comparisons.

In the main TESS test 24 of 4,096 possible sector sign patterns gave a dip at least this strong, a **one-sided fraction of 0.00586** under independent, symmetric sector errors. The fully local fits give 0.0217 and 0.0325. In a separate offset test, independently moving the template in each sector gave [47 in 100,001 including the reference](phase_mix.csv) for the main reduction and fractions 0.0273 and 0.0420 for the two local alternatives. The tests make different assumptions about stationarity, observing gaps and correlations. Neither measures a planet false-positive probability. No survey-wide correction is implicit.

A stricter [year grouping](years.csv) treats adjacent sectors in one calendar year as dependent. The [five annual corrected-flux depths](annual.csv) are all positive, spanning 17 to 147 ppm. With only five groups the main one-sided sign fraction is 1/32. The local line variant gives 2/32.

Important limitations remain.

- The first 15 TESS events average 80.3 ± 24.1 ppm, the last 15 only 31.2 ± 25.9. At the [archived DR25 period, epoch and shorter duration](catalog.csv) the main TESS measurement becomes 39.45 ± 15.30 ppm. Relative to these choices the TESS depth is uncertain.
- At 301 [common phase offsets](shams.csv), the main corrected-flux control reaches 53.87 ppm and the simple-aperture control reaches 71.26 ppm. Nearby shifts overlap and the latter maximum exceeds its on-target depth. A blind search of this light curve would have much weaker evidence.
- Kepler long-cadence odd and even depths agree at 36.62 ± 3.82 and 35.23 ± 2.45 ppm. The dip half an orbit later measures 1.49 ± 1.59 ppm. An eccentric eclipse can occur elsewhere.
- Omitting the candidate mask during stellar fitting attenuates the recovered Kepler depth. Adding a 38.554 ppm transit at that same phase **before** the unmasked reduction increases the fitted depth by 28.19 ppm in long cadence, 37.32 in short cadence and 36.00 in TESS. This is a local transfer check with a real signal already present. It does not test survey completeness.

![TESS and Kepler controls](checks.svg)

## Tests of the star and the scene

The [earlier analysis](../dynamics/README.md) showed that this rapidly rotating δ Scuti star can mimic dynamical signals. I projected stellar sinusoids fitted outside both transit windows into the actual depth estimator at the measured cadence times. A 5.443802333 cycle/day combination frequency could contribute at most 0.049 ppm in long cadence with its measured residual amplitude. Including this frequency and 24 strong, separated residual peaks gives the following [leakage test](leakage.csv).

| Residual series | Fitted leakage in ppm | Sum of worst-phase amplitudes in ppm | Depth after subtraction in ppm |
|---|---:|---:|---:|
| Kepler long | +0.27 | 0.91 | 35.59 |
| Kepler short | −0.02 | 0.83 | 35.72 |
| TESS | +9.02 | 28.51 | 45.11 |

These are conditional bounds for [specific coherent lines](modes.csv) at fitted amplitudes. Frequency drift, time-dependent amplitudes, unmeasured modes and instrumental signals can escape this test. The bound is especially loose for TESS.

The target saturates Kepler pixels. Archive [difference-image offsets](../dynamics/tce_context.csv) reach 3.85 ± 1.70 arcsec for the inner candidate and even 5.21 ± 1.52 for the established outer transit. I summed along the detector rows before comparing the column moment of light lost during each eclipse. This reduces sensitivity to vertical charge bleeding. The primary is the internal position reference.

Across 70 outer and 116 inner events, the [candidate minus primary displacement](localization.csv) is **−0.080 detector columns** with a quarter bootstrap 95% interval of **−0.222 to +0.062**. The full downloaded stamp gives −0.113 [−0.264, +0.046]. The column direction barely changes across spacecraft seasons. The observation gives only one sky coordinate.

[Gaia DR3 source 2119765376478022272](neighbors.csv) lies 7.669 arcsec away and supplies about 43 ppm of the target flux in Gaia G. Its projected center would be +1.71 columns. Even after accounting for aperture loss in [three approximate Gaussian images](pixel_response.csv), its modeled offset is +1.30 to +1.63 columns. This disfavors that particular contaminant. The calculation uses a simplified optical response, Gaia epoch positions and G-band contrast, with no full saturation simulation. Unresolved companions, displacements along rows and instrumental artifacts remain possible.

## Physical interpretation if both signals belong to this star

[Myers, Barnes & Ahlers (2021)](https://doi.org/10.3847/PSJ/abdb2e) discuss a 1.55 solar-radius, 1.684 solar-mass star. With those inputs, catalog limb darkening and a spherical star, the [Kepler long-cadence fit](shapes.csv) gives a circular inner transit lasting 4.71 hours with an inferred radius of **0.95 Earth radii**. The more flexible trapezoid fits 5.37 hours in this reduction. Its weighted residual sum of squares improves by just 3.64 with quarter scatter 3.07. The long trapezoid duration by itself gives little reason to insist on eccentricity.

| Stellar and photometric assumptions | Conditional inner radius in Earth radii |
|---|---:|
| Main Kepler reduction, catalog limb darkening | 0.954 |
| Same star, Myers limb darkening | 0.937 |
| Simple aperture, catalog limb darkening | 0.914 |
| Kepler short cadence, catalog limb darkening | 0.959 |
| 1.57 solar radii and 1.85 solar masses from Luo et al. | 0.968 |
| Legacy cumulative catalog, 4.24 solar radii and 2.018 solar masses | 3.168 |

These are model sensitivities. The quoted digits allow reproduction. Stellar parameters, gravity darkening, dilution and host ambiguity dominate the physical interpretation. The legacy large-star model fits the outer transit much worse. No validated radius measurement follows from this exercise.

With the inner orbit forced into the outer planet's inferred circular plane, its predicted duration falls to 4.20 hours. The [weighted penalty](plane.csv) is 21.57 with quarter scatter 11.53, falling to 8.12 with scatter 5.75 on simple-aperture flux. Eleven of 17 quarters favor the extra inclination freedom. The orbital tilt, eccentricity and stellar surface brightness are degenerate.

In a [leave-one-quarter-out test](shape_delete.csv), each quarter was predicted from the other quarters. The free-inclination fit reduced the total held-out error by 19.31 in the corrected light curve and 5.07 in simple-aperture flux. Both improved 11 of 17 quarters. Refit radii range from 0.944 to 0.972 Earth radii for corrected flux, with a conditional jackknife error of 0.024 Earth radii. This measures the sensitivity to individual quarters under fixed stellar and orbital assumptions.

A separate [predictive check](predictions.csv) transfers the Kepler-only physical light curve into TESS, fixing depth, time offset, duration and shape while changing only the exposure integration. The model reduces the TESS weighted residual sum of squares by 17.72, improving seven of twelve sectors. A free rescaling would give 1.48 ± 0.46 times the Kepler depth. The model ignores bandpass dependence in limb darkening. This exploratory check shares the main TESS data.

## Timing and the control system

For **TOI-4588 b**, a linear fit to 77 Kepler long-cadence and 18 TESS events gives

    BJD(TDB) = 2455698.011798 + 13.118960884 × epoch

The [grouped delete-one errors](timing_delete.csv) are 0.32 minutes at epoch zero and 0.425 seconds in period. Simple-aperture flux gives 13.118958632 days to the shown precision. These are conditional on a constant period and the fixed symmetric template. The earlier Kepler ephemeris places the outer TESS transits about 8.5 ± 3.0 minutes early. There is no strong evidence here for orbital decay.

The [inner timing fits](timing.csv) are unstable. Searching a wider time interval moves the corrected TESS solution to +77 minutes and the simple-aperture solution to the vicinity of the +108 minute boundary. Even the best corrected-flux shift improves the fixed-phase score by less than two. The fixed-phase depth evidence does not justify a revised inner clock or a unique perturber.

For **Kepler-1739 b**, the previous [catalog timing search](../dynamics/candidate1739.csv) selected a 203.896-day modulation. A [direct fit to 124 Kepler long-cadence transits](ttv1739.csv) gives a 4.38 ± 1.30 minute amplitude and a weighted improvement of 11.75. Simple-aperture flux gives 4.19 ± 1.45 minutes. A 166.8-day alternative also improves the main score by 8.11. The 25 short-cadence events span only two quarters and the fitted amplitude varies from 1.50 to 7.61 minutes between reductions. The three available TESS sectors are too noisy to establish the transit independently. The long-cadence photons overlap the original search, whose signal failed survey-wide correction. This remains a timing lead.

## Prior work and classification

The NASA Exoplanet Archive cumulative entry for K00972.02 has disposition CANDIDATE, score 0.0, flags LPP_ALT and CENT_SATURATED, and provenance q1_q17_dr25_sup_koi. The score is a classification robustness metric. The four broad false-positive indicators are zero. The [planetary system records](literature_periods.csv) and TOI metadata identify the 13.12-day signal. [Luo et al. (2026)](https://doi.org/10.3847/1538-3881/ae3a88) discuss TIC 48031665 and a 13.11869-day candidate. Their false-positive estimate belongs to the outer signal. [Lafarga et al. (2026)](https://doi.org/10.1093/mnras/stag512) supply the outer TESS ephemeris in the archive. The [OpenAlex results](papers.csv) and accessible sources do not establish priority for the inner signal analysis. Exact-name queries can miss catalog papers. Later [archive and literature requests](literature.csv) returned HTTP 503 during this run. Results for unavailable sources have zero bytes.

See [methods and reproduction](METHODS.md) for the public files, formulas, masks and verification commands.
