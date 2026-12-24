# Kepler-1517 · A transit with a disputed companion

**The dimming repeats every 5.546085 days. The mass is unresolved.** The [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-1517%20b) and cumulative KOI export identify K03728.01 as a confirmed planet. [Lillo-Box et al. 2016](https://doi.org/10.1051/0004-6361/201528002) classify KOI-3728.01 as a false-positive planet and infer 83 ± 13 Jupiter masses from its light curve. These names refer to KIC 7515679, also TIC 158555987. The earlier KEPLERIS release counted this as a planet recovery. We now count it **only as recovery of a disputed transit signal**.

Our strongest contribution is a test of how a nearby oscillation distorts the apparent orbital signal. A two-frequency model trained on one part of the Kepler mission predicted the varying second harmonic better in **17 of 17** opposite-part quarters. Transferring the fixed model to TESS years later failed. Published velocities also disagree at matching orbital phases. These results warrant renewed spectroscopy. The light curve alone cannot settle the classification.

## What causes the changing phase curve?

![Kepler cross-predictions and nightly velocities](beat.svg)

**A and B** show two coordinates of a wave that repeats twice per orbit. A circular orbit with steady ellipsoidal distortion would tend to keep the coefficients steady. We measured them from out-of-transit data in each quarter. The green curves add one oscillation with a slightly different frequency. The vertical dotted line divides training periods. Q1–9 predicted Q10–17 and vice versa. The star’s faster variations and instrumental trends were fitted separately inside every quarter. This is a retrospective prediction of the slower signal conditional on that preprocessing.

**C** shows the [nightly radial velocities](nightly.csv) from [Lillo-Box et al. 2015](https://doi.org/10.1051/0004-6361/201425272). Error bars use the mean of the upper and lower errors per exposure before combining observations. The dashed example attributes the entire orbital sine to Doppler beaming. Both curves use the same systemic velocity for display.

| Test | Result |
|---|---|
| Orbital frequency | 0.18030743 cycles/day |
| Twice that frequency | 0.36061486 cycles/day |
| Nearby frequency from Q1–9 alone | 0.35882369 cycles/day |
| Nearby frequency from Q10–17 alone | 0.35881633 cycles/day |
| Twice the frequency of the [binary catalogue entry](https://keplerebs.villanova.edu/overview/?k=7515679) | 0.35775390 cycles/day |
| Corrected flux, Q1–9 predicting Q10–17 | RMS falls from 289.36 to 278.27 ppm |
| Corrected flux, Q10–17 predicting Q1–9 | RMS falls from 273.89 to 261.21 ppm |
| Aperture flux cross-check | Error falls in 16 of 17 quarters |

When two waves have frequencies this close, they move in and out of step over roughly **556 days**. The extra component has a fitted amplitude near 113 ppm. The signal could be stellar variability, a combination frequency or a changing waveform. The numerical agreement across halves does not prove an independent physical mode. We designed this test after examining the data. The 17 comparisons share two fitted models and cannot be treated as independent coin flips.

The [cross-predictions](forecast.csv) also tested the catalogue binary frequency doubled. It worsened the corrected-flux RMS in both directions. The [individual projections](projection.csv) and [local spectrum](vicinity.csv) preserve the comparison. On the ten later [TESS sectors](../independent/README.md), adding the frozen Kepler oscillation increased mean squared vector error from 12,925 to 17,421 ppm². This [direct extrapolation](external.csv) assumes unchanged amplitude, phase, frequency and passband response over years. Small errors can accumulate into a large phase shift.

## Transit timing and source

![Joint transit timing measurements and the positive and inverted search distributions](timing.svg)

**A** shows offsets from P = 5.546083089 d and BKJD 133.50348. **B** summarizes the separate [32-system search](SURVEY.md).

A fit to **211 Kepler and 39 TESS windows** gives this working linear ephemeris, with integer cycle number E and times in days.

```text
BJD_TDB(E) = 2454966.503296 + 5.546085013 × E
```

The 95% resampling interval for the period is 5.54608326–5.54608670 days. We used 27 segment estimates (one per quarter or sector) weighted by the number of covered events. The reference model gives 1.35 minutes weighted RMS across segments. Resampling 10,000 times separately within each mission retains shared errors within a segment. It misses systematic timing errors and uncertainty in the assumed cycle count. The last digits support reproduction. We found no compelling evidence for a change to the published period or for orbital decay.

We projected a symmetric trapezoid with 20% ingress and egress and duration 2.56 hours through an 11-point exposure average. We fitted one shift on a 15-second grid within ±36 minutes, eliminating a quadratic baseline for each event in a ±0.185-day window. The Kepler exposure approximation is one cadence. We used two minutes for TESS. Events need both baseline shoulders and at least three central Kepler or 25 TESS points. [Alternative templates, baselines and weights](ephemeris.csv) give combined periods from 5.5460838 to 5.5460851 d. [Segment timings](timings.csv) are measured against the original epoch.

A separate [fixed-depth test](local.csv) used 222 Kepler transit windows with at least one central cadence and two well-covered shoulders. The mean local deficit was 1,965 ± 11 ppm. Even and odd means were 1,956 ± 15 and 1,975 ± 15 ppm. This provides no support for persistent alternating depths like the exploratory TESS contrast. The [TESS template fit](../independent/README.md) found 2,201 ± 76 ppm. These estimators and passbands differ. Simple means below use event scatter divided by the square root of the sample count. Correlations can increase uncertainty.

| Other windows | N | Mean deficit in ppm |
|---|---:|---:|
| Halfway between transits | 220 | −0.1 ± 8.8 |
| Kirk ephemeris at 5.5904352 days | 204 | 16.2 ± 8.9 |
| Second DR25 trigger at 5.54739 days | 220 | 15.5 ± 10.3 |

The last two use BKJD 165.132442 and 131.921, respectively. The depth test uses a central half-width of 0.042 day, shortened to 0.018 day for the second trigger, and local quadratics fit over 0.08–0.185 day on each side. The secondary searches mask known primary windows. No second narrow eclipse is established. The binary catalogue quotes a large epoch uncertainty. This test cannot exclude other phases or broad modulation.

We analysed 18 Kepler light curves, Q0–17, with 57,873 clean samples. Q0 was too short for the harmonic fit. For 201 primary windows across Q1–17 with stricter pixel coverage, the median [lost-light centroid](pixels.csv) was 0.061 Kepler pixel from the target. Three [TESS images](../independent/pixels.csv) favour the same target over two neighbours. Unresolved companions remain possible. Centroids localize the large transit, not the much smaller out-of-transit modulation.

## What can the light say about mass?

For each quarter, normalize both fluxes to their medians. Mask ±0.12 d at primary transit and fit a cubic trend and three harmonics at the catalogue ephemeris. Select up to 18 additional sine/cosine pairs on the corrected-flux residuals from 0.41 to 3 cycles/day, avoiding the third harmonic within one inverse quarter. Refit the design to both fluxes. Retain the orbital terms and residuals. Inspect [0, 8 and 18 modes with and without the half-phase mask](fourier.csv). The primary corrected sine is positive in every quarter under all six choices.

The full fit adds a nearby component selected on a grid ±0.012 cycles/day around twice the orbital frequency and both harmonics of the Kirk period. The [joint coefficients](phase.json) give **+66.5 ppm** for the orbital sine (95% quarter bootstrap 57.7–73.8, 10,000 draws) and **−82.1 ppm** for the second cosine. Leaving out one quarter gives +64.6 to +68.5 ppm. Raw aperture flux gives +63.4 ppm. The second harmonic is particularly sensitive to the nearby frequency. The bootstrap holds frequency selection and detrending fixed. Independently, the TESS sine is +51 ± 28 ppm with a Student 95% interval of −11 to +114 ppm.

For a consistency check only, let A = B K / c, using the 2016 paper's beaming factor B = 3.14. Assigning all 66.5 ppm to beaming implies K ≈ 6.35 km/s. With a 1.53-solar-mass host, circular orbit and edge-on geometry, this corresponds to approximately 76 Jupiter masses. With a 2.10-solar-mass host it gives about 93. These conditional values **are not measured masses or confidence bounds**. They ignore stellar oscillations, phase shifts, dilution and uncertainties in the beaming model. The second harmonic also depends strongly on the stellar radius.

**A consistency issue worth checking.** Table 4 in the [2016 preprint](https://arxiv.org/abs/1606.02398) gives central values 2.10 solar masses, 83 Jupiter masses and 0.137 au for KOI-3728. Using its listed period and masses, Kepler’s third law gives about 0.0795 au. Treating 0.137 au as the relative orbital semimajor axis at that period implies a total mass near 11.15 solar masses. These point summaries cannot all be imposed together as a self-consistent circular model. Marginal summaries need not correspond to one joint fit. The calculation does not establish why the entries differ or invalidate an entire analysis.

## Spectroscopy and the next decisive test

The [2015 paper](https://arxiv.org/abs/1501.05183) reports a tentative amplitude 4.810 ± 2.775 km/s and emphasizes rapid rotation. We retrieved all 40 velocities from [Table A.11 via VizieR](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A+A/576/A88). The published JD offset is 2,456,000. We approximated JD as BJD for this phase comparison. Several minutes of timing correction are small relative to the velocity errors. The two measurements with identical published time are retained within the same night.

Night 354 and night 498 sample almost the same phase, near maximum predicted approach. Their weighted means differ by **21.62 km/s**, from −36.64 to −58.26 km/s. The [16-night circular fit](rv.csv) at the fixed transit ephemeris uses velocity γ − K sin(2π phase). It gives signed K = +0.50 km/s with formal error 0.91 and χ² = 48.1 for 14 degrees of freedom. The poor fit makes that formal error unreliable. A night bootstrap spans −5.30 to +4.10 km/s. Negative values indicate opposite phase. Allowing an illustrative 4 km/s nightly error floor gives +0.27 ± 1.76 km/s. [Individual-exposure sensitivity tests](sensitivity.csv) yield +0.51 to +3.37 km/s across symmetric or asymmetric Gaussian and Student-t errors. These refits differ in likelihood and treatment of nights from the published estimate.

[Archive queries](spectra.csv) also returned LAMOST DR7 observations 159614208 and 581808159 with −43.69 ± 6.17 and −53.98 ± 6.35 km/s. Gaia DR3 source 2102974833192340224 has mean velocity −50.59 ± 2.30 km/s over 18 transits and a constant-velocity test p-value of 0.793. These summaries do not supply a precise independent orbit. Combining instrument zero points without calibration would mislead.

**Next experiment.** Obtain repeat spectra near phases 0.25 and 0.75 on multiple nights, plus points near conjunction. Aim for uncertainty below 1 km/s per night on this broad-lined star. Retrieve the original exposures for nights 354 and 498, inspect their wavelength calibrations and line profiles, and fit the spectra with instrument offsets and pulsation terms. Require the mass interpretation to agree with transit geometry, stellar density, spectroscopy and the out-of-transit light curve.

[Run the analysis](RUN.md) · [Cross-mission check](../independent/README.md) · [Additional transit search](SURVEY.md)
