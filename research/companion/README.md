# Kepler-1517 · A possible stellar frequency combination

**The extra 112 ppm wave near twice the orbital frequency has a specific alternative explanation.** Two other Kepler peaks differ by 0.35882312 cycles/day, consistent with the measured 0.35882306. That difference predicts the wave about as well as fitting its frequency directly across two halves of Kepler. In all four detector orientations, its light comes from close to the transit source. The data leave open which oscillations drive the others and whether some of the orbital wave also comes from the star.

A separate check using the transit shape, infrared fluxes and Gaia distance favors a star near two solar radii. That changes the interpretation of the [disputed mass](../full/README.md). Spectroscopy is still essential. These are retrospective tests of one known system, KIC 7515679 = TIC 158555987 = KOI-3728.

![Two independent exposure-integrated fits and positions of six oscillations relative to the transit](companion.svg)

**A** shows local baseline-corrected means in six-minute Kepler and twelve-minute TESS bins. Lines integrate each model over one exposure. Fits use the individual cadences. **B** compares signed intensity centroids with the transit in each detector channel. Frequencies are in cycles/day. F is the orbital frequency.

## What the spectrum permits

Using the [updated ephemeris](../full/README.md), F = 1 / 5.546085013 d and time zero is BKJD 133.503296. We excluded samples within 0.12 d of primary transit, kept quality-zero times with both fluxes finite, divided by each segment median and removed a cubic. This leaves 55,467 Kepler samples from Q0–17 and 168,163 two-minute TESS samples in ten sectors.

We conditioned on F, 2F, 3F and a seed near 0.35882. We selected 40 further peaks in 0.03–3.3 cycles/day by iterative Lomb–Scargle on corrected Kepler flux with joint amplitude refits. We then refined all 41 non-orbital frequencies together. [Lines](lines.csv) gives semiamplitudes in ppm and angles of the cosine coefficient minus i times the sine coefficient. IDs 44–47 are extra fixed probes. Frequency errors are linearized delete-one-quarter jackknife scales conditional on the selected peaks. Fixed frequencies have zero listed error by construction.

| [Pair test](pairs.csv) | Difference from target in cycles/day | Conditional error scale |
|---|---:|---:|
| 0.96394722 − 0.60512410 versus 0.35882306 | +0.00000006 | 0.0000222 |
| 0.60512410 + 0.92332633 versus 1.52845053 | −0.00000010 | 0.0000164 |
| 0.97623397 − 0.79593670 versus F | −0.00001010 | 0.0000425 |

The first two relations share a peak. Eight combinations land within 0.00068 cycles/day of the strongest line at 1.52845, about one inverse baseline. None land that close to 2F. There are 1,600 pair sums, absolute differences and doubles among 40 peaks. In [10,000 local frequency shifts](density.csv) within ±0.05 cycles/day of 0.35882, 0.62% of probes had any pair within 0.00002 cycles/day. Around F that fraction was 4.46%. We chose these tests after examining the spectrum. The shifts describe local coincidence density and give no global false-alarm probability. Peak selection, close unresolved lines, time evolution and the TESS window complicate inference. The tiny formal detunings should not be interpreted as measured to eight decimals.

### Can one half predict the other?

We reoptimized the lines on each half, seeded from the full record. For the trial line only, we transferred the training frequency, sine and cosine together. Other amplitudes were refit on the receiving half at training frequencies. The [forecast table](forecast.csv) compares RMS in ppm on the same held-out samples. The shared line selection makes this a conditional prediction.

| Training half | Wave | Omit wave | Fit frequency or use F | Use pair difference |
|---|---|---:|---:|---:|
| Q0–9 | 0.35882 | 281.15 | 271.09 | 270.83 |
| Q10–17 | 0.35882 | 279.68 | 268.56 | 268.54 |
| Q0–9 | F | 274.38 | 270.96 | 272.20 |
| Q10–17 | F | 273.58 | 268.58 | 269.09 |

For 0.35882 the differences between the two predictive models are small. For F the transit period wins in both directions. The [phase combination](combinations.csv) for the first relation at fixed frequencies is −2.67 and −2.59 radians in Kepler, and −2.78 in TESS. The TESS amplitudes and phases were **refit**. Omitting one [sector](tess.csv) moves the 0.35882 amplitude across roughly 48–122 ppm. The [frozen Kepler extrapolation](../full/external.csv) failed. Phase similarity of the refitted terms supplies weak evidence at most.

### Alternative explanations

- **Symmetric modulation.** The mirror at 4F − 0.35882306 has only 1.04 ppm in corrected Kepler flux versus 112.23 ppm for the lower sideband. The half-frequency has 2.97 ppm. The [opposite product](siblings.csv) of the two proposed peaks, their sum near 1.56907, gives 2.86 ppm. Simple amplitude modulation predicts equal sidebands, and direct multiplication of two sinusoids produces equal sum and difference terms. Both symmetries fail here. Selective resonant coupling, independent modes and coincidences remain possible.
- **Window leakage.** [Wider primary masks with and without a secondary mask](leakage.csv) give 111.46–112.60 ppm. Projecting the 40 other fitted peaks alone through those same time windows onto the tested frequency yields 4.92–8.27 ppm. This tests a specified set of sinusoids. Evolving stellar and instrumental signals can leak differently.
- **Cadence aliases.** We scanned the shorter-cadence [TESS residuals](aliases.csv) within ±0.02 cycles/day of the first Kepler sampling aliases near 48.94 ± 0.35882. The highest amplitudes there would give under 0.3 ppm after a one-cadence Kepler boxcar attenuation. This check assumes unchanged amplitude and passband, neglects fine details of the Kepler readout, and cannot exclude transient high-frequency signals.
- **Background variability.** [Pixel maps](pixels.csv) use 57,447 quality-zero cadences in Q1–17, grouped by common channel. We fitted all 44 lines and the transit profile to each shared valid pixel with a fifth-degree time trend and quadratic pointing terms per quarter. Projecting each complex map onto its corrected-flux phase gives 104.9–113.8 ppm for 0.35882. Its cosine similarity to the transit map spans 0.9938–0.9986. Centroid separations are 0.018–0.079 pixel, versus at most 0.180 for F and 0.133 for 2F. The weaker 0.79594 line is poorly localized on channel 45. A distant variable is hard to reconcile with all four maps of the 0.35882 wave. Signed centroids with finite apertures give no calibrated exclusion radius and cannot separate unresolved sources.

## A circular transit and an independent stellar scale

[Geometry fits](geometry.csv) integrate quadratic limb darkening by annular quadrature over a noncentral transit and average over 1,765.5 or 120 seconds. We removed the fitted 44 lines using separate mission amplitudes, fitted one epoch correction and eliminated a local quadratic per event within ±0.19 d. Each event needs 3 Kepler or 25 TESS samples in the core within ±0.05 d and on each shoulder beyond ±0.08 d. These cuts explain the difference from the timing study. We adopted the cumulative KOI coefficients (0.3221, 0.2457) and illustrative TESS values (0.25, 0.28). Errors use a linearized delete-one-segment jackknife.

| Data | Events | Samples | a/R★ | Impact parameter | Radius ratio | Duration |
|---|---:|---:|---:|---:|---:|---:|
| Kepler | 218 | 3,584 | 8.292 ± 0.086 | 0.9061 ± 0.0021 | 0.05073 ± 0.00018 | 2.736 h |
| TESS | 39 | 10,635 | 8.07 ± 0.93 | 0.908 ± 0.024 | 0.05067 ± 0.00233 | 2.799 h |

The circular effective density 3π(a/R★)³/(GP²) is 0.351 g/cm³ and includes the companion mass. Kepler aperture flux, skipping oscillation removal, and changing the baseline or limb darkening each give a/R★ near 8.3. Ten percent third light shifts it to 8.50. The DR25 central values 2.054 M☉ and 4.037 R☉ with an 80 Jupiter-mass companion would imply a/R★ = 4.20. Refitting even a grazing transit at that value leaves 183 ppm RMS versus 93 ppm free. This tests the central values only. The DR25 radius has a large asymmetric uncertainty.

For a second scale we used Gaia DR3 source 2102974833192340224, parallax 1.110203 ± 0.010922 mas and RUWE 1.070. The [Gaia archive](https://gea.esac.esa.int/archive/) query is `SELECT * FROM gaiadr3.gaia_source WHERE source_id=2102974833192340224`. [TICv8](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=IV/38/tic&TIC=158555987) lists 2MASS J,H,Ks magnitudes 11.505 ± 0.021, 11.346 ± 0.017 and 11.303 ± 0.014. [Berger et al. 2020](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/AJ/159/280/table2&KIC=7515679) give 6995 K, 1.556 M☉, 1.911 R☉, Aᵥ = 0.155 and distance 843.6 pc. Direct inversion of the DR3 parallax gives 900.7 pc. The [NASA Archive host table](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-1517%20b) already records alternatives to the DR25 radius, including 1.950 R☉ from Morton et al. (2016), 1.883 R☉ from Berger et al. (2018) and 1.889 R☉ from TICv8.

We scaled a Castelli–Kurucz 7000 K solar-metallicity log g = 4 atmosphere by (R/d)² using SVO photon responses, CALSPEC Vega at zero magnitude and the Cardelli infrared law with Rᵥ = 3.1. The [three radii](radii.csv) are 2.032, 2.012 and 2.027 R☉. Their mean **2.024 R☉** has formal error 0.022 from magnitudes and common parallax alone. Varying temperature from 6750 to 7500 K moves the mean from 2.073 to 1.938. SVO flux zero points give 2.043 at 7000 K. The table also varies gravity, metallicity, extinction and a possible ±0.025 mas parallax shift. These are sensitivities, with no parallax correction imposed. Atmosphere errors, contamination and rotation remain. The radius ratio times 2.024 R☉ gives about one Jupiter radius, compatible with several classes of companions.

## A consistency test of the mass hypothesis

In the 48-frequency fit the orbital sine is +66.30 ppm and the second cosine is −83.14 ppm. [Conditional calculations](dynamics.csv) use a dark companion and a circular orbit. For mass ratio q, common dilution D and inclination i, the assumed semiamplitudes are

```text
A_beam = (1 − D) B K / c
A_tide = (1 − D) α q sin²(i) / (a/R★)³
```

The amplitude ratio cancels the direct dilution factor, though the transit interpretation and inferred mass still change with D. At B = 3.14 and M★ = 1.556 M☉, assigning all the sine to beaming requires K = 6.33 km/s, or 76.8 Jupiter masses. The same exercise at D = 0.1 gives 85.6. These are hypotheses for testing with radial velocities.

With zero dilution the measured a/R★ requires α = 1.018 and implies R★ = 1.871 R☉ under this hypothesis. The usual leading equilibrium tide approximation ([Faigler & Mazeh 2011](https://arxiv.org/abs/1106.2713)) 0.15(15+u)(1+y)/(3−u) gives 1.065 for u = 0.490, y = 0.150, predicting 86.9 ppm. With the plus sign printed in [Lillo-Box et al., preprint Eq. 3](https://arxiv.org/abs/1606.02398) it gives 62.5 ppm. We do not know which expression their implementation used. The coefficient choice matters. Fixing R★ instead to the 2.024 R☉ infrared estimate predicts 110 ppm with the usual coefficient. The density difference would require at least e ≈ 0.078 if attributed solely to the velocity at conjunction in the short-transit approximation. This scale comparison leaves eccentricity unconstrained. Eccentricity would also alter the phase model. Reflection, dynamic tides, stellar oscillations and blending can bias both harmonics.

## Reproduction

From the repository root, restore the Kepler files with [retrieve.py](../full/RUN.md) and the ten TESS files with [check.py](../independent/README.md). This reuses existing products. Nine [calibration inputs](calibration.csv) add no target light curves. Compare file hashes after downloading as services can change. Commands replace the local output tables.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
r=research/companion
k=.cache/full
t=.cache/independent
python "$r/modes.py" "$k" "$t"
python "$r/checks.py" "$k" "$t"
python "$r/aliases.py" "$k" "$t"
python "$r/forecast.py" "$k"
python "$r/geometry.py" "$k" "$t"
python "$r/physics.py" .cache/companion --fetch
python "$r/pixels.py" "$k"
python "$r/figure.py" "$k" "$t"
python "$r/verify.py"
```
