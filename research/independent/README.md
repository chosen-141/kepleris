# Kepler-1517 · A test with independent TESS data

> **Follow-up** The [joint Kepler, TESS and velocity analysis](../full/README.md) found relevant papers by searching the alternate name KOI-3728. The physical classification is disputed.

**TESS recovers the known transit. Its out-of-transit signal is inconclusive.** We measured a positive sine coefficient of **51 ± 28 parts per million (ppm)** at the Kepler orbital frequency. The TESS result is compatible with a +65 ppm modulation and with zero. A stable physical modulation, the source of any such modulation and the companion mass remain unresolved.

![TESS transit and sector-by-sector signed sine coefficients](comparison.svg)

The [left panel](fold.csv) averages ten-minute bins across sectors. Its bars show standard errors across the sector means. Each dot on the right is a separate sector estimate. The dashed line is the equal-sector average and the shading is its two-sided 95% Student interval (−11 to +114 ppm, 9 degrees of freedom). The numbered sectors are categorical, with gaps in calendar time.

## Target and independent observations

KIC 7515679 = KOI 3728.01 = TIC 158555987 = Gaia DR3 2102974833192340224. A MAST TIC cone search at RA 287.80722°, Dec +43.18878°, radius 0.01°, returned the matching KIC, Gaia identifier and coordinates 287.807207°, +43.188798°. The TIC reports T magnitude 11.8995, radius 1.889 ± 0.091 solar radii, mass 1.53 ± 0.26 solar masses and effective temperature 6964 ± 138 K. This radius differs substantially from the historical 4.037-solar-radius value discussed in the [Kepler study](../../candidates/KIC7515679.md). We did not infer a physical companion radius or mass.

All ten sectors returned by TESSCut had two-minute SPOC products available through MAST. The selected [light curves](inputs.csv) span Sectors 14, 40, 41, 53, 54, 55, 74, 75, 80 and 81 with 175,503 quality-zero samples finite in both flux series and time. The measurements are independent of the Kepler photometry. The period, phase origin and template duration were chosen from Kepler.

## What TESS measures

| Fixed test | Equal-sector mean ± standard error |
|---|---:|
| Transit depth, 39 covered events | 2,201 ± 76 ppm |
| Half-cycle depth, 45 covered windows | −120 ± 114 ppm |
| Sine, orbital frequency | +51 ± 28 ppm |
| Cosine, orbital frequency | +17 ± 18 ppm |
| Sine, twice orbital frequency | −6 ± 29 ppm |
| Cosine, twice orbital frequency | −30 ± 17 ppm |

The strongest matched depth in an exploratory ±60-minute scan occurred one minute after the prediction. This is a grid result, not timing precision. The [SPOC S14–86 validation file](spoc.json) independently lists a 5.54606604-day threshold crossing with 45 transits, fitted depth 2,026 ppm and duration 2.846 h. Our stricter local coverage cuts and fixed template differ from SPOC’s. Both use the same TESS photons. Positive depth indicates dimming. The half-cycle test cannot exclude a displaced secondary eclipse.

**Robustness.** Eight of ten [sector coefficients](fits.csv) are positive. Omitting any one sector gives means between +31 and +68 ppm. Mean corrected-flux coefficients with 0, 4, 8 and 12 nuisance frequencies are +49, +48, +51 and +51 ppm. With eight modes and a linear time trend the result is +52 ppm. The uncorrected simple-aperture series yields +109 ± 60 ppm and has substantially more dispersion. An exploratory split shows +101 ± 28 ppm through Sector 55 and −23 ± 27 ppm in the four later sectors. This limits any claim of coherence. The split was inspected after fitting and does not establish a change.

Under independent, symmetric sector errors, flipping all possible sector signs gives 90 of 1,024 assignments with at least the observed absolute mean. A [20,000-draw sector bootstrap](summary.json) gives a narrower 95% percentile interval of +2 to +104 ppm. Ten sectors provide little information on tails. We give the more conservative Student interval and report the disagreement. Correlated errors in adjacent sectors, detrending, selection of stellar modes and ephemeris uncertainty can affect all these tests. No study-wide false-alarm probability is inferred.

**Odd and even cycles.** All 39 fitted depths are positive. The [exploratory parity check](parity.json) gives a mean depth of 2,465 ± 150 ppm for 18 even cycles and 1,967 ± 129 ppm for 21 odd cycles, counting from the stated epoch. In nine sectors covering both parities, the average of the within-sector differences is +629 ± 283 ppm. Flipping sector differences gives 22 of 512 assignments at least as extreme in absolute value. The two largest differences occur in Sectors 53 and 75. Omitting these after inspection reduces the mean difference to 234 ppm, illustrating its sensitivity. The check followed several other tests, with few transits per sector. It merits a predeclared comparison in independent data before inferring alternating depths.

## Pixel check

The [three target pixel files](pixel_inputs.csv) sample cameras 2, 3 and 4. For 13 well-covered primary events we fitted a local line per optimal-aperture pixel outside ±0.081 d, with and without the two pointing corrections, then projected the flux deficits onto the transit template. We averaged the signed pixel deficits across events in each sector. The [centroid measurements](pixels.csv) use the nominal stamp WCS and TIC positions.

| Sector | Events | Distance to target | Distance to TIC 158555992 | Distance to TIC 158555991 |
|---|---:|---:|---:|---:|
| 40 | 5 | 0.146 px | 0.661 px | 0.983 px |
| 54 | 4 | 0.047 px | 0.527 px | 0.834 px |
| 75 | 4 | 0.088 px | 0.617 px | 0.963 px |

With pointing corrections the difference images favor the target over these two nearby stars. The same ordering holds without corrections. The comparison stars have T magnitudes 16.48 and 15.90 and lie within one nominal TESS pixel of the target. Aperture truncation biases the centroid toward the aperture, especially for a contaminant. The test omits a pixel-response fit, detailed proper-motion propagation and unresolved companions. It localizes the transit approximately and says little about the much smaller sine term. High-resolution imaging, Kepler difference-image modelling and radial velocities phased on the transit ephemeris would be more discriminating.

## Method and reproduction

We fixed P = 5.546083089 d. Kepler time BKJD 133.50348 converts to BTJD −2033.49652 by adding 2,454,833 and subtracting 2,457,000. The coefficient convention is positive sine for positive flux at phase 0.25. In each sector we normalized by its median and fitted a quadratic in time plus sine and cosine at the first three harmonics. We excluded points beyond 30,000 ppm from the median and ±0.10 d around predicted transits and half-cycle windows from the fit.

We selected [stellar frequencies](modes.csv) sequentially by Lomb–Scargle on 20-minute residual bins having at least five observations. The grid spans 0.43–4 cycles/day with ten samples per peak. Frequencies within 0.03 cycles/day of the third orbital harmonic or an already selected mode are excluded. The first two orbital harmonics lie below this grid. We refit the full, simultaneous design at native cadence. The reference result uses eight modes. Each [local event fit](events.csv) uses a ±0.22 d window, a linear baseline outside ±0.081 d and a unit trapezoid of duration 2.56 h with 20% ingress and egress each. Both baseline sides and the central ±0.05 d each require at least 25 clean samples.

From the installed repository root, the following commands use public [MAST](https://mast.stsci.edu/) products, checking SHA-256 hashes and reusing the cache.

```bash
OPENBLAS_NUM_THREADS=1 python research/independent/check.py
OPENBLAS_NUM_THREADS=1 python research/independent/pixels.py
python research/independent/parity.py
OPENBLAS_NUM_THREADS=1 python -m pytest -q research/independent/test_independent.py
```

The two acquisition scripts accept `--cache PATH`. The light-curve test regenerates the figure. The pixel command also reads the archived SPOC data-validation header. The small synthetic test checks units and signs and does not count as a discovery experiment. An exact-identifier arXiv metadata search for Kepler-1517 or 7515679 gave no result. That search is incomplete and provides no evidence of novelty.
