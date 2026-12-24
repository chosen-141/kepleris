# Kepler-92 and the 21.40466-day dip

**This remains an unconfirmed feature of the Kepler data.** Independent TESS observations recover the two strongest known transits, but have little sensitivity at the depth of the proposed signal. A second period gives a competitive fold on mostly different Kepler windows. In published radial velocities the result changes substantially with the treatment of stellar activity.

The star is KIC 6196457, KOI-285, TIC 121943724. The [original survey](../full/SURVEY.md) identified the dip after searching millions of periods. The [fixed TESS protocol](PROTOCOL.md) uses 21.40465589 days, epoch 138.2738059 BKJD, duration 3.9232608 hours and reference depth 27.57372468 parts per million (ppm). BKJD is BJD minus 2454833. Add 2167 to TESS BTJD to express it in BKJD. Follow-up analyses that use Kepler again, vary the timing or model velocities are exploratory.

## Independent photometry

We used nine two-minute TESS SPOC products from sectors 40, 41, 54, 55, 74, 75, 80, 81 and 82. Two additional reductions of the same sector 14 exposures (TESS-SPOC and QLP) had no eligible trial window. We also analysed 11 Kepler short-cadence files alongside the original 18 long-cadence files. [Product URLs and hashes](inputs.csv), [sampling and noise](coverage.csv), [individual events](events.csv) and [aggregate estimates](fixed.csv) accompany the analysis.

| Signal | Kepler long (ppm) | Kepler short (ppm) | TESS two-minute (ppm) | Positive TESS events | Matched shifts as deep |
|---|---:|---:|---:|---:|---:|
| Known b | 354 ± 5 | 362 ± 10 | 352 ± 88 | 9/9 | 0/1,121 |
| Known c | 170 ± 8 | 179 ± 13 | 288 ± 29 | 8/8 | 0/10,863 |
| Known d | 114 ± 8 | 146 ± 19 | 204 ± 111 | 3/5 | 29/8,164 |
| 21.40466 days | 27.9 ± 5.2 | 19.3 ± 10.4 | 43.8 ± 85.2 | 7/11 | 1,877/7,204 |

The primary depth is the difference between a line fitted on both shoulders and the mean core flux. Each event has equal weight. Uncertainties here are standard errors across events. Positive depths indicate dimming. We use quality-zero corrected flux with no additional smoothing. Uncorrected SAP gives 23.8, 9.6 and 86.6 ppm for the last row. The large SAP changes for some TESS controls, especially c, caution against interpreting precise amplitudes. Eleven trial cycles are common to both Kepler cadences, with a depth correlation of 0.68. The short exposures share photons and instrumental noise with the long exposures.

![Folded trial and positive-control profiles in Kepler and TESS](profiles.svg)

[Each point](profiles.csv) averages the available event means in a quarter-duration bin. Error bars are standard errors across events. Shading marks the fixed core, and vertical scales differ between panels. The weak Kepler dip extends into the preceding bin. There is no comparably clear TESS profile for the trial.

For each TESS signal we drew 40,000 uniform phase shifts, keeping those away from the test and matching the count of eligible windows. These reuse a finite time series with gaps, and adjacent shifts are strongly correlated. The trial's one-sided descriptive rank is 0.261. The marginal evidence for d depends on the statistic. Its large mean relative to phase shifts coexists with mixed signs and a large event-to-event error.

### How much could TESS have recovered?

A nominal 99th-percentile threshold of 182.9 ppm comes from alternating matched phase draws for the trial. By linearity a box confined exactly to each interior leaves the shoulders unchanged and adds its full depth. The [box sensitivity calculation](power.csv) crosses this threshold in 124/3,602 cases at 27.57 ppm.

We also [injected trapezoids](injection.csv) into the actual normalized cadences at 1,024 additional matched offsets. Each has 10% ingress and egress, with seven samples per exposure. We refitted all 11 local lines at each offset. The blank control exceeded threshold 9 times. With exactly centered signals, **25/1,024** passed, with a mean measured increment of 24.8 ppm. Allowing timing drift from the Kepler resampling below yielded **9/1,024**. Dips drifting into the baseline shoulders can even bias the estimated depth downwards. These are conditional sensitivity tests on the same TESS exposures, without a pipeline transfer model. A weak result here cannot exclude a real signal.

## Timing and competing explanations

- **Known planets.** We retrieved [174 transit timing entries](known_timing.csv) for b, c and d from [Holczer et al. 2016](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/225/9/table3). We retained 86, 32 and 19 entries with positive errors, no overlap, no outlier flag and no starred time. Their maximum absolute deviations from the adopted linear predictions are 18.9, 28.3 and 61.5 minutes. Masking both observed and predicted centers by 1.05 full durations leaves 27.91 ± 5.17 ppm across 43 windows. Even two full durations give 27.90 ± 5.18 ppm. Direct leakage of known transits appears unlikely. The table also gives exploratory sinusoid fits at the 474.39-day b–c beat with a separate linear ephemeris per planet. [Xie 2014](https://arxiv.org/abs/1309.2329) discusses KOI-285 in the context of timing confirmation. Those variations do not establish an additional body.
- **Extrapolation.** We [resampled quarters](timing.json) 4,000 times with replacement. We retained 36 events in 15 quarters with four or more usable samples per shoulder at 0.40–0.65 days from the frozen times. A long-cadence integrated box has fixed duration. We maximized its positive matched depth score over a 91 × 81 local grid of period and time offset at cycle 32. The best period and epoch are 21.40395589 days and 138.2692059 BKJD. Central 95% resampling bounds are 21.40156–21.40606 days, with three grid-edge draws. At TESS cycles 207 and 261 the corresponding time offsets span −14.5 to +5.4 and −18.5 to +7.2 hours. Just 13.9% and 8.9% fall within half a duration of the frozen centers. These are conditional diagnostics given peak selection, duration and event coverage. They exclude other modes and do not provide calibrated orbital confidence intervals.
- **Aliases.** [Alternate masks and cycles](aliases.csv) give 32.1 ± 9.0 and 24.9 ± 6.2 ppm for even and odd epochs. The half-period offset gives −1.8 ± 6.0 ppm. Folding at one third the period gives 17.4 ± 3.5 ppm, including 11.8 ± 4.5 ppm in the 81 extra windows. This weaker structure matters when interpreting the apparent periodicity.
- **Nearby periods.** We tried [205,056 fixed-duration folds](placebos.json) from 19 to 23 days on the same Kepler data. Of 195,434 with at least 35 usable events, two match or beat the trial mean depth times the square root of event count. No inverted fold reaches that threshold. One fold samples the selected peak at 21.405 days. The other, at **21.615 days**, gives 32.6 ± 7.1 ppm and still gives 31.3 ± 7.6 ppm in 33 windows separated from the original centers by more than three durations. Its [TESS value](alternate.csv) is −57 ± 104 ppm. This is a real ambiguity in these data. Counting these correlated grid cells cannot measure a survey-wide false alarm rate.
- **Slow variability.** A [Lomb–Scargle scan](variability.csv) of 41,283 corrected Kepler cadences with quarter trends, known transits and trial windows removed peaks at 16.31 days over 2–50 days. The two halves peak at 16.52 and 16.36 days. At 21.40466 days the fitted semi-amplitude is just 1.54 ppm. The second and third harmonics show more power. This disfavors a simple coherent stellar sinusoid at the trial period but leaves evolving variability and short correlated excursions unresolved.
- **Instrument and location.** [Centroids, motion corrections and sky background](auxiliary.csv) show no strong consistent excursion. Position units are millionths of a pixel, sky background is electrons per second. Detector axes change with roll, so inspect the quarter-modulo-four rows. Only [one quarter of pixels](pixels.csv) could be retrieved despite retries. In Q2 the three accepted trial windows average 27 ppm in the full aperture. [Separate extractions](aperture.csv) using the brightest pixels carrying at least half the median aperture flux and the remaining rim give +198 ± 133 and −198 ± 159 ppm. Even b differs considerably between subapertures. These results cannot localize the weak signal or rule out contamination.

### A specific background-source check

A [Gaia DR3 cone search](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3&-c=289.086060%20%2B41.562958&-c.rs=10) includes the host (2102224661326132864) and source 2102224661321716864. Their catalogue positions at epoch 2016 differ by 10.08 arcseconds. Their G magnitudes of 11.74 and 20.56 imply a faint-source flux fraction of about 296 ppm with full collection in that band. An eclipse removing about 9% of that source's light could mimic the trial depth under these assumptions.

We [rotated each Kepler centroid](location.csv) into east and north using the quarter's aperture WCS. We then measured the out-of-event minus in-event photocenter component toward that faint source. The 43 windows average +39 ± 65 microarcseconds before pointing correction and +36 ± 20 after subtracting POS_CORR. An ideal two-source centroid would move by about +278 microarcseconds for the proposed dip on the faint source. The observed shift disfavors that simple blend. Kepler apertures may clip the contaminant's image, the passbands differ and the control signals show residual systematics. Without a calibrated pixel response this comparison cannot exclude a background eclipse.

## Independent Keck velocities

[Weiss et al. 2024, KGPS tables 2, 4 and 5](https://doi.org/10.26093/cds/vizier.22700008) list 23 HIRES radial velocities spanning 3,599 days for K00285, expected jitter 3.2469 m/s and the three known planets. We subtracted 4833 days from the tabulated times. Fits include a constant and simultaneous signed coefficients for negative sines at the transit ephemerides of b, c, d and the trial. The adopted circular model neglects eccentricity, interactions and correlated stellar noise.

| Extra white noise fitted separately in each model | Trial coefficient (m/s) | ΔBIC with trial minus without |
|---|---:|---:|
| Constant plus orbital terms | +2.50 ± 1.86 | +0.90 |
| Also fitting linear Ca II H & K activity index | +5.06 ± 1.68 | −6.81 |

[Profiled jitter fits](profiled.csv) and [fixed jitter and trend checks](velocities.csv) give formal coefficient errors conditional on the noise model, enlarged when reduced chi-square exceeds unity. The activity term was explored after selection. Dropping the minimum activity measurement gives +4.79 ± 1.78 m/s with that term. The large change between model families matters more than a favorable single fit.

For a [scale check](scale.json) using [Mathur et al. 2017](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/229/30) values of 1.142 solar masses and 1.670 solar radii, a uniform, undiluted disc gives a radius of 0.96 Earth radii. A circular central crossing lasts about 8.1 hours and the trial duration implies an impact parameter near 0.88. Each Earth mass would induce roughly 0.21 m/s for an edge-on circular orbit. Interpreting the two velocity coefficients literally would imply roughly 12 or 24 Earth masses, implausibly high for that radius. These illustrative scales neglect limb darkening, dilution and stellar uncertainty. The velocities do not support a consistent planetary interpretation.

## Catalogue context and reproducibility

The [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-92) planetary systems table and DR25 threshold crossings for 6196457 give periods near 13.749, 26.723 and 49.357 days. The TOI table and [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=121943724) returned no matching TESS candidate for this TIC. A 10 arcsecond VizieR check of VSX and Gaia DR3 variability classification and eclipsing binary catalogues returned no counterpart. Catalogue incompleteness and a limited arXiv search by system aliases preclude a novelty claim.

Run from the repository root with its Python dependencies installed. The full cache is optional and lets the scripts reuse the original long-cadence FITS. Downloads come from the [MAST archive](https://archive.stsci.edu/) and VizieR. The photometric manifests pin SHA-256 checksums. VizieR lookups specify catalogue and source identifiers in the scripts. Results are written beside the scripts.

```bash
export OPENBLAS_NUM_THREADS=1
for run in fixed timing controls pixels location velocities sensitivity placebos alternate scale
do
    python "research/kepler92/$run.py" --cache .cache/kepler92 --full .cache/full || exit 1
done
python research/kepler92/checks.py
```

The final four offline checks can also be run with `python research/kepler92/checks.py`. The strongest next discriminator would be high-precision photometry spanning both competing periods and their timing uncertainties. The TESS sensitivity estimates show why a narrow predicted window could miss a true event.
