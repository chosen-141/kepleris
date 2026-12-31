# A second clock in Gaia photometry and a misleading period match

[Gaia measurements and predictions](gaia_prediction.csv) · [Fits](gaia_fit.csv) · [Timing-window deletion](disjoint.csv) · [Colour contrast](color.csv) · [Other field](reversal_detail.csv)

**OGLE-GD-ECL-001749 shows the same second waveform in a third survey.** The weaker part is more pronounced in blue than red. This is a check on a previously selected signal. It does not establish either discovery priority or a four-star system. **OGLE-GD-ECL-005881 has a conflicting Gaia catalogue period.** Two visits carry much of its apparent eclipse signal. We do not recover those additional eclipses in OGLE-III or TESS.

## GD-001749

At RA 160.95058°, Dec −63.026167°, the closest Gaia DR3 source is 5241466285787840000, 0.14″ from the OGLE position. Its Gaia eclipsing-binary solution gives 0.8443048 days, close to OGLE's 0.8442915 days. The Gaia catalogue reduced chi-square is 225.6. Gaia reports RUWE 5.95 and a zero percent multiple-peak fraction for its image fits. Poor astrometry and a poor single-period fit alone cannot identify the cause. See [Gaia matches](gaia.csv) and [the earlier survey](../../NEXT.md).

We transferred the OGLE waveform to Gaia's G, blue BP and red RP measurements. We used the earlier OGLE frequencies of 1.184425 and 2.126412341 cycles/day and also the latter frequency divided by two. The additional waveform therefore repeats every 0.940551 days. We represented the main variation by eight harmonics and interpolated its OGLE-III and IV coefficients. From a simultaneous four-harmonic fit of the additional variation, we averaged the first two harmonic coefficient pairs between eras. [Coefficients](ogle_shape.csv) are cosine terms then sine terms for each family, with a constant first and reference day 8000. We allowed only one overall scale and offset for the main comparison.

| Gaia band | Accepted | RMS with primary only | RMS with all terms | All terms after deleting overlapping OGLE dates |
|---|---:|---:|---:|---:|
| G | 48 | 0.01490 | 0.00512 | 0.00506 |
| BP | 50 | 0.01695 | 0.00767 | 0.00752 |
| RP | 50 | 0.01493 | 0.00467 | 0.00447 |

All comparison errors are in relative flux and use leave-one-four-day-block-out calibration. Gaia and OGLE observations are independent exposures. Some are close in date. [Deleting 70 OGLE-IV points](disjoint.csv) leaves 1,922 III and 311 IV readings bracketing Gaia. We refitted the additional frequency over 2.12635–2.12647 cycles/day, obtaining 2.1264037, and repeated the test. These are retrospective interpolations. The primary clock and candidate selection were already known. The three bands share visits.

**Colour dependence.** [Paired block resampling](color.csv) of 50 BP/RP visits in 30 four-day blocks gives a projected 0.94055-day fractional semi-amplitude of **0.800% in BP versus 0.336% in RP**. The blue-minus-red difference is 0.464 percentage points, with central 95% resampling range 0.245–0.672 points from 12,000 resamples. The table reports scale factors relative to the OGLE coefficient vector of length 0.00230045. Allowing primary-harmonic adjustments gives a similar contrast. [Free-phase fits](freephase.csv) give BP semi-amplitudes of 0.83–0.91% versus RP 0.35–0.41% using zero, two or four additional primary harmonics. The stronger component has a less secure colour difference. This exploratory contrast is sensitive to passband response, blending, phase stability, calibration and model assumptions. Colour differences can arise through unequal surface temperatures, spots, or multiple light sources.

**Targeted controls.** [Residuals](residual.csv) show losses, so positive points mean dimming. The primary template and constant are projected out from both data and predicted secondary signal. The weak-only residual subtracts the fitted strong component too. Measurement errors exclude model uncertainty. [Phase checks](phase.csv) optimize the strong component after allowing small adjustments at two primary harmonics. [Controls](controls.csv) remove the other residual tone and the primary. In G, zero of 50,000 sign flips of four-day residual groups reached the observed strong signed correlation, and one reached the weak correlation. Among 25,000 other frequencies sampled from 0.3–5 cycles/day with arbitrary phase, zero and two respectively matched their fitted correlations. The RP weak component has 141/25,000 such matches. These are conditional ranks. They do not calibrate sky-wide selection, frequency searches or correlated survey errors.

The changing light is associated with the Gaia measurement window. Unresolved variability, ellipsoidal modulation, rotation and pulsation remain viable. Obtain spatially resolved, simultaneous multi-band photometry and spectra across both periods. Search for separately moving line systems before interpreting a bound architecture.

## GD-005881

At RA 164.63467°, Dec −60.730389°, Gaia DR3 5338024091285607168 is 0.15″ from the OGLE position. Its Gaia EB period is 0.49718690 days versus OGLE's 1.8191424. A neighbouring source is 0.90″ away from the OGLE position and a second variable, 5338024091285604480, is 4.16″ away. The nearest source has multiple peaks in 20% of Gaia image fits. Blends are a serious concern.

We evaluated a two-Gaussian interpretation of the [Gaia solution](gaia_sources.csv), with a half-period cosine, and the [earlier OGLE geometric models](../next/reversal_models.csv). The Gaia solution was trained on these same G observations. The two deepest G losses occur near days 7125.92568 and 7744.40188. Their difference is 339.982 OGLE cycles or 1243.951 Gaia cycles. In [40 clean G measurements](reversal_check.csv), the Gaia template correlates at 0.911 and the full OGLE geometry at 0.769. [Removing these two visits](alias.csv) changes the respective correlations to 0.443 and 0.513. Both rely on very few eclipses. Blue-band scatter is severe and the neighbour has low G correlation with either template.

[Transporting the Gaia primary](transfer.csv) to independent photometry after removing 12 harmonics of the OGLE period gives an OGLE-III fractional depth of −0.00050 ± 0.00281 across 1,672 points. No default TESS sector has a positive depth above one two-day clustered error. Sector 90 has a negative excursion. The Gaia eclipse phase may drift when extrapolated. We scanned 200 trial phase offsets too. These checks argue against a stable, comparably deep additional eclipse with that ephemeris. The disagreement could reflect sparse sampling, an alias, colour dependence or a blend. It does not contradict the observed TESS shift of the 1.819-day system.

## Data and replay

Public sources are [ESA Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3), [Gaia EB catalogue](https://gea.esac.esa.int/archive/), [OGLE](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/) and NASA TESS via MAST. Credits include ESA/Gaia/DPAC. [Epoch URLs](epoch_sources.csv), [cone queries](cone_sources.csv), [table queries](gaia_sources.csv) and [failed exploratory requests](datalink_sources.csv) preserve request outcomes. Earlier invalid structure parameters failed. Standard data-model CSV requests with extended timeouts succeeded. We used only one copy of each observation. Three Gaia files have 52, 50 and 51 transit rows. Band-specific rejection flags, photometric rejection and invalid or nonpositive flux or error removed measurements. We retained 420 band measurements, counting simultaneous bands separately. Time is JD minus 2450000. Gaia barycentric TCB times use a constant approximate 88-second conversion to compare with heliocentric UTC. Residual timing differences of seconds are small compared with the eclipse widths. Flux loss is one minus flux divided by its band median. The Gaia fits are unweighted and use local grouped error estimates.

Run `python verify.py` with NumPy and pandas in this directory for offline checks. For full replay first populate the [Galactic and validation caches](../next/README.md) in a separate checkout. Keep the same V, A and OG variables and project dependencies. Then run the following in research/sourcecheck.

```sh
export W=/tmp/kepleris-sourcecheck
export NUMBA_CACHE_DIR="$W/numba"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python replay.py
for stage in data period_test analysis controls color shapecheck reversal alias verify
do
    python "$stage.py" || exit 1
done
```

The replay checks eight raw Gaia products against their stored hashes. Changed archive responses require review. The previous catalogue and selected frequencies are inputs to these tests. The project owner requested the research. AI performed this analysis and prepared the files.
