# A period discrepancy and a phase-stable frequency sum in KIC 5395645

**KIC 5395645 is a known variable worth re-examining.** The strongest signal across 17 Kepler quarters is at **1.86140 days**. The AAVSO International Variable Star Index (VSX) lists ROT and 1.992 days. A second oscillation lies extraordinarily close to three days. A third, weaker component follows their frequency sum and has a repeatable phase relationship across all 13 long quarters withheld from the pilot analysis. This is evidence for persistent structure in existing photometry. The true rotation period, stellar mechanism and originality of this measurement remain open.

![Independent Kepler quarterly tests and nearby comparison stars](validation.svg)

A. Bars show incremental improvement when predicting the second half of a quarter after accounting for other frequencies. Blank quarters Q2 and Q11 trained the model. Q1 and Q17 were too short for this test. B. An oscillation near three days is much stronger in KIC 5395645 than in four similarly bright stars recorded on the same detector channel.

## Source and measurements

KIC 5395645, TIC 172372975, Gaia DR3 2075041160489018240 and 2MASS J19581634+4032378 refer to the same target in the archive crosswalks. Its Kepler coordinates are 299.56812°, +40.543839°. The [MAST TIC](https://mast.stsci.edu/) position query returned the KIC identifier and T magnitude 14.5659. A TESS observation query by TIC target name returned no records. The independent position query timed out. We did not use TESS photometry for this object.

The [full-baseline spectrum](spectrum.csv) covers BKJD 131.512–1591.001 (BJD minus 2454833), with 60,019 retained long-cadence samples. Remove each quarter's cubic trend and search 0.15–3 cycles/day with Lomb–Scargle. Refine the global maximum and the strongest local peak within ±0.002 cycles/day of each pilot frequency. The VSX comparison evaluates the exact listed period.

| Component | Frequency per day | Period (days) | PDCSAP power | SAP power |
|---|---:|---:|---:|---:|
| A, strongest peak | 0.5372303 | 1.861399 | 0.39922 | 0.39566 |
| B | 0.3333397 | 2.999943 | 0.18483 | 0.18407 |
| C | 0.6002044 | 1.666099 | 0.07406 | 0.07334 |
| Near A + B | 0.8705711 | 1.148671 | 0.04219 | 0.04201 |
| VSX reference | 0.5020080 | 1.992000 | 0.000019 | 0.000024 |

The independently refined peak near A + B differs from A plus B by about 0.0000011 cycles/day. The inverse observation span is 0.000685 cycles/day. The displayed digits identify numerical fits. They do not establish that the modes are exactly commensurate. A varying spot signal or an earlier analysis window might explain the catalogue discrepancy. The historical period may describe a different component.

## Predicting later data

The [pilot](../bright.md) used quarters 2 and 11 (2 and 12 for KIC 9848000). We fixed three approximate frequencies from pilot spectra for each target, including a representative secondary peak for spectra that changed. For KIC 5395645 we used 0.53741, 0.33346 and 0.60130 cycles/day. The full-baseline refinements above did not enter this test. The original CDPP screening includes data from all quarters, so these holdouts assess prediction within selected objects.

For each flux stream we fit a cubic and sine/cosine pairs at A, B, C, 2A, 2B and A+B. For a complex coefficient z, its real part multiplies cosine and its negative imaginary part multiplies sine. The pilot estimates a complex factor g by least squares in z(A+B) ≈ g z(A) z(B). Each other quarter at least 60 days long is split at its time midpoint. The first half provides the A and B coefficients. Their product times g predicts the sum term in the second half. We project out the nuisance frequencies and trend in that second half from both the data and prediction. Gain equals one minus the residual sum of squares with the prediction divided by the residual sum without it. The denominator is the remaining variance after nuisance fitting. Gains refer only to that residual.

| KIC | Positive gains | Median PDCSAP gain | Mean gain | Mean fixed pilot tone | Mean first-half sum carried forward |
|---|---:|---:|---:|---:|---:|
| 5395645 | 13/13 | 11.85% | 11.88% | 5.45% | 12.62% |
| 5545866 | 5/10 | 1.01% | −1.96% | 1.06% | −12.35% |
| 5567130 | 6/13 | −0.11% | −0.76% | −3.29% | 1.41% |
| 9848000 | 9/10 | 3.24% | 2.84% | −9.38% | 1.43% |

KIC 5395645 also improves in 13/13 SAP quarters, median 12.05%. SAP and PDCSAP share the same detector samples. The product prediction beats a constant pilot sum coefficient in 12/13 comparisons. Directly carrying forward the first-half sum coefficient performs better in 10/13. **This simpler explanation limits the claim.** Repeated phase agreement can arise from stable frequencies without demonstrable nonlinear energy exchange. KIC 9848000 merits a separate check because the product beats direct persistence in 8/10 quarters, although gains are small and centroid variability was already flagged.

In the [quarter table](quarters.csv), closure is the full-quarter phase of the sum minus the two parent phases, in radians. The magnitude of the mean unit phasor is 0.996 for KIC 5395645. The [summary](summary.csv) compares mean cosine relative to the pilot phase to 50,000 simulations of independent uniform phases and includes a four-target Bonferroni multiplier. This narrow null omits persistent coherent tones, quarter correlation and the initial search. Those numbers are unsuitable as discovery probabilities or global false-alarm rates. As a sensitivity check we circularly displaced predicted coefficients by every nonzero whole-quarter index lag. For KIC 5395645 the best displaced mean gain was 8.95%, below the actual 11.88%. There are only 12 nonzero lags. See the [benchmark](benchmark.csv).

## Could it be the spacecraft or a neighbor?

- **Three-day cycle.** Kepler reaction-wheel desaturations can recur on similar timescales. We excluded ±0.30 d around each cadence with quality bit 32, leaving 48,556 samples. Median B semiamplitude changes from 1.177% to 1.146%. Four [comparison stars](controls.csv) were nearest among DR25 stars within 0.5 Kepler magnitudes, duty cycle above 0.8 and baseline above 1,400 d. They lie about 123–156″ away. All 68 control quarters were on the same channels as the target in the corresponding quarters. Before masking, the greatest B semiamplitude among all controls was 0.00614%, compared with a target minimum of 0.907%. This weakens a common detector explanation. It does not eliminate an artifact specific to this source.
- **Pixel localization.** We fitted the same basis per pixel in Q3, Q6, Q8, Q12 and Q17, sampling all four detector orientations. We projected each pixel's complex amplitude onto the phase of the aperture sum, clipped negative weights and calculated a weighted center across available pixels. [Centers](pixels.csv) for A+B lie within 0.028 pixels of A in all five quarters. A is 0.106–0.387 pixels from the target's WCS position. These are approximate centers, sensitive to stamp edges and the point spread function. A [20″ Gaia DR3 cone](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/gaiadr3&-c=299.56812%20%2B40.543839&-c.rs=20&-out=Source,RA_ICRS,DE_ICRS,Gmag,pmRA,pmDE) gives a G=14.95 match at 0.16″ and the nearest other entry at 5.43″, G=20.98. Unresolved blends remain possible.

## Catalogue audit and next test

[VSX via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=299.56812%20%2B40.543839&-c.rs=8&-out.max=10) returned the following entries in 8″ cones around each DR25 position. The export reported version 2026-10-18. Gaia DR3 variability labels came from [ESA TAP](https://gea.esac.esa.int/archive/) table gaiadr3.vari_classifier_result using source IDs in the [crosswalk](../../candidates/gaia.csv). These labels may be wrong.

| KIC | VSX OID | VSX class | Listed period (d) | Gaia label |
|---|---:|---|---:|---|
| 5395645 | 544347 | ROT | 1.992 | No row |
| 5545866 | 613060 | VAR | 1.995 | DSCT/GDOR/SXPHE |
| 5567130 | 544450 | ROT | 1.726 | RS |
| 9848000 | 613017 | VAR | 1.699 | DSCT/GDOR/SXPHE |

[Murphy et al. 2019](https://doi.org/10.26093/cds/vizier.74852380) tabulate 6558 ± 209 K and 2.44 ± 0.24 solar radii for KIC 5395645. The Kepler crosswalk gives 0.969 solar radii. We did not use either to infer physical sizes. No match was returned for these four KIC identifiers in [Li et al. 2020](https://doi.org/10.26093/cds/vizier.74913586). The absence of a match in a selected sample is weak evidence. Direct VSX detail and API requests returned HTTP 403, SIMBAD failed or timed out, OpenAlex was rate-limited and the arXiv metadata search for 5395645 was empty. No exhaustive novelty review was possible.

Next, compare Kepler season-dependent frequencies to ground-based or TESS full-frame photometry using the TIC coordinates. Fit the source and Gaia neighbors jointly with the Kepler pixel response function. Test the 1.992-day catalogue value over short observing windows and a range of spot lifetimes. A spectroscopic rotation constraint would help distinguish rotation and pulsation. No outreach was performed.

## Reproduction and counts

Run from the repository root after installing dependencies. Use the [pilot cache](../catalog.md) for existing files or omit the existing-cache option to fetch all products. After filling the cache, omit `--fetch` for offline execution. Retrieval uses the [MAST public Kepler archive](https://stpubdata.s3.amazonaws.com/kepler/public/manifest.txt.gz). The tables contain input SHA-256 digests. Only quality-zero samples finite in time, SAP, PDCSAP, background and both flux-weighted centroid columns entered the light-curve fits.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
src=research/oscillations
cache="$HOME/.cache/kepleris/oscillations"
pilot="$HOME/.cache/kepleris/catalog"
python "$src/evaluate.py" --cache "$cache" --existing "$pilot" --fetch
python "$src/checks.py" --cache "$cache" --existing "$pilot" --fetch
python "$src/localize.py" --cache "$cache" --existing "$pilot" --fetch
python "$src/figure.py"
python "$src/verify.py"
```

There are 62 target quarter curves, of which eight were already used in the pilot, 46 are long test quarters and eight short exploratory quarters. Six queried slots returned HTTP 404 and are omitted (5545866 Q6/10/14 and 9848000 Q7/11/15). Add 68 comparison curves on four previously screened stars. The target rows in controls.csv duplicate KIC 5395645 in quarters.csv. The net addition is **122 quarter curves with 397,157 retained cadences**, plus five distinct target-pixel products.
