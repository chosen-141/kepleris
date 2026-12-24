# Three TESS targets under review

> **Follow-up** [Sector 97 images and controls](../rotation/README.md) became available after this study.

**The brightening near BTJD 1341.90 is a published stellar flare.** Two catalogues identify it in the same TESS data. We independently recovered the signal and checked the sky position, nearby stars and later sectors. None of these three stars warrants a new planet or new variable-star claim.

The [input manifest](inputs.csv) fixes 35 SPOC two-minute light curves for the three targets, 12 comparison curves, five target pixel files and four data-validation time series. Each light curve is a target–sector pair. BTJD means BJD in TDB minus 2,457,000 days. Positions below are the Sector 1 primary-header RA and Dec in degrees. This is the named subset of the prior investigation. Its remaining target list was unavailable.

## TIC 231090784 · UCAC4 115-004232

**68.939333, −67.114722** · Gaia DR3 4656643472638236416 · ASASSN-V J043545.55-670652.1

| Sector | Peak clean BTJD | SAP rise | PDCSAP rise | Difference centroid to target / nearby star, pixels |
|---|---:|---:|---:|---:|
| 1 | 1341.899241 | 9.35% | 10.32% | 0.053 / 0.390 |
| 8 | 1520.426886 | 21.86% | 23.84% | 0.208 / 0.571 |
| 93 | 3848.874912 | 19.30% | 20.77% | 0.133 / 0.490 |

![Light curves in two reductions and difference images of three flares](flare.svg)

The cyan circle marks the target, the white cross its neighbour and the black plus the measured centroid. Each 5 × 5 crop has its own linear scale, with negative differences shown at zero. Centroids use signed excess in the full optimal aperture.

- [Günther et al. 2020](https://doi.org/10.3847/1538-3881/ab5d3a) report outburst 2 with two fitted components at BTJD 1341.894444 and 1341.900259 in [Table 1](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/159/60/table1&TIC=231090784). [Pietras et al. 2022](https://doi.org/10.3847/1538-4357/ac8352) list 1341.9006 and 1520.4270 with amplitudes 0.1080 and 0.2372. Their table ends at Sector 39. We have no event-level novelty determination for Sector 93.
- The clean peak is one cadence before the higher, flagged sample at 1341.900630. Both that sample and 1341.890907 carry flag 512 (impulsive outlier). No desaturation bit appears within ±0.02 day. Both reductions rise across many clean points. SAP and corrected PDCSAP share photons.
- We measured the peak within ±0.008 day of each plotted reference time. The reference flux interpolates between the medians at offsets −0.075 to −0.020 and +0.110 to +0.165 day. Peak amplitudes are estimates at the brightest clean cadence, without a fitted flare model. For the Sector 1 peak the median formal per-cadence error across the sector is about 0.31% of typical flux. Sampling, spot variation and baseline choice add uncertainty. The [automated scan](pulses.csv) uses a different baseline and yields 9.70 percentage points of the sector median for this pulse.
- In Sector 1 the median background changed by −4.29 electrons/s against a +178.39 electrons/s median SAP change. The aperture centroid moved by (+0.0031, +0.0037) pixel, with pointing corrections changing by (+0.0011, +0.0006). The [12 controls](comparison.csv) are the nearest other stars in the [MIT list](https://tess.mit.edu/wp-content/uploads/all_targets_S001_v1.csv) with camera 4, CCD 1 and T magnitude 9–14, using a local tangent-plane approximation. Their separations are 10–39 arcmin. The largest absolute median PDCSAP excursion in the same window was 0.125% or less, against 8.50% here. A common detector-wide flash is disfavoured.
- We subtracted the interpolated median reference image from the mean image over the peak window. In Sector 1 its aperture pixel values correlate with the reference at r = 0.992. All three centroids are closer to the target than to TIC 231090782 (Gaia DR3 4656643472638235520, about 8.6 arcsec away). This comparison uses Gaia 2016 positions and stamp WCS without proper-motion correction or a fitted pixel response. Its precision is limited by pointing, blending and aperture truncation. [Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/357/tbooc&Source=4656643472638236416&-out=Source,NSSmodel,Per,e_Per,ecc,e_ecc,Flags) gives an astrometric orbital solution of 983 ± 15 d with flags 192. The flaring component remains unresolved. Obtain resolved imaging and multi-epoch spectroscopy before inferring energy or companion properties.

### Flare search and misleading transit triggers

The 21-sector summed power peaks at 0.3262 cycles/day (3.066 d), consistent with the VSX rotation period 3.0687 d and the [Fetherolf et al. 2023](https://doi.org/10.3847/1538-4365/acdee5) Sector 6 fit of 3.06267 d. We identified 27 positive peaks after removing a 121-point running median from both flux series. Within stretches of ≥150 points separated by gaps over 0.01 d we required a corrected peak ≥8 scaled MAD, ≥4 samples within 0.007 d above 4 scaled MAD in both reductions, a minimum peak separation of 72 samples, and 60 clean samples on each side. Scaled MAD is 1.4826 times median absolute deviation within each stretch. These are screening cuts. The Sector 8 flare falls too close to a gap and is missed by that rule. The pixel check above deliberately revisits it. The first three peaks selected in Sector 97 are about 7.046 d apart. A [separate timing test](../../src/kepleris/validation/triplet.py) found [122 of 100,000 simulations](../../results/triplet.json) at least as evenly spaced across the three eligible sectors. This exploratory count depends on the event cuts, the selected target and a uniform timing model. No similarly large brightening repeats at the next four [predicted times](../../results/predictions.csv). The spacing alone cannot establish periodic flaring. The Sector 97 pixel request returned HTTP 503.

Six archival SPOC threshold-crossing events occur across four overlapping searches. [All cycles](tce.csv) include uncovered predictions. Columns report the final sector of the search, event number, SPOC fit and independent depths from the whole 21-sector set. At each predicted midpoint we compared median flux within half a fitted duration against the average of the two median shoulders 0.6–1.5 durations away, requiring ten clean samples per window. Positive depths indicate dimming.

| Period (days) | Reason to withhold promotion |
|---:|---|
| 38.71552 | Second window includes the known 1387.3368 flare. Subsequent local depths vary in sign. |
| 171.23368 | The strong 1520.427 flare lies just beyond the predicted transit end. At 3746.324 the local depth is 892 ppm versus 13,517 ppm fitted. |
| 132.86384 | First window includes the 1341.90 brightening. Later depths change sign. |
| 178.50005 | Overlaps the 1341.90 pulse and approaches the Sector 8 flare. At 3840.694 the local depth is negative. |
| 2148.62805 | Two-event fit. The second local depth is negative, with little left-side coverage. |
| 110.29660 | The Sector 8 flare overlaps a predicted transit. Later well-covered windows include negative depths. |

Spot curvature, flares, data gaps and extrapolated ephemeris errors limit this diagnostic. It does not establish the origin of the pipeline triggers. We therefore repeated the comparison after masking positive pulses. Propagating the ephemeris uncertainty and fitting a full stellar rotation model remain open.

### Sensitivity to the local baseline

The [second pass](../../results/revisit.csv) finds 32 predicted centres inside observed sector bounds. We removed the interval from 0.04 day before to 0.12 day after each of the 27 selected pulses and the Sector 8 flare missed by the automated rule. We required at least half the nominal two-minute samples in the central duration and in each shoulder, 0.6–1.6 durations away. Nineteen windows survived, of which 12 are later than the last sector of their archival search. For each reduction we fit a local line and quadratic independently to the shoulders, clipping at four scaled MAD in three iterations. Depth is the median in-window deficit relative to the fitted baseline, in ppm.

| Search end and event | Usable / later | Median PDCSAP, linear / quadratic | Median SAP, linear / quadratic |
|---|---:|---:|---:|
| S3 #1 | 10 / 10 | −1478 / −622 | −962 / 137 |
| S9 #1 | 2 / 1 | 5494 / 719 | 5036 / 622 |
| S9 #2 | 3 / 1 | 86 / 693 | 94 / 639 |
| S13 #1 | 2 / 0 | 10409 / 3223 | 9551 / 2275 |
| S96 #1 | 0 / 0 | unavailable | unavailable |
| S96 #2 | 2 / 0 | 12288 / 3933 | 9153 / 1174 |

No usable window retained even half the reported archival depth in all four estimates. This comparison is descriptive. For the 178.50-day trigger the long, 10.3-hour box makes a linear baseline especially sensitive to curvature from the roughly three-day rotation. A quadratic can also absorb genuine signal if the timing or duration is wrong. Only the 38.72-day trigger has more than one well-sampled later prediction. These checks weaken the case for a stable deep transit but do not exclude a planet.

Reproduce with `python -m kepleris.validation.revisit .cache/focus` after generating the focus tables.

## TIC 144048277 · HD 212870

**337.125317, −51.788049** · HIP 110932 · NSV 25904

VSX lists an M0/M1 III variable with P = 13.26436 d. Fetherolf et al. report 10.7134 d in Sector 1. Our Sector 1 peak is 10.87 d in PDCSAP and 10.78 d in SAP. Across eight sectors, the summed PDCSAP peak is 10.64 d, but individual corrected peaks range from about 5.55 to 12.63 d. Several SAP peaks approach the low-frequency boundary. A single sector covers only about two cycles at the VSX period. Different reductions, slow stellar changes and window effects can shift these maxima. A persistent period change is unproven. Compare longer independent photometry with the Sector 102–105 sequence and inspect saturation and nearby sources before modelling oscillations.

## TIC 369715879 · EC 02181-6149

**34.886334, −61.587969** · Gaia DR3 4701593569563170176

SIMBAD identifies a hot subdwarf. VSX lists V1093HER and Gaia variability lists SDB. The Sector 1 standard deviation of 5.28% is comparable to the median reported 5.60% uncertainty per sample. In six sectors the strongest summed power over 5–110 cycles/day occurs near 57.668 cycles/day. In 936 of 999 frequency-shift trials the largest power equalled or exceeded that observed. We did not recover a compelling shared mode. This result leaves low-amplitude, changing and out-of-band oscillations open. Higher signal-to-noise, short-cadence ground photometry could test them.

![Sector 1 binned data and cross-sector Lomb–Scargle spectra](variability.svg)

The left panels use two-hour medians. The right panels sum ordinary Lomb–Scargle power weighted by half the number of clean points in each sector. The grid for the giant and active star spans 0.04 to below 3 cycles/day in 0.0002 steps, shown up to 0.85. The subdwarf grid uses 0.002 steps and displays maxima in bins of 0.1 cycles/day. The dashed line is the 95th percentile of trial maxima. Each trial independently shifts each sector spectrum circularly by a random offset, applying that offset within each 5-cycle/day band. This preserves local spectral structure while scrambling cross-sector alignment. It is a conditional coincidence check, sensitive to shared instrumental peaks and band boundaries. Grid steps do not measure period uncertainty.

## Reproduce and audit

From the repository root after installation, run

```sh
python -m kepleris.validation.focus --cache .cache/focus
python -m pytest -q tests/test_focus.py
```

The program checks SHA-256 for the frozen public [MAST](https://mast.stsci.edu/) products and reuses verified downloads. Allow about 600 MB. It writes [per-sector results](sectors.csv), the two figures, three event tables and [pixel and null results](summary.json). Each pixel file reproduces the SAP curve to correlation above 0.99999. Only quality-zero finite times and fluxes enter estimates. Catalogue comparisons below were performed separately and are documented for manual repetition.

- Resolve TIC identifiers through [CDS Sesame](https://cds.unistra.fr/cgi-bin/nph-sesame/-oxpI/SNV?TIC%20231090784). The primary SIMBAD interface failed, but the Sesame SIMBAD resolver succeeded. Search [VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv) within 10 arcsec for B/vsx/vsx, I/358/vclassre and I/358/veb, and within 60 arcsec for I/355/gaiadr3. Match J/ApJS/268/4 and J/ApJS/258/16 by TIC. The latter TESS eclipsing binary catalogue covers Sectors 1–26 and returned no target rows.
- [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) TOI and pscomppars exact TIC checks returned no rows. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=231090784) showed zero TOIs and CTOIs for all three at review. These negative checks cannot exclude other identifiers or unpublished reports.
- Exact-ID arXiv metadata searching for 231090784 was uninformative. OpenAlex rate-limited requests. No comprehensive citizen-science search or independent new observations were available. The flare references above are positive published matches. The study makes no claim of exhaustive novelty screening.
