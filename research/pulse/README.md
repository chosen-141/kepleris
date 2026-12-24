# TIC 271891181 • An archival match and two later brightenings

**The Sector 1 event is already published.** Tu, Yang, Zhang & Wang (2020, [ApJ 890, 46](https://doi.org/10.3847/1538-4357/ab6606)) list the same TIC and peak at BTJD 1329.7057 in [Table 2](https://content.cld.iop.org/journals/0004-637X/890/1/46/revision1/apjab6606t2_mrt.txt). The catalogue also includes the Sector 13 event. The stars contributing to this aperture cannot all be resolved by TESS. We do not infer flare energy, host component or novelty.

## Evidence from the light curves

The [VSX entry, OID 10848603](https://vsx.aavso.org/index.php?view=detail.top&oid=10848603) reports rotation and flaring (ROT+UV) with a 4.010-day period and cites Tu et al. The [22 sector light curves](sectors.csv) yield 349,156 usable two-minute observations in sectors 1–13, 87–90 and 93–97. The median sector peak period is 4.00887 days, spanning 3.879–4.194 days. We used unweighted Lomb–Scargle on clean PDCSAP flux from 0.1 to 1 cycle per day, sampling each peak approximately 20 times. This is consistent with the listed rotation. It does not establish an exact ephemeris.

| Sector | Peak BTJD | Corrected residual | Median matched SAP excess | Distance to target in pixels | Status |
|---:|---:|---:|---:|---:|---|
| 1 | 1329.705692 | 1.746% | 1.242% | 0.111 | Tu et al. match |
| 13 | 1680.401619 | 2.827% | 0.708% | 0.097 | Tu et al. match |
| 87 | 3684.136755 | 1.583% | 0.626% | 0.083 | Outside first-year catalogue |
| 97 | 3968.919559 | 2.562% | 0.233% | 0.100 | Outside first-year catalogue |

The [fixed pulse scan](../../src/kepleris/validation/focus.py) separates gaps over 0.01 day, subtracts a 121-sample running median and looks for corrected peaks at least eight robust scatter units high. It requires at least four nearby samples exceeding four scales in both reductions, plus spacing and edge cuts. The peak residual above is a difference in sector-normalized light. The earlier [local study](../../candidates/TIC271891181.md) used linearly interpolated flanks and measured a different quantity. The matched SAP column averages over time by taking a median rather than a peak.

**A useful miss.** Of the three first-year peaks in Tu et al., two matched within ten minutes, with measured differences of −0.71 and +1.68 seconds respectively. These differences compare rounded timestamps, with two-minute sampling. The third, BTJD 1472.5199 in Sector 6, had a nearby maximum of 7.25 corrected scatter units. The eight-unit rule missed it despite an aperture maximum of 9.36 scales at that time. We retained the threshold. See [the three comparisons](published.csv). This selected star is too small a sample for a completeness estimate.

## Where the extra light appeared

![Four pulse difference maps in detector coordinates](pixels.svg)

For each [pulse](events.csv), the script verifies that the SPOC aperture pixel sum reproduces SAP. It fits each pixel with an intercept, linear time trend and two pointing corrections using the flanks 0.07–0.13 day before and after the peak. The maps show mean excess over that prediction within ±0.013 day, using 19 clean exposures per event. Bright areas trace extra photons in the aperture. The cross is the signed, excess-weighted centroid within the aperture, which can be biased by clipping and the shape of the stellar image.

* Sector 1 shows positive excess in all ten aperture pixels. About 67% of the total excess remains outside the brightest pixel. The correlation across aperture pixels between the reference and excess is 0.995. A single-pixel hit is a poor explanation.
* For each central exposure a second baseline uses the five closest pointings on each flank by Euclidean distance in the two correction coordinates. Interpolate between the two mean fluxes at their mean times. The Sector 1 median excess of 1.242% remains 1.235% in the lower-motion half, including the median. This weakens a simple pointing explanation. It cannot eliminate all camera effects.
* Removing the two motion terms shifts the Sector 1 centroid by 0.030 pixel. The 95th percentile displacement in 500 circular block resamples is 0.047 pixel. We resampled three consecutive retained cadences together within each flank and central interval separately. This measures conditional scatter, excluding astrometric calibration, aperture bias, unknown blends and selection. It is not a localization confidence region.
* [Gaia DR3](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/gaiadr3&-c=112.875016%20-73.199467&-c.rs=90) identifies source **5262924079796843136**, G = 11.38, at 112.875005°, −73.199343°. Its [seven-parameter acceleration solution](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/357/acc7&Source=5262924079796843136) and RUWE 3.012 merit caution. The acceleration fit does not supply a solved orbit.
* The nearest resolved faint source 5262924075503555200 (G = 20.27) lies about 7 arcsec away. The nearby [Gaia RS variable](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/358/vclassre&-c=112.875016%20-73.199467&-c.rs=180) 5262924011077368576 lies about 31 arcsec away. The latter is 1.45–1.65 pixels from the four excess centroids. The other teal marker, source 5262923907998148224, lies about 43 arcsec from the target. Maps apply the stamp WCS to epoch 2016.0 positions without propagation. Source confusion close to the target remains possible.

## A transit-screening caution

[Six overlapping SPOC validation products](tce.csv) contain 15 threshold-crossing rows. These are repeated searches of overlapping observations. In all six long-period fits the first predicted centre falls 68–119 minutes before the known Sector 1 flare peak. The predicted in-event median is slightly *brighter* than the preceding equal-length window, but fainter than the following one. A 142.83-day fit similarly puts its next event just ahead of the Sector 6 flare. Baseline contamination could generate apparent dips. This [two-sided check](long.csv) of the first two predictions does not support promoting any of these rows to planets.

Several short-period rows cluster around 1.082 and 1.623 days, near twice and three times 0.541 day. An exploratory [narrow-band test](short.csv) finds low-power maxima near 0.54103 and 0.54125 days in the early and late data. We subtracted a 241-sample median in each sector, excluded absolute residuals ≥0.006, then fit Lomb–Scargle over 501 frequencies from 1.844 to 1.852 cycles per day. The frequency window was chosen after looking at the validation products. These maxima have no calibrated significance or established origin. Compare their phases and shapes in nearby sources before any interpretation as a transit.

## Coverage and limits

A search of [Günther et al. (2020)](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/159/60&TIC=271891181) returned no matching rows. A numeric [arXiv query](https://export.arxiv.org/api/query?search_query=all:271891181) yielded zero entries. Following the VSX bibliography located the matching Tu table despite these negative queries. SIMBAD, ExoFOP, ADS and the dedicated TESS binary endpoint could not be verified in this run. OpenAlex rate-limited the query. The 180-arcsec Gaia eclipsing-binary query gave no positive identification. Citizen reports and later flare lists remain incomplete. Additional high-resolution imaging, spectroscopy and independent photometry would help distinguish stellar components. No external reports were submitted.

## Reproduction

From the installed repository, run the following command. The cache requires about 564 MiB. Files are fetched from MAST and the publisher only if absent.

```sh
python research/pulse/followup.py .cache/pulse --output research/pulse
```

The [manifest](products.csv) records SHA-256 hashes for 22 SPOC light curves, four pixel files and six validation products. The script also checks the Tu table hash. [The code](followup.py) embeds the Gaia coordinates as a snapshot. Catalogue and bibliographic checks above were read separately and may change with later releases. FITS files, the full journal table and unrelated catalogue rows are excluded from the repository.
