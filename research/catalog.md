# Kepler noise profiles and misplaced eclipses

> **Follow-up** [Pixel deficits in six images favour the three nearby binaries](full/SURVEY.md). The download failure below describes the original run.

**Three highly repeatable signals are best explained by known nearby eclipsing binaries.** Each target lacks a direct KIC match in the 2016 binary catalogue. In each case the strongest Fourier peak lies near twice a neighboring binary’s orbital frequency. Folding on the published ephemeris puts the deepest of 80 median bins within 0.00625 cycles of phase zero in both quarters. Treat the signal as a likely blend and reject a new source attribution. Neither the individual stars nor their apertures are excluded from further searches for additional signals.

![Kepler aperture light curves folded on neighboring binary ephemerides](catalog_blends.svg)

Median PDCSAP flux in each phase bin, relative to each quarter's median. The blue and orange curves use separate observations. The ephemerides come from Kirk et al. (2016), based on Kepler observations, so this comparison shares underlying data with the catalogue.

| Target KIC | Nearby binary KIC | Separation | Published orbital period (d) | Q2 / Q11 peak period (d) | Q2 / Q11 flux range (%) | Q2 / Q11 strongest centroid power |
|---|---|---:|---:|---:|---:|---:|
| 7879404 | 7879399 | 3.943″ | 0.3926970 | 0.196349 / 0.196350 | 25.44 / 10.88 | 0.786 / 0.884 |
| 7432476 | 7432479 | 4.267″ | 0.4084587 | 0.204225 / 0.204232 | 44.85 / 10.69 | 0.738 / 0.773 |
| 8906045 | 8906039 | 3.859″ | 2.3474789 | 1.173385 / 1.173642 | 21.02 / 11.44 | 0.171 / 0.134 |

The background power at those frequencies stays below 0.001. The relative ranges span the 0.5th to 99.5th percentiles of PDCSAP, divided by the median. Ranges are not eclipse depths. The positions above use the VizieR binary table. Around KIC 7879404 the Gaia DR3 variable 2105626305482465280, class ECL, lies 3.772″ from the target position. A different Gaia source, 2105626305485622784, lies 0.115″ away. The Q2 and Q11 CROWDSAP values of 0.736 and 0.905 fit a change in dilution. A correlated centroid can also occur with intrinsic variability. Pixel-level localization remains open because the attempted Q2 target-pixel retrieval returned HTTP 503. Fit the variable flux per pixel at the predicted epochs in both quarters before claiming a definitive source.

## Accounting and benchmark

[DR25 screening results](catalog_metrics.json) include exact retrieval URLs and SHA-256 digests of the two original catalogue downloads. VizieR embeds retrieval metadata that can change its digest. We inspected 200,038 distinct Kepler Input Catalog identifiers from the NASA Exoplanet Archive's Q1–Q17 DR25 stellar delivery. 168,251 passed all eligibility tests. The [top 500](catalog_rank.csv) are an algorithmic review queue. DR25 counters mark 328 with threshold crossings, 55 with objects of interest and one with a confirmed planet. These counters describe the historical delivery. They do not establish a match between a specific period and a planet.

The binary benchmark uses [Kirk et al. 2016, AJ 151, 68](https://doi.org/10.26093/cds/vizier.51510068) after ranking. Of 2,863 distinct binary target identifiers, 1,709 enter the eligible population (1.02%). Counts among the top 500 for each method are below. Binary membership measures enrichment for one known population only.

| Ranking | Known binary KICs |
|---|---:|
| Highest 6 h CDPP | 124 |
| Highest geometric mean relative to peers | 95 |
| Isolation Forest | 62 |
| Mean rank of three methods | 53 |
| Shrinkage covariance distance | 36 |
| Local Outlier Factor | 35 |

For recovering known binaries the simpler 6 h baseline won. The mixed ranking explores profile shape as well as scale. It may rank exceptionally quiet or poorly matched stars highly. The median distance to the 48th peer rises from 0.172 in the full sample to 0.562 in the shortlist. There is no evidence here of superior novelty yield.

## Repeated measurements and negative results

[Product ledger](catalog_lc_metrics.json) and [period table](catalog_lc.csv) cover 987 manifest matches, 910 archived Kepler long-cadence products retrieved and 907 usable quarter light curves on 462 distinct KICs. A total of 3,207,841 cadences passed quality cuts in the usable products. Seventy-seven downloads failed with HTTP 503. Three products failed the coverage or median gate. Of 445 paired stars, 317 had matching peak frequencies, 264 met the stronger two-quarter power cut, 211 also showed SAP support and 181 of those had no automatic warning. These nested counts concern periodic variability, with no inferred number of new discoveries. Other project analyses can reuse these same products.

[Gaia cone checks](catalog_gaia.csv) succeeded for 90 targets. The other 410 returned HTTP 503. There were 89 positional counterparts and 42 with a Gaia variability class. The closest source within 2″ is a provisional counterpart. The brightest other Gaia-flagged variable within 10.8″ is shown separately if present. Coordinates were not propagated for proper motion. Read source IDs as text to preserve all digits. Blank classifications, missed cones and missing neighboring stars cannot demonstrate novelty. The direct SIMBAD query failed (404, mirror timeouts). We did not establish complete literature, citizen-science, pixel, false-alarm or independent survey coverage for this queue.

| KIC | Evidence from Q2 and Q11 | Decision |
|---|---|---|
| 7030715 | 0.683607 and 0.683560 d, 64.71% and 66.11% ranges. Gaia class RR. | Known variable class. Check the Q11 centroid before localizing. |
| 6763132 | 0.587767 and 0.587769 d, 90.70% and 89.51% ranges. Gaia class RR. | A large, repeatable RR Lyrae-like signal. |
| 3241199 | 0.064138 d peak twice. Both aperture products support it. Gaia groups it with pulsators. | Test shorter cadence data for aliases and additional modes. |
| 3868420 | 0.208228 and 0.208225 d, with Gaia class CEP and large centroid power. | Check the classification and blending before interpreting the short cycle. |
| 9406652 | 106.04% and 156.03% ranges. Gaia class CV. Both strongest periodogram powers below 0.05. | Large variability with weak sinusoidal evidence. No orbital period inferred. |
| 6350306 | Both peak powers below 0.005 and CROWDSAP below 0.06. | Reject a target-specific interpretation from this aperture. |

## How the checks work

1. Require positive robust RMS combined differential photometric precision (CDPP, ppm) in all 14 durations between 1.5 and 15 h, finite sky positions, magnitude 8–17.5, at least 500 days, duty cycle ≥0.5, temperature 3,000–9,000 K and log g 1.5–5.2. Use 48 nearest other stars with Euclidean scales 0.5 mag, 500 K, 0.4 dex, 300 days and 0.08 duty cycle. Subtract each peer median in log CDPP space. The exponentiated mean residual is the reported peer ratio.
2. Use mean log residual plus four principal components of the mean-subtracted profile. Center by median and divide by interquartile range. Average percentile ranks from a 96-tree Isolation Forest, 30-neighbor Local Outlier Factor and squared Mahalanobis distance with Ledoit–Wolf covariance fitted after clipping at ±5. Scores give review order only.
3. Choose the first available quarter in each list (2, 3, 1, 5) and (11, 12, 13, 14) from the [MAST public manifest](https://stpubdata.s3.amazonaws.com/kepler/public/manifest.txt.gz). Require SAP_QUALITY zero, finite time and both flux streams, at least 500 cadences, a 20 d span and positive median fluxes. Remove a line and scan roughly 0.1–24 cycles/day with Astropy Lomb–Scargle. Refine the strongest peak over ±0.15/span. Evaluate SAP, background and two flux-weighted centroid coordinates there.
4. Require peak agreement within the inverse shorter span for recurrence, both PDCSAP powers ≥0.15 for strong recurrence and both SAP powers ≥0.10 for SAP support. Warn if either available crowding estimate is below 0.8 or any measured centroid or background power reaches 0.05. Missing diagnostics can hide contamination. Compare [neighboring binary frequencies](catalog_neighbors.csv) within 20″ at factors 0.5, 1, 2, 3 and 4 using each quarter's inverse span tolerance.
5. The initial features already cover both quarters. Recurrence is a consistency check, without an independent holdout or a correction for the many frequencies examined. These thresholds and powers do not quantify significance.

## Reproduction and continuation

Run from the repository root after installation. Use the existing cache to retry missing products. A new output directory preserves this run as an audit record. On another computer the first run downloads catalogue exports, the manifest and up to two products per star. Successful retries can change incomplete counts.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
cache="$HOME/.cache/kepleris/catalog"
out="$cache/current"
python -m kepleris.anomalies.catalog --cache "$cache" --output "$out"
python -m kepleris.anomalies.catalog_light --cache "$cache" --output "$out" --workers 4
python -m kepleris.anomalies.catalog_neighbors --cache "$cache" --output "$out"
python -m kepleris.anomalies.catalog_gaia --cache "$cache" --output "$out"
python -m pytest -q tests/test_catalog.py
```

For these archived results, start with the supplied CSV files. Join on `kepid`. In the cache, `ranked.csv` contains all scores, `fetch.csv` records products, `details.csv` gives BKJD (BJD − 2454833), extrema and ancillary powers, and `pairs.csv` joins the two epochs. [Gaia DR3](https://gea.esac.esa.int/archive/) queries use gaia_source and vari_classifier_result. Gaia class labels are automated and may be wrong. The feature source is the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/). This research used Kepler data from MAST, VizieR at CDS and ESA Gaia data processed by DPAC.
