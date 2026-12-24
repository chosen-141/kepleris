# Limitations and unresolved work

> **Follow-up** This table records the first release. See [new coverage and remaining limitations](FOLLOWUP.md) for the pixel tests, spectroscopy, cross-mission comparison and multi-system search.

The reported observations come from public reductions. The original data and study population of the owner's earlier project were unavailable. The named cases are an independent reanalysis. The remaining field and control are a new selection. The numerical discovery targets were goals, never acceptance criteria.

| Investigation | Completed | Missing, failed or inconclusive | Next test |
|---|---|---|---|
| TIC 231090784 | Two flare catalogues, 21 sectors, six TCE checks, 12 comparisons, three difference centroids, timing null | Unresolved stellar component. Sector 97 pixels and neighbour searches failed during HTTP 503 errors. Timing test chosen after inspection | Match Gaia sources with proper motion and fit the pixel response at each pulse |
| TIC 144048277 | Eight sectors, S1 pixel aperture, VSX and SIMBAD match | Long-timescale variability approaches a sector length. SAP and PDCSAP disagree | Compare independent long-baseline ground photometry |
| TIC 369715879 | Six sectors, S1 pixel aperture, frequency stack and local-shift null | Published class does not verify the apparent spectral peak | Examine additional high-cadence sectors with a locked mode list |
| TIC 271891181 | Both flux series, quality bits, local baselines, background, pointing, same-detector controls and prior flare-table check | No target-pixel localization or complete alias, literature or citizen-science check. One flagged sample | Request a difference image and inspect other sectors |
| Second positive field event | Joint SAP/PDCSAP gate and time match to one existing flare table | Reserved for independent student inspection. No novelty check beyond available tables | Complete workbook before reading results/pulses.csv |
| Kepler pairs | Two epochs, aperture and centroid tests, DR25 counts, KOI periods, Kirk and 479 Gaia one-to-one links in ranked sample | Some periods alias stellar variability. One-to-one links omit neighbours. No exhaustive TCE-period query | Fit harmonics using all quarters and resolve blended sources |
| 500 ranked KICs | 90 successful Gaia cone checks and quarter photometry for 462 stars | 410 Gaia cones and 77 Kepler products failed. Three retrieved curves were unusable. The pixel download for KIC 7879404 failed | Resume cached queries in a new run, tracking changed coverage |
| Control and weak false positive | BLS, TLS for the control, event bootstrap, full-grid null, known catalogue dispositions | Insufficient null resolution, historical stellar parameters, no fresh physical validation | Obtain full DV and pixel series, model dilution and update host constraints |
| New transit search | 40 random field targets, separate focus work, 907 Kepler curves selected for unusual noise | HTTP 503 interrupted additional TESS retrieval. There were 128 logged failed product requests before halting repeated retries. No large new TESS multiplanet cohort, K2, ZTF or independent ground light curves | Resume the inventory with conservative concurrency |

**Interpretation.** A short running median can remove long transits and make smooth variability appear box-shaped. Noise estimates can collapse to zero. We withhold the affected statistics. BLS maxima, LS power, anomaly percentiles, TLS SDE and null ranks are different quantities. None measures a posterior probability of a planet. Reprocessing and selection on the same data make follow-up tests exploratory.

The software does not implement a general Bayesian transit inference pipeline, a trained planet classifier or independent survey validation. The only established planetary control here has conflicting host classifications. A conditional radius calculation does not justify a new mass, radius or orbit determination. A discovery manuscript is unwarranted. The technical reports and drafts are the appropriate record pending external replication.
