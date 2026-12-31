# Which apsidal clocks still predict the data?

Three previously studied Small Magellanic Cloud binaries warrant reanalysis. Their eclipse spacings and later brightness measurements favor revisions in the **apsidal period** U, the time for the orbital ellipse to rotate. Orbital periods remain close to the published values. These are candidate revisions to known systems. They require full light-curve and timing solutions before updating published parameters.

## Identity and published values

[Hong et al. 2016](https://doi.org/10.1093/mnras/stw955) studied the first two objects and [Hong et al. 2015](https://doi.org/10.1088/0004-6256/150/1/1) the third. Both Table 4 headings explicitly give years for U and degrees per year for the rate. The articles give two methods and their weighted mean. We use that mean as the reference. The OGLE-IV identifier file points directly to each OGLE-III field and source. Catalogue coordinates agree to 0.05 arcsec.

| OGLE-SMC-ECL IV / III | III field key | Published sidereal / IV days | Published Ua / Ub (yr) | Mean Uc (yr) | Rate (°/yr) |
|---|---|---|---|---|---|
| 02454 / 2454 | SMC100.1.44587 | 1.717993 / 1.7179451 | 94 / 101 | 95 ± 6 | 3.81 |
| 05247 / 5247 | SMC113.4.6827 | 2.321428 / 2.3214676 | 90 / 99 | 92 ± 3 | 3.98 |
| 04686 / 4686 | SMC113.6.33539 | 1.982344 / 1.9823745 | 29.6 / 30.2 | 29.8 ± 2.3 | 12.16 |

## Chronological test

Fit only I-band data before HJD 2459000. Compare a model constrained to Uc with one estimating U from those observations. Refit eccentricity, orientation and nuisance parameters in both. The following comparisons use the later I measurements. Phase is the separation of the two minima in cycles. Correlation compares predicted and measured relative flux losses. The separation predictions refer to the final timing block near HJD 2460234.

| IV | Early U from flux (yr) | Late points | Flux correlation fixed → free | Relative flux RMS fixed → free | Final phase fixed → free | Measured phase |
|---|---:|---:|---|---|---|---:|
| 02454 | 41.15 | 1,671 | .630 → .899 | .0419 → .0223 | .468 → .520 | .516 |
| 05247 | 48.73 | 1,672 | .356 → .820 | .0404 → .0217 | .597 → .524 | .525 |
| 04686 | 47.21 | 1,664 | .391 → .917 | .0490 → .0182 | .458 → .537 | .542 |

The two predictions come from different fits. [photometry.csv](photometry.csv) uses individual measurements with two symmetric eclipse profiles, constant depths and widths, a linear common phase drift, survey offsets, edge-on Keplerian conjunctions and robust loss. RMS subtracts a mean in each test set. The separate scaled metric also fits a positive amplitude. Replacing Gaussian profiles with exponent-three profiles gives free correlations .905, .820 and .910. The unused OGLE-IV V band gives .960, .931 and .964 for the Gaussian free fits, versus .851, .790 and .784 with U fixed. V observations can overlap the training dates.

[stress.csv](stress.csv) repeats the constrained fit at Uc plus or minus one and three published errors. All 15 constrained tests have higher late RMS than their free counterpart. Comparing mean-subtracted squared errors within 60-day bins with at least 30 points, the free model beats Uc in 6/6, 6/6 and 4/6 bins, respectively. Some intervals of 04686 are less convincing. These blocks are correlated.

[comparison.csv](comparison.csv) uses [measured phase separations](points.csv) from the adjacent accelerations study. The code minimizes projected separation at published inclination and again at 90°, converts true anomalies into mean anomalies and allows constant prograde precession. The early measurements choose the primary convention. For 05247 and 04686 the opposite convention adds 180° to the longitude, exchanging gap and complement while preserving U. An extra .003 cycle error in quadrature controls weights. Fit statistics are descriptive.

| IV | Accepted blocks | Full timing U (yr) | Full flux U (yr) | Phase RMS fixed → free | Forecast phase at HJD 2461700 |
|---|---:|---:|---:|---|---:|
| 02454 | 9 | 44.67 | 43.93 | .0182 → .0022 | .548 |
| 05247 | 7 | 47.36 | 49.30 | .0245 → .0006 | .468 |
| 04686 | 8 | 46.08 | 46.54 | .0323 → .0023 | .499 |

Here k=2 and the timing fits adopt published inclinations. Quoted digits allow comparisons between runs. They do not imply parameter precision. Different profile shapes, evolving eclipse depths, correlated errors, third light, additional timing perturbations and uneven sampling can bias these models. We chose the three largest absolute fractional period discrepancies after seeing the full sample. These are retrospective tests on one survey with a catalogue ephemeris, overlapping earlier papers and targets selected for timing reversals. Discovery significances cannot be inferred. A useful independent test would measure both eclipse centers and their widths at multiple seasons in another survey.

## Prior literature and limits

[matches.csv](matches.csv) links 342 published solutions for 328 systems to current identifiers. It includes the eight studies in [Zasche et al. 2020, Table 1](https://doi.org/10.1051/0004-6361/202037822) and Hong et al. 2014. Of 68 reversal candidates, 23 had 24 previous estimates here. Fourteen estimates agree within 10 percent. The broader 931-object atlas has 103 matches. The 100-object priority list has four, all in Zasche et al. 2020. Neither the 10 additional-period entries nor the 69 clock entries matched these apsidal tables.

* LMC-14013 has published U = 40.1 ± 11.1 yr. Its nominal projected gap at HJD 2460109 is .366. The noisy 85-point late block gives .311 and fails the usual quality cut. The timing-only fit moves from 85.5 to 55.0 yr when that block is admitted. This sensitivity argues against a precise revision. The other matches are LMC-18077, 19727 and 22455.
* LMC-07352 (MACHO 23.4150.200), LMC-06746 and SMC-09446 lack matches in these tables. Neither Crossref DOI record for the SMC trio linked an update. No superseding paper surfaced in the limited search. [Query URLs](urls.tsv) and [response counts and hashes](checks.csv) cover title searches, two DOI records and four supplementary paper texts. Exact-string searches miss aliases and unindexed tables. Attempts to fetch the MACHO catalogue via VizieR failed. Absence here establishes no publication priority.

## Reproduction

Run in this directory with OG pointing to the populated cache described in [the survey instructions](../magellanic/README.md). Keep the tracked accelerations tables. Use Python with NumPy, pandas, SciPy, requests and Poppler pdftotext.

```sh
export PYTHONPATH="$PWD/../magellanic" P=/tmp/ogle-papers OPENBLAS_NUM_THREADS=1
python prior.py
python diagnose.py
python photometry.py
python stress.py
python search.py
python verify.py
```

[sources.csv](sources.csv) records paper URLs and hashes. The extraction reads published PDF tables, with small tables transcribed in code. The z16 key is Hong 2016. For h14 use model 2 eccentricity and combined U. Crossmatching uses OGLE pointers or padded IDs checked against coordinates within 4 arcsec and period within 0.3 percent. z13 uses positions from the paper. Epoch and t are HJD minus 2450000, omega is degrees at epoch, omega6000 is radians at t=6000. In both comparison tables pre uses early data. In timing fits good uses accepted blocks, all adds sparse late measurements where specified. In flux fits good uses all available I photometry. Live bibliographic records may change.
