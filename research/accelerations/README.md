# Testing three fast photometric clocks

> **Literature update.** [Zasche et al. (2020)](https://arxiv.org/abs/2008.08362) reported apsidal motion in OGLE-LMC-ECL-14013 and estimated a 40.1 ± 11.1 year cycle. The 17-hour change below remeasures a known effect. [Our comparison of 342 published solutions](../priority/README.md) finds prior work on 23 of the 68 systems and tests three candidate period revisions.

See [the research report](../../ACCELERATIONS.md). This directory is an extension of [the survey](../magellanic/README.md). All source observations are public. No raw survey data are redistributed.

Start by completing the previous survey download through `python sources.py` in its directory. Set OG to that absolute cache directory. No need to repeat its discovery sweep. Use the Python dependencies from that study, Astropy and the pdftotext command from Poppler. Then run the following commands here.

```sh
export A=/tmp/ogle-extra PYTHONPATH="$PWD:$PWD/../magellanic" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python manifest.py
python baseline.py
python halves.py
python travel.py
python test_bound.py
python space.py
python timings.py
python independent.py
python position.py
python literature_checks.py --query
```

The extra files require about 1.1 GB. The manifest records the actual 93 MAST TESSCut files, coordinates and direct survey assets. Rerun to resume missing files. Service-generated FITS headers or live catalogues may change, in which case compare new data and preserve the original hashes before making a separate release. `python manifest.py --check` verifies a populated cache offline. OpenAlex searches are supporting literature checks, separate from the numerical pipeline. Download failures for Gaia light curves and SIMBAD left gaps in the review.

Target shorthand uses the cloud initial followed by the last five digits of the current OGLE eclipsing binary name. Times are HJD minus 2450000 or the approximate equivalent for TESS. Rates are seconds per Julian year and positions are J2000 catalogue coordinates in degrees. The columns called score or power are ranking statistics. They cannot be converted directly into false-alarm probabilities. The time-dependent signals of other sources in these crowded fields and the observing window of TESS must be considered.

## Further analysis

Keep the same environment. Install scikit-learn 1.8 for the prediction models. The [repository requirements](../../requirements.txt) cover the statistical tools. Install Numba separately. Use the tracked earlier clock and additional-period tables. A Linux machine with four cores is sufficient. Use the same cache paths on resume. The catalogue key is the full OGLE-IV identifier, with separate columns for III identifiers. A rerun assumes the same archive as in the manifests.

```sh
python compare.py
python population.py
python pairs.py
python multiples.py
python fluxpairs.py
python drift.py
python separation.py
python fourdips.py
python tandem.py
python figures.py
python splitclock.py
python refit.py
python bridge.py
python release_tables.py
python forecast.py
python score_forecast.py
python turning.py
python durations.py
python shear.py
python atlas.py
python direction.py
python score_width.py
python rank_changes.py
python transfer.py
python audit.py
python index.py
python verify.py
```

The caches split.csv, two.csv, changing.csv, bridge.csv, front.csv, width.csv and unmatched.csv are under OG. They let you resume after each completed step. The two files ending in .partial are logs of accepted intermediate rows, never the authority for final totals. If interrupted within a step, repeat that script. Use `python transfer.py --score-only` to refit and score the final ranking from a complete unmatched.csv. `python site.py` updates the public atlas after the measurements have been checked. Optional metadata queries require OpenAlex and should be run separately, with a copy of the prior search results.

Read [the method and limitations](METHODS.md) and [the transfer design](TRANSFER.md). Each part of a table family has the same header. Concatenate all rows and join by name. These are derived records, with no raw survey light curves included. Times for Kepler include explicit BKJD or BJD labels in the evidence index. BKJD = BJD − 2454833. Catalogue angles are in degrees.

- [Individual evidence](evidence.csv) and [JSON](evidence.json) cover 88 entries. The separate [rotation table](rotations.csv) and [JSON](rotations.json) include four extrapolations per fit. The 100 [priorities](priorities.csv) and [JSON](priorities.json) are recommendations based on older light curves.
- The [atlas tables](atlas/) include screen, fit, changing, bridge, width, rank and test. Numbers at the end of each filename identify consecutive parts of a table. Screen, fit and changing retain the first, second and third stages of the search.
- The [offline verifier](verify.py) needs only the released tables, NumPy and pandas. The [Kepler-192](../confirm192/REPRODUCE.md), [Kepler-100](../k100/METHODS.md) and [KOI-972](../orbits/METHODS.md) studies have their own verification and reproduction commands.

After transfer.py, run the following optional additional tests for the sparse sample. They generated the [14013 study](SPARSE.md) and its figures. Run verify.py after these tests when rebuilding from scratch.

```sh
python sparse.py
python validate_sparse.py
python orbit14013.py
python flex.py
python leverage.py
python legacy.py
python backwards.py
python comparison.py
python students.py
python verify.py
```

The [student exercise](WORKBOOK.md) and [separate key](KEY.md) use real archived examples. The [notebook](../../notebooks/check_clocks.ipynb) recomputes the main comparisons and can be used to test other thresholds. Draft communications are in [DRAFTS.md](DRAFTS.md). None have been sent.
