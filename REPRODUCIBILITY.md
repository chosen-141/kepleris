# Reproducing KEPLERIS

> **Follow-up** Use [these additional commands](research/full/RUN.md) to reproduce the later 750 light curves, timing fits and benchmarks.

Use a clean clone for reruns. Some programs write to versioned results or research directories. No archive account, GPU, paid service or personal token is required. The reference environment used Python 3.12 on Linux, four CPU equivalents and 16 GiB available memory. Allow several GB for cached files and dependencies.

## Install and check the released evidence

```bash
git clone https://github.com/chosen-141/kepleris.git
cd kepleris
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install -e .
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m pytest -q
python -m http.server 3000 --directory docs --bind 127.0.0.1
```

Open http://127.0.0.1:3000/ and stop the server with Ctrl+C. Tests use packaged evidence and small fixtures. They do not contact the archives. See [browser tests](dashboard/README.md) for optional Playwright checks. The frozen release supports analysis directly in [Colab](https://colab.research.google.com/github/chosen-141/kepleris/blob/main/notebooks/continue.ipynb). Direct package versions are in requirements.txt. Transitive packages and system libraries can vary.

## Repeat the same survey

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m kepleris.acquisition.restore .cache --workers 3
python -m kepleris.crossmatching.stellar .cache
git diff -- results/archives.json
python -m kepleris.validation.focus --cache .cache/focus
python -m kepleris.validation.triplet .cache/focus
python -m kepleris.validation.revisit .cache/focus
python -m kepleris.validation.brightening .cache
python -m kepleris.transits.survey .cache --workers 3
python -m kepleris.transits.oscillators .cache --workers 3
python -m kepleris.anomalies.excursions .cache
python -m kepleris.validation.harmonics .cache
python -m kepleris.experiments.recovery .cache --workers 2
python -m kepleris.experiments.control .cache
python -m kepleris.validation.nulls .cache --workers 3
python -m kepleris.reporting.release .cache
python -m kepleris.visualization.plates .cache
python -m kepleris.visualization.workbook .cache/data
python dashboard/focus.py .cache/focus/tess2018206045859-s0001-0000000231090784-0120-s_lc.fits
python dashboard/rank.py
python dashboard/build.py .cache --offline .cache/KEPLERIS.html
python -m pytest -q
```

The first command downloads exactly the 947 usable survey light curves and checks their SHA-256 values. In contrast, the feature search originally attempted 987 Kepler products, including unavailable or unusable ones. The focus command separately verifies 56 files. For a smaller run use `python -m kepleris.acquisition.restore .cache --tess-only` then run the injection study and workbook extraction. The focus study also runs independently with the shipped input list.

The archive lookup step retrieves current NASA cumulative KOI and TOI tables, the Sector 1 script as text and the Gaia–Kepler crosswalk. Compare the fingerprints against the release before interpreting any differences. Fresh catalogue exports can differ. If a hash differs, label the result a new run unless the original cached snapshot is available. The code never executes an archive shell script. Gaia identifiers must be strings.

The published search ledger can be regenerated using the shipped Kepler ranks and quarter period table. To regenerate those tables themselves, follow the [catalogue commands](research/catalog.md) in a separate cache. Run the [multi-frequency analysis](research/bright.md) there. Retry failed Gaia and Kepler downloads by repeating the commands. Fresh successes expand the sample. Put the expanded run in its own directory to keep the frozen 947-product calculation comparable.

## Checkpoints and continuation

```bash
# Independent expansion. About 2 MB per Sector 1 product before processing.
python -m kepleris.acquisition.tess .cache/next/data --limit 500 --workers 3
python -m kepleris.transits.survey .cache/next --workers 3
python -m kepleris.anomalies.excursions .cache/next
```

Increase the limit gradually with archive availability and storage. The next selection prioritizes TOI hosts, then seed-450 inventory entries. The three named focus stars stay separate. The first 40 random stars used in this release are pinned in the product manifest. New runs can overlap them. Join on filename and target ID before counting. The `excursions` command refreshes results/tess_checks.csv in the working clone. The continuation notebook instead reads the new survey directly.

Downloads use file-level caching. Use the same command after an interruption. The bulk downloader records requested products in plan.txt and completed outcomes in download.jsonl. Partial transfers do not replace final files. Scan results are checkpointed under scan/ and long/, null trials under nulls/ and 32-injection batches under data/trials/. Final tables are rebuilt from the respective checkpoints. Use a fresh cache root after changing the sample definition, source products, configuration, seed, null count or algorithms. File-existence checkpoints do not detect configuration changes. For an interrupted restore check restore.csv. If a file differs, keep it separate and investigate its provenance.

## Verify before promotion

1. Match each filename and digest. Confirm target, sector or quarter, time system and quality mask before reproducing any fold.
2. Read both successful and failed rows. Compare the source photometry, alternate detrend, neighbouring apertures, centroid, background, pixel files and the duration implied by the host. Inspect half and double periods and other oscillation frequencies.
3. Query by position and aliases as well as ID. Include current TCE, TOI, KOI, binary, variable, flare, literature and citizen-science records. Record response dates and missing services.
4. Lock the ephemeris and decision rule. Evaluate untouched observations and red-noise controls with enough null draws to resolve the desired family-wise error rate. Seek independent human review. Never promote on score alone.

The public dashboard is a static snapshot of the above results. It serves from the root of the gh-pages branch. For a future release, review docs/ and publish its contents on that branch with a normal fast-forward commit. Check the Pages workflow and verify the site data before announcing it.
