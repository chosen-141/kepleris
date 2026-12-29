# Verification and continuation

Use Python 3.12 with the [pinned requirements](requirements.txt). These checks use released numbers and figures. A full numerical replay from raw data has separate requirements. The new transit search uses a C++17 compiler. Keep independent runs in separate directories so a refreshed archive does not overwrite the frozen sample.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m pytest -q tests research/full/test_followup.py research/rotation/test_rotation.py research/independent/test_independent.py research/stamps/test_stamps.py research/stamps/test_v31.py research/resolve/test_resolve.py
for part in echoes k192 newplanets qpp fastpixels thirdclock
do
    (cd "research/$part" && python verify.py) || exit 1
done
(cd research/ebtiming && python check.py)
(cd research/resolve && python temporal.py)
python research/frontier_tally.py
python research/frontier_cases.py
```

This release passed 44 pytest cases with a dependency deprecation warning, plus the individual table checks. The first screen and the later extensions have different eligibility and recovery rules. Large counts of correlated template evaluations do not measure the number of statistically independent hypotheses.

## Where to resume from the archives

| Study | Starting point and most important limitation |
|---|---|
| Hubble and CFHT | [Resolve](research/resolve/README.md) uses MAST FLC files, CADC exposures and IRIS. The archive replay checks image hashes more carefully than header identity. Fifteen requested cutouts were unavailable and 192 returned frames failed selection. |
| Eclipses at third positions | [Echoes](research/echoes/README.md) reconstructs the paired catalog sweep and replays independent photometry. Published survey cross-identifications should be checked before submission. |
| Short Gaia clock | [KOI-3673](research/thirdclock/README.md) retains all acquisition attempts. Only Q17 of the neighboring aperture arrived. |
| Transit search | [New planets](research/newplanets/README.md) includes the C++ search, injection suite and follow-up. Recover incomplete hosts before generalizing the recovery rate. |
| Kepler-192 | [Pixel and timing checks](research/k192/README.md) use the planet search outputs. Q13–16 were inaccessible in the frozen pixel sample. |
| Very fast TESS photometry | [Pulse recurrence](research/qpp/README.md) includes the control light curves and [physical modeling](research/fastpixels/README.md) includes an independent column-closure check. Direct pixel stamps are still desirable. |
| Binary orbits | [Timing and geometry](research/ebtiming/README.md) uses VizieR timing chunks and Gaia. Test the predicted velocity difference with new spectroscopy. |

The [continuation notebook](notebooks/continue.ipynb) retains the original framework. The [new notebook](notebooks/inspect_frontiers.ipynb) recomputes four key results from the small tables without network access. The research workbook and answers are separate. The project owner's independent exercises are ungraded and are not counted as research contributions.
