# Repeat the follow-up

Use a fresh clone and its pinned [installation instructions](../../REPRODUCIBILITY.md). Run from the repository root. A Linux C++ compiler is needed for fast folding. No packaged binary or user token is required. Allow several GB for the input caches. The data releases, catalogue exports and websites can change. Generated tables and figures replace local outputs, so use a separate clone for experimental edits.

## Kepler photometry and spectroscopy

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
r=research/full
c=.cache/full
mkdir -p "$c"
python "$r/retrieve.py" "$c"
python "$r/spectra.py" "$c"
python "$r/pixels.py" "$c"
python "$r/neighbours.py" "$c"
python "$r/pairs.py" "$c"
python "$r/orbit.py" "$c"
python "$r/beat.py" "$c"
python "$r/velocities.py" "$c"
python research/independent/check.py --cache .cache/independent
python research/independent/pixels.py --cache .cache/independent
python research/independent/parity.py
python "$r/ephemeris.py" "$c"
python "$r/extrapolate.py" "$c"
```

The [source list](sources.csv) and [32-system list](systems.csv) specify the 618 file digests including catalogue tables. The restore script checks all 618. The selected Kepler target pixel files include Q0 even though no Q0 event passed the pixel window cut for the main target. For live reselection instead of the snapshot, run acquire.py then multi.py with the same cache in a new clone. These rebuild both lists. The [spectroscopy URLs](spectra.csv) are separate. Service metadata can change their digests. Check for a valid CAFE table and compare [nightly velocities](nightly.csv) before interpretation.

## Fast-folding search and controls

```bash
g++ -O3 -march=native -ffast-math -shared -fPIC "$r/fold.cpp" -o "$c/fold.so"
python "$r/search.py" "$c"
python "$r/search.py" "$c" --short
python "$r/vet.py" "$c"
python "$r/shuffle.py" "$c"
python "$r/controls.py" "$c"
python "$r/controls.py" "$c" --cap
python "$r/controls.py" "$c" --short
python "$r/controls.py" "$c" --second --cap
python "$r/controls.py" "$c" --second --short
python "$r/combine.py"
python "$r/misses.py" "$c"
python "$r/ledger.py"
python "$r/figure.py"
python -m pytest -q tests research/full/test_followup.py research/independent/test_independent.py research/rotation/test_rotation.py
python research/oscillations/verify.py
```

Search and control scripts checkpoint each target in the cache. Repeat a command after interruption. Use a fresh cache if code, sample, data or filters change. The shuffle script preserves the sign of every point within a quarter relative to its neighbours. Its 16 draws per star are too few to calibrate significance. Hardware and compiler settings can change close peak rankings.

The [TESS flare sources](../pulse/README.md), [activity tests](../rotation/README.md) and [stellar oscillation tests](../oscillations/README.md) have separate reproduction commands and digest lists. They share some targets with the original survey. [Product accounting](ledger.csv) drops duplicate file hashes before counting. KIC 7515679 and TIC 158555987 are the same physical system. The initial raw archive is unnecessary for reviewing saved measurements.
