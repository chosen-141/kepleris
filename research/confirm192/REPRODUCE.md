# Reproducing the Kepler-192 checks

The supplied CSVs and figure contain processed measurements. The original observations and external catalog responses remain at their public archive locations. Run commands from this directory inside a copy of the research tree. Keep the cache outside the repository and use an empty directory for a fresh run. The workflow writes generated tables into the working copy.

## Check the supplied tables offline

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python verify.py
```

The verifier independently recomputes weighted summaries from event records, checks exposure counts, validates the matching between the two halves of the input manifests, counts both signs on the same grid once, and checks the leading 12-cadence target peak and its position among the comparisons. The environment used Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Astropy 8.0.3, Matplotlib 3.10.8, requests 2.34.2 and g++ 14 on Linux. Offline verification only imports NumPy, pandas and the standard library.

## Recover the inputs

```bash
export C="$(mktemp -d)"
export MPLBACKEND=Agg MPLCONFIGDIR="$C/mpl"
python archive.py restore
python archive.py strict
```

The [product manifest](inputs/products.csv) has URLs, file lengths, SHA-256 hashes and roles for 78 products. For the [first](inputs/control0.csv) and [second](inputs/control1.csv) comparison manifests the archived filename contains the nine-digit KIC. The URL is formed from the public STScI S3 prefix, then the first four digits, then all nine, then the filename. The exact construction is in [archive.py](archive.py). The [six reused survey inputs](inputs/crossmatches.csv) include the [Gaia–Kepler one-to-one table](https://gaia-kepler.fun/). All 779 cached inputs were checked against the published hashes. The manifest includes two overscan stamps used only to evaluate coverage. It includes reused products. A product count is not a count of independent data sets.

TESSCut can regenerate FITS headers. The alternate fingerprint hashes TIME, QUALITY and FLUX as little-endian float64 values, followed by the target's zero-based cutout pixel coordinates to seven decimals. Catalog responses and archive indices can change or carry a new timestamp. OpenAlex has a limited free quota. Review the log from restore for missing or changed items. Strict mode fails on any missing item or digest change except a regenerated cutout with the same science fingerprint. A missing paper search need not prevent photometric work. A changed photometric product requires a new analysis and version annotation. The exact catalog subset, query strings, stellar pair, target identities and selection have been retained in compact tables. If the Gaia endpoint changes, the published pair_metrics.csv still permits the pixel stress test.

To regenerate the *selection* of 64 comparison candidates from the DR25 stellar and manifest files, run `python -c "from nearby import select; print(len(select()))"`. This regenerates controls.csv and reports 1,086 candidate products with the frozen indices. The replay below always uses exactly the 695 usable files listed in the two comparison manifests. Neither network ordering nor completion of future downloads changes this sample.

## Recompute tables and graphics

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg MPLCONFIGDIR="$C/mpl"
g++ -std=c++17 -O3 -march=native -fPIC -shared -fopenmp-simd \
  -fno-math-errno -ffinite-math-only -fno-signed-zeros \
  ../newplanets/likelihood.cpp -o "$C/likelihood.so"
python astrometry.py
python photometry.py
python timing.py
python residual.py
python scnull.py
python flags.py
python spatial.py
python validate_prf.py
python controltest.py replay
python blind.py
python follow_peaks.py
python artifacts.py
python correlated.py
python prior_catalogs.py
python profile5984.py
python geometry5984.py
python filters5984.py
python null5984.py
python null5984.py restored
python null_summary.py
python figure.py
python figure5984.py
python verify.py
```

The blind scan takes several minutes on one CPU. It caches per-star results, so use a fresh cache when altering the model. Floating-point details of eigenvectors, robust least squares and compiler optimizations may change close rankings. Do not mix file sets from different runs.

## Method details

- [Photometry](photometry.py), [fixed predictions](timing.py), [alternate models](residual.py), [matched short-cadence blanks](scnull.py) and [quality diagnostics](flags.py) share the earlier profile rows and known-planet periods. The predicted uncertainty at orbit n is the population standard deviation of epoch plus n times period over quarter deletions, multiplied by the square root of the number of deletions minus one. The broadened estimate uses 31-point Gaussian quadrature at that uncertainty with the original baseline and window retained.
- [Spatial fitting](spatial.py) uses a piecewise-linear blend of the five calibration nodes at each detector position and bilinear sampling on the 0.02-pixel grid. Noise windows step by 0.39 durations. The [Gaia check](validate_prf.py) steps by 0.50 durations and ensures no baseline crosses the half-quarter boundary. The half-quarter check separates training and evaluation for the noise covariance. The pointing model and image registration still use the quarter. Pixel column indices enumerate the observed stamp pixels in row-major order. Each of the 17 quarters has one image table and one estimator table in [pixels](pixels/).
- [Stellar controls](controltest.py) use exact cadence matches for simultaneous comparisons. The separate [blind scan](blind.py) operates on each star's own valid data, giving all stars the same exclusion around Kepler-192’s known planet clocks. It reuses the [compiled likelihood](../newplanets/likelihood.cpp), [search machinery](../newplanets/likelihood.py) and [phase normalization](../newplanets/rank.py). Grid peak signs are +1 for dips and −1 for brightenings. The phase comparison removes offsets within 0.75 d of the test phase.
- [Mask restoration](follow_peaks.py) applies all maxima to each control's own complete good light curve. For a fixed ephemeris let U and V denote the summed projected template–data inner product and template norm squared. Estimated depth is U/V. The increment divides the change in U by the change in V when withheld points are returned, using the same quarter noise scales. Its error uses 512 other-phase grid points less near-peak exclusions. The baselines, masks and selection process can correlate this diagnostic with the original score. These rows are exploratory.
- [Quality and baseline stress tests](artifacts.py) use 5% ingress and ±0.6 d local linear and cubic fits. They include incomplete cores and have different cuts from the flank analysis. The bit value 32 marks a wheel desaturation. In the event tables a missing nearest flag is represented by 23,976 hours. For the [correlated-noise check](correlated.py) we form a zero-filled autocovariance of clipped residuals after a 101-cadence running median, retaining only times outside a duration of each selected clock. We taper the autocovariance to zero at lag 36 and shrink off-diagonal entries by 15%. Each window is fit by generalized least squares with an intercept and slope. The model score is conditional on the imposed covariance. Quarter-deletion errors and the signs of other extrema are essential checks.

## Nearby-star tests

[FIELD.md](FIELD.md) covers the new control-star peaks. [Catalog matching](prior_catalogs.py) uses ratio factors 1/4, 1/3, 1/2, 2/3, 1, 1.5, 2, 3 and 4, each with a relative tolerance of 0.002. [Profiling](profile5984.py) uses the 10-cadence grid winner on KIC 9145984 as a fixed reference. Local refits search within ±4 minutes in period and ±2 hours at orbit 19, with durations of 1–9 h. The grid peak and the refined timing are distinct. The [host calculation](geometry5984.py) adopts solar log g 4.438 and absolute G 4.67 for its illustrative scenarios. [Instrument checks](filters5984.py) use same-channel stars with identical cadence numbers and robust fits outside the proposed events. [Sign reversals](null5984.py) apply the same reversal to all retained observations in each quarter. The second test restores the other system's masked time samples and repeats the first 32 sign assignments. The initial masked run, one restored run and the two null experiments include repeated cells by design. Only the initial grid counts toward the comparison-star search total.

## Sources and interpretation

Publication-quality attribution should credit NASA Kepler and TESS, MAST at STScI, NASA Exoplanet Archive, ESA Gaia and DPAC, VizieR at CDS and the [Robo-AO survey](https://doi.org/10.3847/0004-6256/152/1/18). This audit uses the raw archive records fetched in the research workspace and follows the [prior survey](../newplanets/README.md). There is no external confirmation of a new planet, an identified host for a new transit, or an established claim of priority. The empirical tails and confidence estimates exclude the search process unless explicitly stated.
