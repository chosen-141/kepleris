# Analysis record and reproduction

[Results](README.md) · [Observing brief](FOLLOWUP.md) · [Archive manifest](../magellanic/sources.csv) · [Earlier workflow](../depth/METHODS.md)

This extension uses the cached OGLE-III/IV releases and new MAST TESScut downloads. Times in tables usually subtract 2,450,000 days. TESS times use BTJD + 7000 − 0.0008 as an approximation to that system. A precision timing reduction should recompute the full barycentric, heliocentric and time-standard conversion.

## Census and selection

The C++ reader and Python loader in [magellanic](../magellanic) match the survey generations by identifier. Keep 9 < magnitude < 25 with positive reported error ≤0.3. Use whole-series median-normalized I flux, at least 180 samples overall and at least 65 per block. Block boundaries are 0, 5100, 6500, 8000, 9000 and 12000. Block statistics measure the median minus the 1.5th flux percentile and use the bright tail and photometric errors to estimate scatter. The search in [shortlist.py](shortlist.py) compares ordered blocks spanning at least 180 days and 40 nights, before using a period. Require a large low-tail ratio, similar medians and at least eight deep samples versus at most one. Fisher probabilities rank pairs after selection. Their values are descriptive because of repeated measurements and selection.

For each lead, fold the active block at the catalogue period. Smooth a histogram of deep phases, locate up to two windows and use their 85th-percentile widths with caps. [fields.py](fields.py) reconstructs quiet-block exposure times from up to 24 stars on the same chip, selected by brightness and proximity. Require four contributors and at least half the comparison panel, matching within 0.00045 day. [assess.py](assess.py) requires at least 85% retention in each phase group, seven active nights, five active cycles, ten quiet in-window nights, purity ≥0.55, completeness ≥0.65, missingness diagnostic above 0.001, no quiet deep hits and period below 50 days. The quiet block must be after block zero. Prior flags combine [Juryšek et al.](https://arxiv.org/abs/1709.08087) identifiers and OGLE transient remarks. Repeated times in both bands and survey changes remain potential confounders.

For LMC-01166, [guarantee.py](guarantee.py) bounds the largest circular spacing to the kth subsequent phase. Across each of 55,173 frequency cells spanning ±1%, a date centered on the time midpoint moves by at most the cell width times the observation span divided by four. Expanding both ends of each empty or underpopulated arc by that distance bounds the maximum anywhere in the cell, even when phases reorder. Convert the largest bound to hours using the longest period. The result concerns recorded phases of a strictly periodic feature.

## Event and recovery

[Event photometry](event.py) uses ±32 days, excludes the central ±3 from comparison baselines and subtracts the same-chip median residual per exposure. Controls have robust scatter ≤0.035 mag. The V check is from the same survey. A soft-L1 trapezoid with separate ingress and egress was refitted with 600 sets of exponential weights on two-hour blocks. Its 2.34–3.20 day central 95% duration range quantifies sensitivity to weights under this model. It omits unobserved structure. Historical fits in [binary.py](binary.py) use two fading eclipse profiles, two shape exponents and omitted-year variants before day 6500. The OGLE-III period initializes the phase search.

The event ranks second for a selected five-night contrast among 3,462 field records with sufficient coverage. The top record, LMC-09093, is 218 arcseconds away on another detector. During a separate 0.2505 mag eclipse there, LMC-08817 was within 0.001 mag of baseline over 27 measurements. This weakens a constant leakage explanation. [Field ranks](field_top.csv) · [Control eclipse](coincidence.csv)

The [multi-night search](singles.py) starts with 26,192 OGLE-IV I entries containing at least 1,050 indexed measurements and requires ≥850 usable measurements after day 9700. Dips must exceed 0.03 mag and four robust scatters. The score rewards sustained isolated events over at least two nights. This is a follow-up ranking designed with the example in view. [Recovery](recover.py) removes ±2 days around the main event and adds a trapezoid to the actual magnitudes at 5,000 random centers within the date span excluding ten days at the ends, including seasonal gaps. The same centers are reused in nine cells. A matched run must overlap the injected center within the nightly allowance in the code. The well-sampled subset requires three measurements on each of at least two nights above 75% of the injected depth. The 45,000 trials measure one search on one star. They are correlated, synthetic and conditional on the recorded cadences.

## Recurrence and timing

For a core of half-width h, every normal measurement t more than three days from center c excludes the interval (|t−c|−h)/k to (|t−c|+h)/k for integer cycle k ≥1. [periods.py](periods.py) merges these intervals over 3–6,000 days. For center uncertainty ±a the guaranteed exclusion uses h−a. Intervals use magnitudes less than 0.045 mag fainter than the survey median. [missed.py](missed.py) coalesces overlapping dates within each signed cycle before counting conflicts. It also varies the error and brightness cuts and checks random intervals by direct folding. An isolated endpoint is numerically insignificant here. A quiet point can only exclude a period if the eclipse would always be deep there and the measurements are reliable.

[extract.py](extract.py) fetches all 42 sectors returned for LMC-08817, accepting finite, quality-zero samples and rejecting sector 8 for low scale. The 41 usable sectors contain 259,289 target-cadences before hourly binning. [tess.py](tess.py) subtracts an outer-pixel median, rejects large residuals and fits a linear trend, four outer-pixel components and the March template over ±3.7 days. Aperture radius is 1.65 pixels and the Gaussian weight width is 0.77 pixel. Responses to an added 8 electrons/s template are linear throughput checks, separate from the 45,000 search injections. The shortest permitted alias near 271.145 days gives mixed estimates in four sectors. [Test](sky_test.csv) · [Off-date scatter](sky_noise.csv)

[aliases.py](aliases.py) uses only the fixed OGLE-IV core to select 348 intervals below 1,200 days. It samples period cells ≤0.025 day and snaps predicted centers to valid 0.05-day response-grid times within 0.02501 day. Both filters are standardized within sector. Sum each across epochs, divide by the square root of epoch count and take the smaller score. Require at least two epochs. For each of 9,999 trials circularly shift the time index within each sector, preserving the paired reductions and the dependence across nearby periods. Compare against the maximum across all eligible trials. The unshifted panel is included. Irregular gaps and nonstationary noise violate ideal exchangeability. Scores and false-alarm diagnostics are exploratory.

[Wide cutouts](wide.csv) remeasure the selected dates in 35 × 35 pixels. [widecheck.py](widecheck.py) learns temporal components outside five pixels, varying the count and whether a post-gap jump is fitted. [kernel.py](kernel.py) instead fits a 3 × 3 reference-image convolution plus spatial plane at each hourly epoch using field pixels outside five pixels. It compares fits before and after projecting 19 short-period neighbours from OGLE templates trained away from the event. For the latter the coefficients use dates more than 2.6 days from the trial center. Thus the pre-gap timing fit uses only earlier points, while image references and nuisance coefficients use both sides. [widegaps.py](widegaps.py) repeats the spatial fit in 25 × 25 cutouts at 29 gaps above 0.5 day selected by [gaptest.py](gaptest.py). Compare the last 0.55 day to 2–3.5 days earlier. Two cases are too sparse after filtering. The ranks depend on processing. No blind p-value is assigned to the gap test.

[ingress.py](ingress.py) fits a clipped ramp and linear baseline per pre-gap series. The nominal five-day weighted result has 800 exponential four-hour block reweightings. The 2.5th–97.5th spacing percentiles are 1,007.247–1,007.325 days. These omit model choice. [localize.py](localize.py) fits raw image changes at each ramp timing with a fixed-width Gaussian plus plane. This is not calibrated astrometry. [history.py](history.py) converts half-depth times to approximate centers using the March shape and checks divisors. The historical and campaign tests were developed during exploration.

[Silhouette tests](silhouettes.py) convert I magnitudes to relative flux. They add a 0.002 flux floor in quadrature, integrate circular overlaps, use 40 annuli for the limb-darkened case and fit with two differential-evolution seeds. [Shared duration fits](sharedshape.py) use separate TESS baselines, amplitudes and phases with a common or free ingress length. The illustrative TESS scale is 2.5 electrons/s. The extra parameters and correlations make the weighted losses diagnostic only. The fits do not constrain dynamical masses.

## Trend panel

[more.py](more.py) excludes every previously queried target-sector pair in the earlier three logs. It uses the [same extraction](../depth/reduce_space.py) and fixed OGLE phases. Of 236 attempts, 14 failed scale or response checks and five had insufficient points. There are 36 distinct sectors in the 217 accepted products. Earlier TESS signs come from the extra sample in [trend.csv](../depth/trend.csv). [independent.py](independent.py) tests simple slopes, exposure-mode intercepts and camera/CCD intercepts, deleting each sector in turn.

[shared.py](shared.py) permutes dates within exposure groups together for all targets. It de-means times and responses within group and uses the weaker signed correlation between the two reductions per target. It averages the ten scores, and separately compares each with the panel maximum. The 100,000 panels include the observation. In the three-mode analysis, corrected tails are 0.00177 for LMC-29543 and 0.00831 for LMC-17863. Splitting the fastest exposures at sector 80 leaves no individually compelling result. Exchangeability within a mode is uncertain because date and campaign are correlated. The extra products do not form an independent observing mission.

## Reproduce

Use Linux with Python 3.12 and the repository [requirements](../../requirements.txt). Run from research/windows. The released tables support offline checks and graphics.

```bash
python verify.py
python atlas.py
```

For a fresh analysis use external absolute cache directories with several GB free. Network services, sectors and source catalogues change. Keep the released CSV files for comparison. Use a fresh clone if regenerating. A changed sector inventory can change trial indices. This release uses grid 3036 for the selected case. The archive hashes refer to FITS members returned by TESScut, which may regenerate headers.

```bash
set -e
export OG=/tmp/kepleris-ogle CUT=/tmp/kepleris-tess
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$OG" "$CUT"
(cd ../magellanic && g++ -std=c++17 -O3 unpack.cpp -lz -o "$OG/unpack" && python sources.py)
for x in census shortlist fields assess follow guarantee event earlier binary periods missed singles recover silhouettes; do python "$x.py"; done
for x in extract tess aliases fine short null subtract panels wide widecheck kernel ingress localize history sharedshape gaptest widegaps; do python "$x.py"; done
for x in more independent shared atlas; do python "$x.py"; done
```

Optional metadata and comparison queries use live services. The frame and missingness checks in pressure.py also use an ESA response cached by catalogs.py for its final Gaia step. If that endpoint is unavailable retain the released neighbours.csv.

```bash
for x in catalogs pressure lesson gaia_field literature context bibliography physical astrophysics aliases_prior; do python "$x.py"; done
python verify.py
```

The [SIMBAD query](context.csv) returned a known eclipsing binary and [eight references](bibliography.csv). The NASA Exoplanet Archive composite-planet cone query returned only column headers. Some VizieR, MAST catalogue and extended OpenAlex requests failed or were rate-limited. The [initial alias searches](prior.csv) do not establish priority. No independent OGLE-II counterpart, ASAS-SN light curve, or March 2024 TESS coverage was secured. Raw survey data are excluded.

Credit the Optical Gravitational Lensing Experiment, [Głowacki et al.](https://arxiv.org/abs/2503.15596), Graczyk et al. (2011), Pawlak et al. (2013) and the catalogue references in the OGLE READMEs. This work uses data from NASA’s TESS mission obtained from [MAST](https://mast.stsci.edu/tesscut/). TESS funding is provided by NASA’s Science Mission Directorate. This work uses [ESA Gaia data processed by DPAC](https://www.cosmos.esa.int/web/gaia-users/credits), the SIMBAD database operated at CDS, Strasbourg, and the NASA Exoplanet Archive operated by Caltech under contract with NASA.
