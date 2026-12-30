# Reproducing the long-transit search

Start in `research/longtransits`. The frozen tables and plots suffice for the [results](README.md) and [offline checks](verify.py). Rebuilding the full archive search requires Python 3.12, a C++17 compiler, several GB of disk space and network access. The reference run used Linux with the [pinned packages](requirements.txt) and one numerical thread. Run the checks without Python optimization so assertions execute.

```bash
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python verify.py
python algorithms.py
python chart.py
```

The first check reads only the release files. It independently refits the Kepler-100 window and checks the 42 published period inputs through sampled cases, cohort totals, signal signs, trial counts, GP comparisons, controls, aliases, conditional fits and figure XML. The second compiles the native filter in a temporary directory. It compares integrated profiles against ordinary least squares on gapped synthetic data and reverses held-out measurements to check the training scores.

## Archive replay

Use a working copy. The scripts below replace their own generated tables. Put the cache outside the repository. Set `C` to an existing archive directory only if you have the matching catalog files. By default it follows `LT`.

```bash
export LT="$HOME/kepler-long-cache"
python restore.py
python restore.py --audit-only
python scan.py
python contrast.py
python edgepairs.py
python benchmark.py
python freeze.py
python stress.py
python field.py
python revisit.py
python noise.py
python conditional.py
python ancillary.py
python centroid.py
python momentum.py
python windows.py
python visibility.py
python dossier.py
python chart.py
python verify.py
```

[Restore](restore.py) checks the [eight catalog and manifest hashes](sources.csv) and every FITS digest in [chunk 0](files_0.csv), [chunk 1](files_1.csv) and [chunk 2](files_2.csv). Dynamic catalog snapshots can change. Use `--allow-drift` only for a new experiment in a fresh cache, and record the changes. Different input catalogs can change the results and fail the frozen verification tests. Any changed light-curve file stops restoration. Rerunning resumes missing downloads. Host-level receipts and intermediate scan, benchmark and challenge files stay in the cache. Avoid reusing intermediates after changing code.

Run `python gaia199.py` for the optional [Gaia field check](gaia199.py). The optional [sector calculation](sector.py) needs the archived sector response and cutouts listed in [sector sources](sector_sources.csv). It uses only reference times and flags. The literature check can be repeated with `python papers.py` and the Poppler utility `pdftotext`. Both checks can change as upstream products are revised. The scripts `acquire.py`, `extra.py`, `tess.py`, `external.py`, `literature.py` and `detail.py` document the broader acquisition attempts. Use them in separate working copies for extensions. Optional downloads are outside the frozen main sample.

A second run from a fresh scan cache reproduced all 148 hosts’ native search, morphology and paired-edge result files byte for byte. The benchmark replay recomputed both injection panels on KIC 8478994, 6278762, 9002278, 4735826, 6521045, 11192998 and 8874090, with the same outputs. It reused the other injection receipts. The numerical check suite is independent of those caches.

## Selection and spacecraft time

The public NASA cumulative KOI table is grouped by Kepler ID after dropping false-positive dispositions. Keep at least two entries, maximum catalog planet radius below 8 Earth radii, minimum period above 0.7 d, DR25 duty cycle above 0.78, span above 1,350 d and log g above 4. Of 481 eligible systems, 92 were already available from earlier studies. Rank the rest by 12 h robust RMS CDPP times squared median KOI stellar radius divided by the square root of multiplicity minus one. The initial queue had 215 additional hosts. Archive interruptions stopped retrieval after 56 complete new hosts. Exclude all incomplete sets, including the partial retrieval for KIC 5966154. Prioritize reproducibility over repeating a live catalog selection by using [the cohort](cohort.csv).

Use SAP and PDCSAP at finite times with SAP_QUALITY equal to zero, normalize each quarter by its median and convert fractional changes to parts per million. Mask all cumulative KOIs on each target, including the false-positive entries, within the larger of 0.050 d and 0.94 times the full reported duration on each side of linear predictions. Also mask available Holczer et al. measured epochs with positive timing uncertainty, no outlier or overlap flag, and no starred O−C flag. Their time convention gives BKJD = tn + 67 + (O−C)/1440 for offsets in minutes. All masks use previously analyzed Kepler data. Split segments at BKJD 1090 and quarter boundaries before fitting.

## Detection and controls

[Native code](events.cpp) and [search driver](scan.py) use a BKJD grid from 130 to just under 1592 in steps of 0.02043365 d. A common grid facilitates recurrence tests. Each fit uses the observed barycentric times.

- Integrate a unit trapezoid with 10% linear ingress and egress over each long cadence. Try 8, 13, 20, 30 and 44 cadence durations. Project both the template and flux against a quadratic over ±1.8 durations. The depth is minus the residual template–flux inner product divided by residual template norm squared. Positive depth denotes a dimming.
- For a width of K cadences, require at least 1.85 K valid samples, at least 0.55 K in the central duration, at least 0.40 K on each side beyond 0.67 durations, and projected information at least 0.10 K. Scale the formal uncertainty by 1.4826 times the MAD of consecutive flux differences divided by √2, then inflate it by the larger of unity and the robust scatter of the normalized filter scores for that width and segment.
- Seed both signs at normalized score 2.9. Separate peaks by at least the larger of 16 samples and one width. Keep 12 single events per host and sign, separated by at least one day. [Initial flags](singles.csv) require score 8. [Threshold counts](counts.csv) show sensitivity to that choice. The [coincidence table](neighbors.csv) uses retained peaks within 0.5 d.
- For each same-width seed pair, divide the time difference by every integer producing a 40–1,350 d period. Sample predicted epochs on the nearest grid point, skipping unavailable measurements. With inverse errors w and signed scores z, the combined score is Σ(wz)/√Σ(w²). Require two training measurements. Rank by the smaller of the total and the score after removing the largest individual z plus 2.5. Retain up to ten per width and five per host, sign and data split, suppressing periods closer than approximately 0.2%. [Saved clocks](clocks.csv) include every winner and rows with training score at least 10 or later score at least 2.5. [Totals](clock_counts.csv) include all top-five solutions.
- Trial counts include correlated alternatives and both full and training-only fits. The later segment tests predictions chosen before using its flux in the time-split search. Full-data exploration has no external test set. The [opposing-edge check](edgepairs.py) compares adjacent four-sample averages in both flux channels, accepting quality 0 or 8192. It seeks two opposite steps 8–44 cadences apart. The score is the minimum of four signed, quarter-MAD-scaled edge estimates. The [maxima](jumps.csv) include only scores of at least 2.45.

### Exploratory morphology checks

[Shape tests](morphology.py) use an alternative baseline outside 0.58 durations and within 2.25 durations. Require central coverage, both halves dimmer, reasonable agreement with aperture flux, persistence after trimming the two strongest central measurements, flat immediate shoulders, agreement with a linear fit and local regression statistic at least 4.5. The code specifies all relative thresholds. [Contrast fits](contrast.py) vary the center and width against free-sign jumps and four exponential recoveries. With N samples, require N log(RSS_jump/RSS_box) ≥ 10 in PDCSAP and above zero in SAP, and aperture depth between 0.5 and 1.5 times the corrected value. The precise secondary cuts were developed during inspection. The matched inverted controls do not remove tuning bias.

[Noise modeling](noise.py) trains either an exponential or Matérn-3/2 kernel plus white noise on every other usable sample within five days, omitting the central ±0.79 template widths. We maximize the Gaussian likelihood with a linear mean and bounded noise amplitude. We whiten a separate local fit over ±2.4 widths, project out intercept and slope, then search 15 centers, 11 widths and three ingress fractions. Compare to a free-sign step or step with exponential decay. The improvement in χ² is the difference of squared local scores. This is a fitted contrast with unequal model searches. Kernel fitting and the local likelihood share shoulder data.

[Field models](field.py) match spacecraft cadence numbers, express each comparison star in units of its own robust scatter, clip to ±5 and use leading components of the aligned comparison array. The target is excluded. Baseline uncertainties use a six-cadence residual block sandwich, conditional on the selected time. [Centroid checks](centroid.py) use a quadratic plus the signal and variants for position and background. Controls move the template by 0.33 durations along the same quarter or observing season and omit the event vicinity. A clipped covariance defines the two-dimensional distance. The resulting fractions use overlapping placements. The east and north values are hypothetical arcsecond offsets from a simple blended photocenter model, highly sensitive to systematic errors. The reference fits do not establish an astrophysical localization.

The [desaturation comparison](momentum.py) identifies every finite time with quality bit 32 in the Kepler-100 files. Around each, center a 30-cadence trapezoid at the delay observed for cadence 13721. Fit a quadratic over ±1.8 widths with quality-zero samples outside known transits. Require 17 central samples and 12 on each shoulder beyond 0.7 durations. In the sensitivity test at the selected epoch only, relax these limits and remove additional time around the desaturation.

## Injections

[The main benchmark](benchmark.py) draws one log-uniform period from 400 to 1,600 d, one uniform phase and one impact parameter uniform from 0 to 0.8 per system. Random seed is 621010 + KIC. All four radii share that geometry. The signal follows a circular projected chord, a small-planet approximation with linear limb darkening 0.58 and eleven sub-exposures. Inject before computing the filter noise, after extraction and pipeline correction, into both flux channels. A retained single matches within 0.38 injected durations. A paired solution also requires fractional period agreement within 0.00065. The quarter-cycle shifted check counts chance coincidences. `cover` counts exact nominal centers with any valid width. Peak optimization can recover a nearby grid point even when that center is absent. The 67 known-object tests unmask the longest-period eligible KOI above or at 30 d, including 11 below the paired search floor. These checks add 102,484,529 pair trials.

[The separate challenge](stress.py) draws one center per star with a usable 30-cadence filter, using seed 910110 + KIC. Inject a limb-darkened chord, a rectangular fault, an exponential recovery with one-width decay time, a triangle, and a fast positive flare with four times the nominal amplitude. The common scale is ten times the local formal depth error. Count a selected dip within 0.85 d, allowing a flare to generate a neighboring false dip. These stylized injections test the rejection rules. They cannot calibrate the astrophysical occurrence or detector-failure rate.

## Conditional transit calculation

[The integration](conditional.py) uses 8,388,608 scrambled Sobol draws, with a half-size convergence check. For a putative transit on Kepler-100, fix R★ = 1.474 R☉ and M★ = 1.05 M☉. The center lies within ±0.08 d of BKJD 389.3235, duration is log-uniform over 9–21 h, radius ratio k is log-uniform over 0.006–0.05 and b is uniform over 0–0.995. Evaluate a straight projected chord with eleven sub-exposures and approximate partial-disc overlap. The linear limb coefficient is 0.58. The model omits limb, stellar-density, dilution and orbital-timing uncertainty.

At constant projected speed, H ≈ P R★ √((1+k)²−b²)/(π a g), with g = (1+e sin ω)/√(1−e²) and a from Kepler's third law. Thus d log P = 3 d log H at fixed geometry. We use circular orbits or an illustrative post-transit-selection prior uniform in e from 0 to 0.45 and uniform in ω. Filter periods to 40–10,000 d, optionally truncate at 3,000 d or multiply weights by 1/P. Disallow all other predicted contacts within half an exposure of any unmasked cadence. This is deliberately stricter than a detectability model. Use the frozen local GP covariance and likelihood with a projected linear baseline. Effective sample size is 1/Σw² for normalized weights. These are conditional sensitivity calculations, with no model odds for a planet.

## Literature and gap arithmetic

[Search results](discovery.csv) record successful OpenAlex queries. [Paper hashes](papers.csv) cover [Foreman-Mackey et al.](https://arxiv.org/abs/1607.08237), [Herman et al.](https://arxiv.org/abs/1901.01974), [Hansen & Dittmann](https://arxiv.org/abs/2608.23425) and [Ulmer-Moll et al.](https://arxiv.org/abs/2604.09254). [Literal ID matches](mentions.csv) concern the original eligible pool. The search misses many references by design.

Use [quarter filenames](extra.csv) to identify target coverage and select the [three nearest compatible comparison systems](proxies.csv). File hashes are blank where products were unavailable. One isolated Kepler-1811 quarter arrived and was excluded because the target series was incomplete. For each exposure at t, expand it by half the assumed transit duration plus half an integration. Divide the resulting endpoints relative to the reported epoch by each nonzero cycle count, reversing inequalities for negative counts. Subtract these forbidden intervals from 100–1,300 d. The [calculation](windows.py) repeats with other contact widths and two quality policies. For simultaneous contact tests, [vary](visibility.py) epoch, period and duration across three values each. The stated period ranges are tested as intervals and the 27 corners and midpoints are stress tests, without probability weights. The 333.025 d case was introduced here to explore sensitivity to flagged data.

The 515.903 d TESS forecast uses BTJD = BKJD − 2167, a simple range of ±(0.02 + 0.1 × cycle) d and the target’s [MAST sector footprint](extra_sources.csv). Timestamps and quality flags for another field come from the existing Kepler-192 cutouts. Detector-dependent coverage, barycentric corrections and usable target precision may differ.

The Kepler-199 [field check](gaia199.py) uses Gaia DR3 positions without proper-motion propagation and a 0.5 arcsec matching radius against DR25. A KIC value of 0 means no match. For a neighbor with G-band flux ratio f and relative aperture throughput α, the required eclipse depth is (2.74 / (109.1 × 0.927))² × (1+αf)/(αf). This ignores other sources, bandpass differences and measurement error. The three columns use throughput ratios of 1, 0.1 and 0.01. The 1.54721 d comparison uses the nearest linear DR25 epoch without fitting any parameters.
