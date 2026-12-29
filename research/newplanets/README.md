# Testing for additional transits in 60 Kepler systems

**One target merits another look, Kepler-192.** A timing prediction made without five quarters of the light curve lands on nine usable dimmings in those quarters. Their mean is only 73 ± 23 parts per million (ppm). A separate search using the full light curve favors a different period. Across the survey, the same screening rule accepts 15 dimmings and 14 brightenings. Counting either the largest score or each harmonic as a new planet would be misleading.

The most useful results are a set of falsifiable times, an audit of which measurements support them, recovery rates for known planets and artificial transits, and a timing test that recovers a known exterior planet. **No new planet is established.** The follow-up labels A, B and C identify folds of the data. They are unrelated to official planet designations.

![Kepler-192 folded local flux and the contribution of each covered orbit](profiles192.svg)

## What survived the reserved quarters

The [internal protocol](PROTOCOL.md) fixes the initial test. We continued the [32-system study](../full/SURVEY.md) with a [list of 133 other stars](cohort.csv). We required at least three KOIs without a false-positive designation, largest reported planet radius below 8 Earth radii, minimum period above 0.7 d, host log g above 4, duty cycle above 0.78 and time span over 1,350 d. We processed the next 60 systems by increasing three-hour noise, through KIC 10978763. Archive failures interrupted the next system. **73 hosts lack a light-curve search here.** The timing analysis below uses the wider sample.

The [counts](counts.csv) cover 1,032 Kepler long-cadence FITS products and 3,486,213 finite quality-zero observations. After masking and detrending, 2,076,849 samples trained the search and 1,001,036 were held out in Q3, Q6, Q9, Q12 and Q15. The masks use published whole-mission positions of known transits. Pipeline processing also precedes the split. Only the additional periodic pattern was trained on the restricted quarters.

We tested 12,346,908 period rows, retaining [six dips](dips.csv) and [six rises](peaks.csv) per star. The [29 repeat flags](repeat.csv) occur on just six stars. A flag requires 12 training events and eight check events, mean depth divided by its event standard error of at least 5 and 3 respectively, and the same sign in aperture flux in both sets. The sign reversed search also includes real stellar variability. It measures a failure mode of the screen and gives no individual false-positive probability.

| KIC | Result of additional checks |
|---|---|
| 3541946 | The 1.120 and 2.241 d folds have related phases. Their check scores drop from 4.63 and 6.11 to −0.99 and 0.24 after subtracting two harmonics. |
| 4636578 | The 3.12337 d dip is 1.83 times a central circular duration. Four smooth harmonics fitted only outside the dip in training reduce the check depth from 50.4 ± 14.4 to 4.9 ± 14.5 ppm. |
| 5384713 | Both signs appear near several multiples of 0.381 d. The broad shapes and nearly repeated waveform argue against treating these as independent objects. |
| 8780959 | Peaks of both signs cluster around 2.26 and 2.43 d and their multiples. Some remain after smooth subtraction. The widths and alternating flux warrant a stellar variability check. |
| 9146018 | The only dip shorter than the estimated central circular duration. Its check score stays within 3.12–3.13 after one through eight tested harmonics. |
| 9471268 | The 1.823 d fold spans 3.67 central circular durations. Two harmonics reduce its check score from 4.46 to 0.69. |

See [binned profiles](folds.csv), [duration and catalog tests](veto.csv), [catalog neighbors](context.csv) and [held-out harmonic residuals](smooth.csv). A central circular chord is an approximate physical scale. Eccentricity, host misidentification or stellar-parameter errors can change it. Smooth subtraction is exploratory and can also remove some real transit signal. The four-harmonic model for 4636578 improves the weighted residual sum of squares outside the check windows by 128, compared with 13 for a constant.

## Kepler-192, KIC 9146018, TIC 158626833

The system is at RA 287.91791°, Dec +45.592869° (KOI-584). Known planets have periods of 6.47028, 9.92672 and 21.22349 d. No matching period was found within 60 arcsec in our KOI, DR25 threshold-crossing event (TCE), NASA planetary systems, TESS object of interest or Kepler eclipsing binary extracts. These are incomplete tests of priority. **A reported companion at 1.83 ± 0.05 arcsec and position angle 137 ± 1° is 4.10 ± 0.12 mag fainter in LP600.** Its light can enter the aperture. See the [separate pixel, catalog and dynamical analysis](../k192/README.md) and [ExoFOP entry](https://exofop.ipac.caltech.edu/tess/target.php?id=158626833). The host of any real dimming is unknown.

### A, the forecast

The third training peak predicted a 4.904 h window every **37.777574929 days** from BKJD 143.25865623. BKJD is BJD in the TDB time standard minus 2,454,833. Predicted times are epoch plus an integer times period. We saw 18 of 19 training events dimmer, 80.7 ± 14.0 ppm, then 9 of 9 dimmer, 72.9 ± 23.3 ppm. The aperture means are 70.7 and 73.6 ppm. Both flux products use the same photons.

A direct local linear fit without median detrending yields 73.4 ± 11.6 ppm across 28 events and 68.3 ± 10.7 ppm in aperture flux. In the reserved quarters it gives **8 of 9** positive, 69.7 ± 23.8 ppm. This misses the original score cut. Background, position correction and centroid means are each within 1.5 standard errors of zero. A wider mask using [196 published transit times](observed192.csv), including flagged times conservatively, changes little. See [per-event measurements](events192.csv), [alternative baselines](vet192.csv) and [auxiliary channels](aux192.csv).

At the same period, none of 1,920 [phase shifts](shift192.csv) with exactly 28 events beat A across all quarters. In the reserved data alone **186 of 5,135** equal-count shifts match or exceed it. The statistic here is mean local flank contrast times the square root of the usable count. Adjacent phases overlap. A [period and phase search](competition192.json) between 31 and 45 d with at least 22 events and no predicted centers within two window lengths of A found **124 dimming and 176 brightening trials** at least as strong among 1,670,819 eligible trials. We evaluated 2,801 periods, spaced trial epochs by one cadence and rounded the event centers to one eighth cadence. These are correlated trials.

### B and C, alternatives selected after the forecast

The strongest [nonoverlapping dimming](alternates192.csv) is B, initially 33.340 d and BKJD 128.970372. At that timing a line fitted to adjacent flux gives 110.6 ± 17.9 ppm across [30 events](eventsB.csv). Doubling the transit mask gives 117.5 ± 17.6 ppm. A cubic baseline gives 89.7 ± 18.2 ppm. At opposite phase we get 11.2 ± 21.7 ppm. A separate [single-cadence scan](all192.csv) of 476,372 period rows ranked B second and C fourth among dips. C starts at 37.768590168 d and BKJD 162.68978775. A brightening at 34.42 d had higher fast-folding score than any dip. B and C have no untouched Kepler quarters in this analysis.

The following [local fits](fits192.csv) use a trapezoid integrated over each exposure, 4% ingress and egress, and a separate slope and intercept per window within 0.6 d of center. The estimator includes partially covered windows and projects out the baseline. Quoted errors use [refits deleting one quarter at a time](delete192.csv). They are conditional on the chosen period neighborhood, event list and model. They omit the much larger ambiguity over which signal, if any, is real.

| Fold | Period (days) | Epoch (BKJD) | Duration (h) | Depth (ppm) | Dimmer windows |
|---|---:|---:|---:|---:|---:|
| A | 37.77770 ± 0.00025 | 143.256 ± 0.027 | 4.90 ± 1.41 | 85.5 ± 16.8 | 30/33 |
| B | 33.33925 ± 0.00073 | 128.990 ± 0.023 | 5.91 ± 0.57 | 92.3 ± 14.9 | 33/37 |
| C | 37.76888 ± 0.00015 | 162.685 ± 0.003 | 2.71 ± 0.11 | 129.3 ± 22.7 | 24/27 |

The plot uses the original fixed windows, so event counts can differ from the refits. [Subsets](partition192.csv) and [stress tests](stress192.csv) retain both successes and failures. The [aliases](aliases192.csv) of A illustrate ambiguity. At half the period the extra 21 windows average −34.9 ± 19.8 ppm, while at two thirds of the period 23 extra windows average +47.4 ± 18.3 ppm. A and C have similar periods but their epochs differ by about half an orbit. A [common-period fit](shared192.csv) with two free phases loses about 8.5 in squared white-noise score against separate periods. A common binary source, correlated variability and unrelated noise peaks remain possible.

## How unusual are these results?

### Testing the original forecast across the sample

The nine usable check events for A occupy only **four** of the five reserved quarters. We reversed the signs of the event depths in corrected and aperture flux together in every combination of the five check quarters. This preserves correlations within a quarter. Two of 32 assignments equal or exceed the observed corrected score, including the original assignment and the reversal of empty Q12. Even a perfect sign pattern here has a tail fraction of 1/16 under this model.

There were [68 dimming templates on 34 stars](holdout.csv) meeting training and coverage cuts before checking the held-out flux. We asked how often at least one star would reach A's score and pass the aperture sign check. Under independent quarter reversals per star the [conditional fraction](family.csv) is **76.4%**. Reversing the same quarters for every star gives **56.3%**. Both calculations include stars with coherent variability. Neither is a calibrated astrophysical false-alarm probability. The forecast warranted inspection but could not establish a planet.

### Applying the same longer-period search to all 60 stars

For each star we searched 7,001 periods from 31 through 45 d, every half cadence in epoch from BKJD 120 over one period, with subsequent centers rounded to the half-cadence grid. Durations were 5, 10 and 12 long cadences. We required at least 18 covered local windows. The [maxima](maxima.csv) summarize **4,608,829,662 correlated combinations** of star, period, phase and width. The same combinations served both signs. The model fits an exposure-integrated trapezoid and straight local baselines to quarter-normalized flux, with noise estimated from successive differences. Rounded scores rank templates. We recomputed the best of each sign per star without rounding.

At 33.340 d, BKJD 128.980589 and width 5.88 h, B scored 7.470 on the grid and 7.452 at exact times. We subtracted the median score across off-event phases and divided by their standard deviation, using 2,048 phase steps and excluding shifts within 0.75 d. B fell to **6.195**, behind four dips and five rises. Dropping the most influential event from each winner leaves B narrowly first, 5.823 against 5.818 for a rise on KIC 6508221 and 5.811 for a rise on Kepler-192 itself. Compare KIC 8644288, which falls from 13.54 to 2.17. [All 120 winners](rank.csv) include odd/even contrasts, robust alternatives, timing masks and a wider mask. Scores measure contrast relative to an assumed noise scale. They cannot be read as Gaussian detection significances.

We then repeated **the entire 31–45 d period and phase search** for 128 randomly chosen sign assignments to whole Kepler-192 quarters at the best 12-cadence width. None of the randomized dip maxima and one of the rise maxima reached 7.470. The [control table](wild192.csv) covers another 3,332,492,288 combinations. This diagnostic preserves the observing gaps and most short-term correlations. It conditions on a host, width and period band chosen after seeing the light curve. Quarter-wide reversals can disrupt genuine nonplanetary variability. A zero count among 128 draws sets only a coarse bound.

### Cadences excluded from the discovery analysis

We froze the three fitted ephemerides before analyzing previously omitted points. For B, 27 long-cadence samples over 18 events with only flags 128 or 8192 or both give 9.9 ± 64.2 ppm. Expanding the allowed flags to include rolling bands gives −10.3 ± 50.7 ppm. These [quality checks](extra192.csv) have low power and may have instrumental biases.

The [follow-up requests](followup.csv) yielded nine of twelve Kepler short-cadence months and one of four TESS two-minute sectors. Failed requests are listed explicitly. There are [340,334 clean Kepler samples and 18,136 TESS samples](coverage192.csv). The [fixed windows](audit_cadence192.csv) require at least 40% coverage and 15 points on each flank.

| Fold | Usable Kepler windows | Mean corrected depth ± event error (ppm) | Mean aperture depth (ppm) |
|---|---:|---:|---:|
| A | 4 | 60 ± 52 | 48 |
| B | 4 | 23 ± 32 | 39 |
| C | 5 | 113 ± 45 | 131 |
| Known b | 21 | 644 ± 24 | 659 |
| Known c | 8 | 489 ± 27 | 517 |
| Known d | 35 | 97 ± 15 | 98 |

Most short exposures contribute to the original long-cadence products. The [overlap audit](overlap192.csv) isolates core samples farther than 0.52 long cadences from any clean, unmasked long-cadence center. For B the 180 remaining samples give **−106 ± 77 ppm** using a fixed trapezoid and inverse white-variance weights. Even known c and d show weaker depths in this subset. Masking, shared baselines and the short time span limit this comparison. See [weighted subsamples](short192.csv) and [unweighted results](summary_cadence192.csv). TESS Sector 82 contains no usable A, B or C window under these cuts. No independent exposure sequence confirms a fold.

## How much did this search miss?

We reran detrending, training, peak selection, refinement and the reserved-quarter checks for each control. The first test unmasks the lowest catalog model signal-to-noise confirmed KOI between 0.8 and 40 d for each eligible star. A recovery must be among the six training dips, align to within half a duration near BKJD 800 and drift by less than one duration in 1,460 d.

| Control | Placements | Correct period and phase | Also passed the repeat cuts |
|---|---:|---:|---:|
| [Confirmed KOI](benchknown.csv) | 59 | 51 | 50 |
| [1 Earth radius](bench1.csv) | 58 | 24 | 19 |
| [1.5 Earth radii](bench1.5.csv) | 58 | 47 | 45 |
| [2 Earth radii](bench2.csv) | 58 | 52 | 52 |

The 174 artificial examples use **58 distinct placements**, each tested at three sizes. For each host we used the geometric mean period of the largest adjacent period ratio whose mean falls inside the search interval, a seeded random phase and the catalog stellar radius and mass. The trapezoid has 10% ingress and egress, 17 samples per exposure and a duration of 87% of a central circular transit, capped at 14% of the period then clipped to 2–14 cadences. We multiplied both flux products before detrending, neglecting dilution. Rank zero indicates a missed period. Its local test uses the true injected times for diagnosis and cannot count as a recovery. Real transit timing variations, pipeline attenuation and the deliberately narrow choices of orbit and phase prevent a population completeness interpretation.

## A separate check with transit times

![Relative timing phases and Kepler-82 c model residuals](timing82.svg)

We matched the 133-star cohort to [Holczer et al. (2016)](https://doi.org/10.26093/cds/vizier.22250009), obtaining 35,220 entries for 297 KOIs. Excluding timing flags, overlaps, outliers and invalid errors left 23,617 times. We examined adjacent pairs with at least 20 good times per planet and period ratios within 5.5% of the nearest first-order resonance j/(j−1), for j from 2 to 6. We required the beat period 1/|j/Pouter − (j−1)/Pinner| to lie between four outer orbits and 1,400 d. We fitted a line and sine/cosine pair at that fixed frequency, limiting individual weights and inflating formal uncertainties when the data scatter more than expected.

Of the [46 eligible pairs](timing.csv), all confirmed, nine of the ten with the strongest weaker-member signal have opposite timing phases. All ten improve late weighted errors for both planets compared with a linear fit trained before BKJD 1,100. The exception in phase is **Kepler-82 b/c** with cosine +0.441 at 1,010.5 d. This does not by itself imply another body.

The exterior planet **Kepler-82 f** is already known from [Freudenthal et al. (2019)](https://doi.org/10.1051/0004-6361/201935879). We asked if a simple model detected its period in [26 Kepler-82 c transit times](transit82.csv). A single additional sine gives an unstable [alias near 79.52 d](inference82.csv) whose residual permutation score [depends on the baseline](null82.json). Adding three harmonics of one trial exterior frequency and scanning 65–95 d every 0.01 d gives **75.68 d**, versus the published 75.732 d. [Deleting individual transits](aliases82.csv) gives 75.63–75.80 d, with jackknife scale 0.17 d. A quartic baseline gives 75.65 d. Sampling only once per inner orbit leaves other frequency aliases.

At fixed 75.732 d the [timing residual RMS](predict82.csv) falls from 22.66 to 5.88 min, from 26.70 to 9.24 min leaving out each transit, and from 36.90 to 15.14 min withholding seven successive blocks in turn. **Forward prediction deteriorates** from 73.39 to 122.77 min when predicting the final nine timings using the first 17. The exterior-period range and harmonics were explored with the known answer available. This recovery tests signal content and demonstrates the danger of extrapolating a flexible fit.

## Reproducing the measurements

The code uses the repository's Python dependencies and a C++17 compiler. The [original catalogs](catalogs.csv) and [auxiliary tables](references.csv) give exact query URLs and SHA-256 digests. Sources include the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [MAST Kepler](https://archive.stsci.edu/missions-and-data/kepler), [MAST TESS](https://archive.stsci.edu/missions-and-data/tess), Holczer et al. and the [Kirk et al. eclipsing binary catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/151/68). The [first 750](products0.csv) and [remaining 282](products1.csv) long-cadence receipts give exact filenames and hashes. The URL is the Kepler public S3 prefix followed by `lightcurves/`, the first four digits of the zero-padded KIC, the full nine-digit KIC directory and the filename.

From this directory, `python verify.py` checks the released tables and figures offline. For a full rerun use a fresh private cache and a working copy of the repository. Analysis scripts rewrite their output tables. The restore script limits downloads to the published sample. It verifies the byte digests of every FITS file. VizieR request timestamps and evolving catalogs alter metadata hashes between requests. The option below allows this metadata drift with a warning. Omit it to require exactly the original metadata bytes. A current catalog can yield different results. Preserve the original release for comparison.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
cache=$(mktemp -d)
python restore.py "$cache" --allow-metadata-change
g++ -std=c++17 -O3 -march=native -fPIC -shared ../full/fold.cpp -o "$cache/fold.so"
flags=(-std=c++17 -O3 -march=native -fPIC -shared -fopenmp-simd -fno-math-errno -ffinite-math-only -fno-signed-zeros)
g++ "${flags[@]}" fast.cpp -o "$cache/opt.so"
g++ "${flags[@]}" likelihood.cpp -o "$cache/likelihood.so"
for analysis in analyze speed holdout sensitivity audit192 compete all192 shape192 stress192 excluded192 cadence192 overlap192 vet smooth likelihood rank wild192 timing kepler82
do
    python "$analysis.py" "$cache"
done
python harmonics82.py
python figures.py
python verify.py
```

Use only a trusted cache. The intermediate Kepler-192 table is a local Python pickle. [Acquisition](acquire.py), [reference queries](context.py) and [follow-up discovery](retrieve192.py) are provided separately to document how products were selected. They can change the sample and manifests. The full replay above uses the original manifests instead.

### Implementation details

* Exclude every cumulative KOI within the larger of 0.055 d and 1.05 times its full duration on each side. Normalize each flux series by quarter, subtract a centered 1.5 d rolling median with at least 15 points and clip symmetrically at six times the robust noise scale. Compare the core mean to a baseline interpolated between flanks at 0.75–1.75 times the full duration on both sides. Require at least two points on each side and at least 45% core coverage with a minimum of two core points.
* Fast folding scans 18–1,000 pairs of cadences, about 0.74–40.9 d, and widths of 2, 3, 5, 8, 11 or 14 pairs up to one sixth of a period. Deduplicate peaks within 0.2% per sign. Refine on native timestamps using eighth-cadence phase bins, 31 cumulative drift values within ±0.15 d and nine widths of 2–14 individual cadences shorter than one fifth period.
* The initial hosts used the [original folding kernel](../full/fold.cpp). The [vectorized version](fast.cpp) uses integer counting weights. [The direct comparison](speed.py) reproduced all seven fields in all 207,657 training period rows of KIC 10982872 exactly on this machine. The shared-grid search uses a [separate double-precision kernel](likelihood.cpp). Platform, compiler and catalog changes can shift close rankings.
* In survey tables, sign +1 denotes dimming and −1 denotes brightening. Several depth columns are oriented toward the requested sign. In [rank.csv](rank.csv), depth, odd and even are sign-oriented. The timing-mask and wide-mask depths retain physical sign. All unlabelled periods, epochs and durations in the initial survey tables are in days. Depths are ppm. Quoted event errors use sample standard deviation divided by square root of event count unless labelled white-noise or jackknife. They ignore long-range correlations and selection.
