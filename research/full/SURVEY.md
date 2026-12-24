# A search for additional transits in 32 Kepler systems

**No new planet candidate clears the evidence threshold.** A shallow repeated dip at KIC 6196457 merits a check with new data. Its score is comparable to the strongest upward excursions returned when we search the same stars with the flux sign reversed. That comparison limits how much weight we can place on the apparent repeat.

## Observations and search

Start with the DR25 stellar sample and NASA cumulative Kepler Objects of Interest (KOI) table. Retain hosts with at least three entries other than false positives, maximum reported radius below eight Earth radii, shortest period above 0.7 day, duty cycle above 0.78, baseline above 1,350 days and log g above 4. Of 165 such hosts, take the 32 with lowest reported three-hour CDPP, a measure of photometric noise. The [product ledger](systems.csv) contains **569 previously unused Kepler quarter curves**. The host selection deliberately favours quiet, previously studied systems.

Remove quality flags, invalid flux and all catalogue events with known ephemerides. Each masked half-width is the larger of 0.055 day or 1.05 times the listed full duration. This can leave transit timing variations and can obscure companions near resonances. Centre a 1.5-day running median within each quarter, require at least 15 samples and discard corrected outliers at six scaled median absolute deviations. This leaves 1,537,100 samples.

The [C++ fast-folding implementation](fold.cpp) sums flux and coverage on a 0.02043365-day grid. For each base length from 25 through 1,566 samples, pad to a power-of-two number of rows, combine shifted rows recursively and search box widths of 2, 3, 5, 8, 11 and 14 samples, up to one-sixth of a cycle. Require 35% of ideal sampling in the box. Positive score measures a deficit in normalized residuals divided by the square root of the in-box count. A separate score tests brightenings. The search covers approximately 0.51–32 days. Padding, rounding, repeated frequencies, stellar noise and correlated trials prevent interpretation as independent Gaussian tests.

The first pass tested 13,762,496 trial periods. Retain ten separated local maxima per sign per star. At the original timestamps compare in-event means to flanks 0.8–1.8 durations away and form one depth per covered cycle. Rank the 320 dips and 320 inverted controls by mean depth divided by its event-level standard error. This is distinct from the initial folding score. All [640 records](peaks.csv) include the aperture measurement, odd–even diagnostic, early and late estimates and fraction with the expected sign.

| KIC | Trial days | Depth ± event SE (ppm) | Strict windows | Decision |
|---|---:|---:|---:|---|
| 6196457 | 21.40466 | 27.6 ± 5.2 | 43 | Retain for targeted testing only |
| 6442340 | 29.76178 | 58.2 ± 10.3 | 39 | Randomized controls reach similar strength |
| 9590976 | 23.78607 | 41.3 ± 8.4 | 35 | Broad window and comparable reversed signals |
| 5185897 | 9.00911 | 30.1 ± 6.7 | 123 | Early and late depths differ |
| 9892816 | 5.93314 | 22.6 ± 5.0 | 121 | Comparable reversed signals |

These [stricter measurements](checks.csv) require points on both sides and fit a local line. The strongest reversed example, KIC 7582689, yields a **brightening** of 56.0 ± 10.8 ppm over 29 windows using the same checks. The primary rankings peak at 6.215 for dips and 6.001 for inverted fits. Three detrending windows and a local Astropy Box Least Squares refit of the five leaders of each sign reuse the discovery sample.

For **Kepler-92 (KIC 6196457)** the catalogue contains periods near 13.749, 26.723 and 49.357 days. At the exploratory epoch BKJD 138.27381 and period 21.40466 days, 35 of 43 strict windows have the correct depth sign. A local box refit favours 21.40394 days. Median filters of 0.7, 1.5 and 3 days give strict means of 25.3, 27.6 and 27.3 ppm. These estimates share the same photons and were chosen after searching millions of periods.

We also reran the complete folding search on each of the two leaders with [16 random quarter sign patterns](shuffle.csv) per star, preserving noise within each quarter. For KIC 6196457, no draw equalled the original ratio in either direction. For KIC 6442340, both directions yielded at least one exceedance. Even zero exceedances gives only 1/17 with a plus-one correction for one direction. These were selected stars and the draws assume sign symmetry. Neither absence from DR25 triggers at that period nor a low count in this small simulation demonstrates a new object.

An additional [0.6-day capped search](quick.csv) used 1,471,073 samples and 13,759,808 trials on the same systems. Its largest ratios were 6.461 for a dip on KIC 8292840 and 6.445 for an inverted fit on KIC 7673841. Neither of the two earlier leading periods ranked among the ten selected dips on its own star in this pass. The shorter window can suppress long transit signals. These two searches are correlated and their trials must not be counted as distinct observations.

## Can the method recover real planets?

For each host, expose one confirmed KOI at a time and leave the others masked. The first series uses the highest NASA model signal-to-noise entry in 0.52–31.9 days. One system had no qualifying control. A hit requires the highest-scoring dip to have a period within 1% of the catalogue value. A stricter test also requires its first predicted transit centre to lie within half the catalogue duration after matching cycles.

| Processing | Period | Period and phase |
|---|---:|---:|
| [1.5 days, remove extreme points](controls.csv) | 29/31 | 28/31 |
| [1.5 days, cap extreme points](capped.csv) | 30/31 | 30/31 |
| [0.6 day, cap extreme points](short.csv) | 30/31 | 30/31 |
| [Choose higher capped score](combined.csv) | 31/31 | 31/31 |

Capping replaces extreme corrected residuals with ±5.99 scatter units before the six-unit cut. The first method misses Kepler-450 b and Kepler-1130 b, and places Kepler-102 e outside the phase tolerance. Capping preserves deep transits. The shorter filter retrieves Kepler-1130 b but selects twice the period for Kepler-444 d. We inspected these results before choosing the two-filter rule. Its perfect first-series result is a development score.

## Transfer test on other planets

We [fixed the decision rule](PROTOCOL.md) before extracting the second control set. For each of the 30 systems with a second qualifying entry, we unmasked that entry alone. The [combined model](combined2.csv) recovered **27 of 30** by period and phase. The [1.5-day filter](capped2.csv) recovered 27 and the [short filter](short2.csv) recovered 28. The shorter filter performed best here, but this small comparison cannot establish general superiority. Both tests use the same host observations and catalogue masks. The high success rate on these selected systems does not describe a blind field survey.

| Combined-rule miss | Fixed-epoch depth (ppm) | Half-cycle control (ppm) | Interpretation |
|---|---:|---:|---|
| Kepler-131 c | 49.0 ± 7.1 | 3.7 ± 6.0 | The short filter found the period. The combined score favoured a different signal. |
| Kepler-1130 c | 52.1 ± 3.7 | −1.7 ± 4.2 | The short filter again recovered it. |
| Kepler-37 b | 14.7 ± 3.4 | −3.8 ± 4.4 | Both searches missed this 12.2 ppm catalogue signal. |

These [forced measurements](misses.csv) use the published period, time and duration with a trapezoid, local line and 1.5-day capped preprocessing. They do not change the search score. Errors use the event scatter. Averaging Kepler-37 b over 17 quarters instead gives 13.6 ± 2.9 ppm. A useful next algorithm test would rank peaks by repeatability between observing segments before combining filters. Use untouched systems for that test.


## Three apparent signals traced to nearby binaries

For the earlier catalogue outliers we acquired two Kepler pixel files per star. In each binary cycle compare flux near published phase zero (±0.08 cycle) with both quadratures (±0.08 around 0.25 and 0.75). Take the signed mean deficit and compute a centroid using pixels with median flux above 1% of the brightest. Use the FITS sky projection and [published neighbouring positions](../catalog.md).

| Target KIC | Binary KIC | Deficit to target, pixels Q2 / Q11 | Deficit to binary, pixels Q2 / Q11 |
|---|---|---:|---:|
| 7879404 | 7879399 | 0.841 / 0.827 | 0.152 / 0.165 |
| 7432476 | 7432479 | 1.000 / 0.920 | 0.124 / 0.154 |
| 8906045 | 8906039 | 0.765 / 0.732 | 0.241 / 0.271 |

All six measurements favour the known neighbours. This supports rejecting the three source assignments. The centroid can be biased by incomplete pixel stamps, crowding and the chosen mask. The bootstrap radii in [pixels.csv](pixels.csv) measure scatter over 1,000 resampled events and omit those systematic errors. KIC 8916492 gives large and inconsistent displacements on a saturated source. We withhold a specific attribution there. Narrow transit windows for that target and Kepler-1517 use per-pixel quadratic flanks instead of quadrature phases.

[Reproduce the study](RUN.md) · [Kepler-1517 follow-up](README.md)

## A wider contamination check

We compared all **34,032 DR25 threshold-crossing events** to [Kirk et al. 2016](https://doi.org/10.26093/cds/vizier.51510068). Of 2,874 usable binary rows, some refer to the same KIC. We excluded identical target IDs, used a 60-arcsecond radius and found 1,989 spatial pairs. We tested trigger periods at 0.5, 1, 2, 3 or 4 times each binary period. The relative tolerance was below 0.1%, with cumulative drift at most 0.04 cycles over 1,400 days. For 651 period matches we checked the two reference epochs modulo the shorter period, allowing half the reported trigger duration plus 0.02043 day, capped at 0.06 cycle.

The [511 surviving pairs](neighbours.csv) span 482 targets and 400 binary IDs. Of these, 432 pairs have at least one same-target KOI within 0.1% of the trigger period. All those KOI matches have false-positive dispositions. The other 79 pairs lack such a KOI match. An absent entry says nothing about novelty. A −1 in the archive signal-to-noise column is a sentinel, not a physical measurement.

![Separation distribution and positional evidence for four binary associations](matches.svg)

In [10,000 conditional trials](coincidence.json) shifting each binary's reference epoch uniformly over its cycle while holding sky and period matches fixed, the mean was 43.3 pairs and the maximum 78. Period and phase agreement is widespread. Some targets share detector pixels, some catalogue entries may duplicate a physical source, and the catalogues draw on overlapping Kepler observations. The experiment cannot infer which object supplies the light. These are **contamination warnings**, not 511 discoveries.

### Checking four additional sources against images

Among the 79 unmatched pairs we selected all with 1:1 periods below four days, separation under 18 arcseconds and model signal-to-noise above ten. We initially inspected Q2 and Q11 and then expanded to Q9–12 to cover detector orientations. Of [40 requested pixel files](pairs_files.csv), 34 were available. Six archive slots returned 404. The original star and neighbour sometimes share measured pixels, so the two cutouts do not constitute independent observations.

| Trigger target | Known binary | Target cutouts closer to binary | Binary cutouts closer to binary |
|---|---|---:|---:|
| KIC 5636648 | 5636642 | 5/5 | 3/3 |
| KIC 3114661 | 3114667 | 5/5 | 3/3 |
| KIC 3446451 | 3547315 | 4/5 | 4/4 |
| KIC 7025526 | 7025540 | 5/5 | 4/4 |

Subtract central flux (within 0.045 phase) from the average of two shoulders at 0.11–0.21 cycles on either side. Use quality-zero finite samples and at least two points per region. Average the signed deficits across cycles, compare the centroid to both sky coordinates and repeat at 0.1% and 1% median-pixel thresholds. **33 of 34 cutouts favour the known binary at both thresholds.** The exception, KIC 3446451 in Q2, has a 95% bootstrap scatter radius near 2.5 pixels, larger than the measured distance to either source. [All centroids and sensitivities](pair_pixels.csv) are included.

These measurements support four additional cases of contamination. A difference centroid can be biased by an incomplete stamp and is particularly unstable for weak integrated deficits. Check full pixel-response fits and catalogue cross-identifications before reassigning any signal. No claim is made that previous vetting teams missed these cases.
