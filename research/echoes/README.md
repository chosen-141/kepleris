# Two Kepler apertures, one eclipsing star

**We located 21 shared signals within 0.26″ of Gaia sources, using Kepler difference-image positions alone.** Seven of these stars have Gaia DR3 eclipse solutions. In every case the faintest usable Gaia G observation landed in a window predicted by Kepler. Three Gaia periods disagree with those predictions. The strongest case for review is Gaia DR3 2102116462505150336 near KIC 5866104. The eclipses favor the known 36.98-day Kepler binary over the cataloged 3.80-day clock.

These are cross-survey counterpart and clock checks on known signals. The survey was exploratory. Published contamination studies, individual catalog revisions or associations may predate this analysis. We have neither discovered seven new binaries nor made any changes to external catalogs.

![Positions, eclipse windows and independent comparisons](clocks.svg)

**A** shows distances from the paired Kepler prediction to the nearest and second-nearest Gaia objects. **B** marks the faintest accepted Gaia visit in each field. Pale bars show the eclipse windows, orange points denote discrepant periods and green points denote period agreements. The narrowest window lies behind its point. **C** zooms in on the secondary eclipse of the 36.98-day system. **D** overlays separate Gaia and ZTF measurements at a common Kepler ephemeris.

## The seven checks

| Kepler alerts on KICs | Gaia DR3 source | Gaia days | Kepler trial days | G visits in windows / clean | Interpretation |
|---|---|---:|---:|---:|---|
| 3245661, 3245638 | 2052074630320868864 | 0.70880 | 0.708805 | 21 / 49 | Matches the short clock of a known eclipsing system. Twice the period is also represented. |
| 5308419, 5308387 | 2075040507634500096 | 0.99954 | 1.24146 | 1 / 36 | Both apertures favor events every 0.62073 days. Full orbital period remains ambiguous. |
| 5467102, 5467126 | 2076743238839505792 | 2.84582 | 2.84576 | 9 / 45 | Strong independent Gaia and ZTF confirmation at the displaced position. |
| 5866104, 5866099 | 2102116462505150336 | 3.80276 | 36.9772 | 3 / 36 | Both faintest visits match the predicted secondary. Priority for independent period review. |
| 10743600, 10743597 | 2086654094910430848 | 0.81701 | 0.817009 | 10 / 36 | Period agreement but relatively weak epoch agreement. |
| 11455484, 11455491 | 2129761101110003200 | 0.84954 | 6.14281 | 2 / 35 | One deep Gaia event. [Dedicated analysis](../thirdclock/README.md). |
| 12062660, 12062667 | 2136113843070346368 | 2.92908 | 2.92930 | 6 / 39 | Period agreement, with some phase drift. |

[All source IDs, coordinates and separations](matches.csv) · [Kepler epochs and widths](alerts.csv) · [Individual visits](visits.csv) · [Extreme measurements and flags](extrema.csv) · [VSX records](vsx.csv)

### The testable discrepancy near KIC 5866104

At RA 288.445514°, Dec +41.172599°, the nearest source lies 0.052″ from the paired prediction. The next is 7.19″ away. The older [Kirk binary catalog](https://doi.org/10.3847/0004-6256/151/3/68) already gives periods of about 36.98 days at both Kepler identifiers. DR25 supplies a primary epoch of BKJD 133.623 and secondary epoch 160.684. Their phase separation is 0.73183. Gaia’s faintest accepted visits occurred at BKJD 2231.33961 and 2638.13277, respectively 1.62 and 0.57 hours before the predicted secondary centers, within an 11.78-hour event. Those visits are eleven Kepler orbits apart.

With the fixed waveform statistic, only 13 of 5,000 common shifts including the nominal one scored as high. Removing the faintest observation gives 28 of 5,000. The Kepler Q11 and Q13 reanalysis recovers three primary and six secondary events. A free-phase, fixed-duration box at the Kepler period gives 88,399 ppm loss versus 3,020 ppm at the Gaia period. Longer periods allow a smaller duty cycle, so these depths are descriptive. We favor an alias in the sparse Gaia solution. Another variable within the image cannot be excluded.

**Physical check.** Solving the mean-anomaly difference between opposite, central conjunctions and assuming equal chord lengths gives eccentricity about 0.50 for the measured duration ratio 2.11. Varying that ratio from 1 to 2.5 gives 0.37–0.55 in the [illustrative calculation](eccentric.csv). This calculation uses pipeline widths, approximate transverse speeds and an edge-on geometry. It is an explanation for the unequal spacing, not an orbital fit or confidence interval.

### A second discrepancy with an unresolved factor of two

The position near KIC 5308419 is RA 299.507704°, Dec +40.474904°. The six Kepler quarters of that target give about 89 ppm at 1.24146 d and 16 ppm at 0.99954 d in a [free-phase comparison](blind.csv). The three available quarters of 5308387 give 75 versus 17 ppm. Both the original aperture series and the corrected series favor Kepler’s clock. At BKJD 2188.600851 the faintest clean Gaia point falls in the alternate eclipse. Including rejected points puts three of the four faintest visits inside the predicted windows. Only one remains in the clean sample. Deleting that one destroys the apparent agreement.

Over 321 paired events on 5308419 the alternating depths differ by 26.5 ± 10.2 ppm in corrected flux. In 100,000 [sign reversals](parity.csv) grouped by ten cycles, 2.34% were as extreme, but the whole-quarter test gives 21.9%. The second aperture gives just 4.9 ± 16.7 ppm on 169 pairs. Continue to test both 0.62073 d and 1.24146 d. The signal is repeated in two apertures sharing the same sky and observing times.

### Recovery outside both Kepler target positions

Gaia DR3 2076743238839505792 at RA 296.675325°, Dec +40.649978° lies 0.112″ from the Kepler prediction. The 2.84576 d entry KID 05467113 in our VSX cone has coordinates about 8.3″ away. In [five ZTF series](ztf.csv) within 0.09″ of the predicted star, 273 observations pass the quality criteria. In-eclipse measurements average 0.49–0.63 mag fainter in g and 0.28–0.31 mag in r relative to the out-of-window medians. Gaia independently records a roughly one-magnitude primary. Different phase sampling affects these means. They do not directly measure a temperature. Check the identifier separately from the position. [Abdul-Masih et al. (2016)](https://arxiv.org/abs/1602.05932) studied false-positive binaries and re-extractions and is a direct prior-work lead for this field. [Additional literature results](history.csv) include the relevant KIC strings.

## Selection, controls and limits

1. We searched 34,032 DR25 threshold crossings, requiring at least six events, duration below one day and period in [0.5,100) d. That left 19,050 alerts across 11,566 Kepler targets. We compared 9,466 cross-target alert pairs within 100″ at nine period ratios. The epoch mismatch at mid-mission modulo the common subperiod and the 1,460-day drift each had to fall below a quarter of the summed durations, bounded to 20–144 minutes. [1,357 pairs](pairs.csv) passed. Rounded DR25 periods can miss real matches.
2. For 29 rows both formal difference-image errors were positive and below 0.5″, the implied positions agreed within 0.8″, and both were over 1.5″ from their respective targets. Taking the first row per ordered KIC pair in the released order gives 21 directions. We averaged the sky positions without using Gaia. [Locations](locations.csv) are at median separation 0.112″ from the nearest DR3 star. In 20,000 simultaneous [control trials](spatial.json), shifting each prediction independently by 2–10″ uniformly in area gave a mean 0.073 matches within 0.3″ and at most three. Real stars need not be spatially uniform. These controls do not model common instrumental bias.
3. Gaia times are converted from JD−2455197.5 to BKJD by adding 364.5. The clean sample requires finite G, zero noisy flag and no variability rejection. The primary period and duration come from the deeper target’s strongest commensurate alert at that period. If two such alerts exist we use their epoch separation. Otherwise the alternate window is half a cycle later. This rule applies to all seven [comparisons](gaia.csv).
4. For unrelated phases, the windows cover an expected 1.31 of seven faintest points. Uniform independent shifts give a conditional probability of 8.2 × 10⁻⁷ for seven of seven. Halving widths retains six. The [joint statistic](joint.csv) was developed after inspecting individual systems. It tests the ensemble association conditional on the selection, not discovery significance or the probability that any given catalog is wrong. A second statistic sums the product of centered magnitudes with the larger of two Gaussians of width 0.3 times each duration. [Shifts](gaia.csv) also test ranks and replacement of the faintest point by the median.
5. In [12 Kepler products](photometry.csv) we took quality-zero data and divided by a 79-point running median. We measured [local event losses](depths.csv) in both reductions with linear interpolation from flanks 0.76–1.55 durations away. The 5308419 field uses 0.075 day for both windows. [Held-out profiles](holdout.csv) are coarse medians in 80 phase bins, which dilute narrow events. Several held-out scores are negative. The free-phase box uses 3,000 phase cells and one duration per field. ZTF times use HJD minus 2454833 as an approximation at hour resolution. We require zero flags and positive magnitude errors below 0.2. Sparse or missing external data limit the field sample.

## Reproduce

Use the repository dependencies from this directory. The [frozen manifest](sources.csv) records the returned photometry and catalogs. Additional [OpenAlex searches](searches.csv) and VSX cones are incomplete. A blank entry is not evidence of novelty.

```bash
export ECHOES=cache OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python replay.py
python verify.py
```

For an offline review run only the last line. To acquire additional products use `target.py` with a Kepler survey directory, `epoch.py`, `extend.py`, `comparisons.py` and `prior.py` in a separate working copy. They retry missing archives. `write.py` with the survey directory and `context.py` refresh the corresponding indexes. Raw photometry comes from MAST Kepler public products, Gaia DR3 epoch photometry via VizieR I/355/epphot, and ZTF at IRSA. The Gaia orbital catalog is DR3 vari_eclipsing_binary. Sky positions have not been propagated between the Kepler and Gaia epochs.
