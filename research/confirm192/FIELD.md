# A second blind search near Kepler-192

**A 37.998-day peak on KIC 9145984 warrants scrutiny, but repeated searches on randomized data often perform as well.** The dip survives returning omitted observations, removing the largest event, modeling smooth variability and subtracting nearby-star systematics. Thirty of 33 windows have positive fitted losses. These are useful robustness checks on a selected pattern. They do not establish an astronomical discovery.

![KIC 9145984 folded signal, event depth, subset checks and full-search null](evidence5984.svg)

## Selection and competition

We repeated the earlier 31–45 day search on Kepler-192 and 38 of the [comparison stars](controls.csv) with zero reported KOIs and TCEs in the prior DR25 stellar table. Every series received the same mask around the three known Kepler-192 clocks, including the comparison stars. We covered 7,001 periods at 0.002 d intervals with half-cadence phase steps, three widths of 5, 10 and 12 long cadences, at least 18 covered windows, and **3,044,718,519 correlated grid cells**. We maximized both signs over identical cells. Each local model combines an exposure-integrated trapezoid with a linear baseline extending 0.60 d to either side. Grid rounding is dropped for the final evaluation of each winner. The [234 extrema](blind.csv) represent one peak per star, sign and width. The phase-normalized score subtracts the median at other phases and divides by their standard deviation. It is not a Gaussian significance.

The 12-cadence 33.340 d Kepler-192 peak B scores 6.193. A 37.770 d dip on KIC 9210020 scores 6.655. A 34.418 d **rise** on Kepler-192 itself scores 6.653. Dropping each peak’s highest-leverage event favors B by a narrow margin, 5.820 against 5.804 for the rise. This ranking depends on the statistic. In a [correlated-noise refit](correlated.csv) the B grid peak scores 5.998 while a 44.686 d rise on KIC 8808149 scores 6.021. The earlier refined B profile yields 86.2 ± 14.6 ppm using quarter deletions. [Rejecting B events within 12 hours of desaturations](artifact_scores.csv) leaves 87.7 ± 15.5 ppm across 24 events.

We [returned the masked observations](unmasked.csv) for all 228 control peaks. We then selected examples for investigation after seeing these results. The phase scales below come from off-event trials. The last column is the estimated added contribution from restoring information at the same period and phase, with nuisance fits shared between estimates.

| KIC | Period in days | Duration in hours | Restored dip, ppm | Added information, ppm |
|---|---:|---:|---:|---:|
| 9210020 | 37.770 | 5.88 | 96 ± 16 | 24 ± 39 |
| 9209807 | 35.634 | 5.88 | 75 ± 14 | −15 ± 44 |
| 9146204 | 37.452 | 5.88 | 84 ± 14 | 64 ± 46 |
| 9145817 | 35.864 | 2.45 | 249 ± 41 | 248 ± 177 |
| 9145984 | 37.998 | 4.90 | 180 ± 32 | 142 ± 94 |

The first peak lies near the periods of Kepler-192 A and C, but its epoch BKJD 135.141 is displaced by more than eight days from either clock. One [particularly influential event](event1419.csv) at BKJD 1419.321 lies 2.02 h after a wheel desaturation. A linear baseline gives +647 ppm in corrected flux versus −194 ppm in aperture flux. A cubic aperture baseline gives −15 ppm. Deleting the largest event from the 37.770 d fold leaves 76 ± 15 ppm in the separate [event-scatter analysis](artifact_events.csv). The large discrepancy between apertures deserves attention. For KIC 9145817 the correlated fit gives odd and even dip estimates of 353 and 141 ppm. The catalog screen, odd/even, timing and baseline tests are exploratory.

## KIC 9145984

KIC 9145984 lies 1.67 arcmin from Kepler-192. Its coordinates are 287.89798°, +45.56871°. The [catalog cross-check](catalog_match.csv) finds no entry within 60 arcsec in the available KOI, DR25 TCE, Kirk eclipsing binary, NASA PS or TESS object-of-interest extracts. We found no period within 0.2% of 37.998 d or of eight specified multiples within one degree in those extracts. Fainter contaminants, uncataloged systems and earlier reports remain possible. Catalog absence does not imply priority.

### Why it is interesting

At the grid prediction BKJD 134.20138675 + 37.998 × orbit number, the [fixed 4.904 h test](artifact_scores.csv) gives 182.6 ± 23.5 ppm, aperture 173.9 ± 27.5 ppm and cubic 181.2 ± 28.6 ppm. These quoted errors measure scatter of event losses. The comparable grid fit used 4% ingress versus 5% in this sensitivity test.

| Subset | Events | Corrected loss, ppm |
|---|---:|---:|
| Q1–8 | 16 | 201 ± 45 |
| Q9–17 | 17 | 168 ± 24 |
| Odd orbits | 16 | 222 ± 30 |
| Even orbits | 17 | 147 ± 34 |
| No wheel desaturation within 12 h | 22 | 179 ± 30 |
| At least 90% core coverage and no flagged core | 14 | 145 ± 37 |
| Largest event omitted | 32 | 175 ± 23 |

All four seasonal means are positive at 189, 210, 210 and 104 ppm. The last has an uncertainty of 75 ppm. [Off-phase tests](aliases5984.csv) give 29 ± 35 ppm half an orbit later, −23 ± 32 and 24 ± 34 ppm at the quarter phases, and −35 ± 30 and −32 ± 29 ppm at the third phases. The largest other dip has a phase score of 4.03 at phase 0.432. No one phase proves the absence of a secondary eclipse.

The [activity analysis](activity5984.csv) excludes ±0.35 d around every predicted transit, removes a quadratic trend per quarter, and computes a weighted Lomb–Scargle periodogram from 0.25 to 80 d. The largest full-series peak is 18.10 d. Early and late halves peak at 18.14 and 20.82 d. The 18.999 d half-period has a fitted semiamplitude of 66 ppm and 37.998 d has 15 ppm. The proximity to a broad group of activity peaks cautions against a pure white-noise interpretation. This procedure does not establish the rotation period.

We [fit these variations](filtered5984.csv) away from the windows, using the six strongest full-series frequencies, the proposed frequency and its first harmonic. The fitted loss remains 182 ppm. A separate regression on pointing, background and simultaneous comparison stars gives 188 ppm. Combining the regressors gives 194 ppm. The [same-channel median](filtered_events5984.csv) alone gives −2.7 ± 3.7 ppm by quarter deletion. The correlated fit gives 186 ppm with a model error of 31 ppm and a quarter-deletion error of 18 ppm. This argues against a simple smooth modulation or a common change across nearby stars. Target-specific and selection effects remain.

### Why it falls short

We repeated the entire 10-cadence period and phase search after independently reversing the sign of the flux deviations in each quarter. This retains much of the measured correlation and cadence structure while disrupting coherent dimming across quarters. The 64 [masked trials](null5984.csv) cover another **1,666,074,752 correlated cells**. We recalculate the peak and its phase normalization separately in each trial.

| Criterion reaching the observed dip | Dips | Either sign |
|---|---:|---:|
| Maximum raw grid score | 13 / 64 | 21 / 64 |
| Phase-normalized score of winning grid peak | 17 / 64 | 24 / 64 |
| Phase-normalized score after deleting most influential event | 5 / 64 | 11 / 64 |

The original 10-cadence search found a dip with score 6.264 and a stronger rise at 6.333. With all observations restored, the leading dip is still at 37.998 d with score 6.472 against a 6.391 rise. In 32 [paired restored-data trials](null_restored5984.csv), using the same signs as the first 32 masked trials, 2 of 32 positive winners and 7 of 32 winners of either sign reach the restored phase-normalized score. After deleting the most influential event the counts are 0 and 3 respectively. The sample is small, the two experiments overlap, and the restored threshold differs from the masked threshold. [Monte Carlo intervals](null_summary.csv) quantify uncertainty from the finite number of random reversals alone. They omit uncertainty about the noise model, selection process and stellar physics. Reversals are conditional on the observed light curve, its possible intrinsic transits and approximate sign symmetry. The experiment concerns one selected star and width. A search over multiple stars, durations and follow-up metrics adds further opportunities for false positives.

### Timing and geometry remain conditional

A [local optimization](profile5984.csv) over period, phase and duration gives 37.99670 d, epoch BKJD 134.21931, duration 3.07 h and loss 237 ppm. Quarter-deletion scales are about 0.0031 d, 0.060 d, 2.54 h and 78 ppm. [Width sensitivity](width5984.csv) illustrates the instability. Fits to early and late halves separately give 37.99641 and 37.99599 d. Their opposite-half predictions give 208 and 218 ppm. Both halves entered the original selection, so these checks cannot count as independent confirmations.

[Gaia DR3 2130243378695971072](gaia5984.csv) is 0.14 arcsec from the KIC position. The nearest other Gaia source brighter than G = 20 lies 17 arcsec away. The [Gaia–Kepler cross-match](host5984.csv) gives parallax 0.3434 ± 0.0213 mas, a geometric distance of 2,740 pc (2,584–2,888 pc), and a GSP-Phot distance of 1,925 pc. The DR25 stellar model gives log g = 4.527 and radius 0.858 solar. Gaia GSP-Phot gives log g = 4.017. These disagreements materially affect interpretation.

Using the fitted depth as a uniform-disk area ratio gives [conditional radius scales](geometry5984.csv) ranging from 1.44 Earth radii with DR25 parameters to 2.72–2.98 Earth radii with Gaia gravity and masses of 1–1.2 solar. A circular geometry would require an impact parameter near 0.97 in the latter case. Assuming solar G-band surface brightness, geometric distance and the catalog G-band extinction instead would even conflict with a fully interior 3.07 h circular transit at this radius ratio. This last scenario is a sensitivity test only. Limb darkening, eccentricity, grazing geometry, dilution and host errors all matter. We have no reliable planet radius.

[Return to Kepler-192](README.md) · [Reproduction instructions](REPRODUCE.md)
