# A single dip in Kepler-100 and a test of long-period aliases

**Correction.** The [later pixel study](../k100/README.md) strongly favors a detector origin for the Kepler-100 dip. The transit interpretation is withdrawn. This report preserves the earlier search history.

**Kepler-100 faded for about 15 hours in quarter 4.** The dip remains visible in both aperture and corrected light, and stands out in comparisons with nearby stars. Correlated noise reduces its score substantially. A temporary rectangular loss of detector sensitivity can pass the same tests. The origin remains open. This study establishes neither a new planet nor priority for the event.

A second result concerns two recently published single-transit candidates. Neighboring Kepler light curves help identify when the spacecraft could have missed a repeat. They support retaining a 515.903-day possibility for Kepler-1811.02 and expose the sensitivity of the 342.136-day interpretation of Kepler-1897.02 to measurements near the edge of a gap.

[Event summaries in CSV](leads.csv) · [JSON](leads.json) · [Search plan](PROTOCOL.md) · [Methods and reproduction](METHODS.md) · [Input catalog hashes](sources.csv)

![A Kepler-100 dimming, the test at the known radial velocity period, baseline sensitivity and conditional period estimates](evidence.svg)

## Kepler-100, the follow-up priority

**KIC 6521045 · KOI-41 · TIC 159654016 · Gaia DR3 2101733244046205568**  
RA 291.38599°, Dec +41.990269° in the KOI catalog. [Kepler quarter 4 photometry](https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0065/006521045/kplr006521045-2010078095331_llc.fits) comes from module 18, channel 61. All Kepler times here are BKJD, the barycentric Julian date on the TDB scale less 2,454,833.

### What was measured

- The initial search found a dip centered on **389.3235 BKJD**, with a 14.71 h template, depth 303 parts per million (ppm) and local score 8.16. The [individual measurements](cadences.csv) include quality bits and pointing data. The [wider windows](series.csv) show the surrounding variability.
- Fitting a short-ingress trapezoid and a local quadratic simultaneously gives **307 ppm in corrected light and 323 ppm in aperture light**. Both use the same exposures. [Changing the flags](ancillary.csv) shifts the corrected estimate from 307 to 311 ppm for the same baseline. Twenty-five central samples have zero quality bits, four have value 8192, and one has value 32800. The fit retains 18 central samples after also deleting neighbors of flagged measurements.
- Two [Gaussian-process fits](kernel.csv) trained outside the event yield **310 ± 62 ppm** and **306 ± 63 ppm**. Their local scores are 5.00 and 4.86. The box improves χ² by 8.85 and 7.86 over the best single step or decaying jump. This is the largest such advantage among 25 events of either sign passing the initial shape checks. The quoted errors condition on the fitted templates and noise models. They omit search selection.
- The inference depends on the baseline. With a wider 15.74 h template, varying the fit half-width from 1.8 to 7 durations reduces the quadratic depth from 316 to 24 ppm. Adding pointing, background and field components changes the corresponding values to 305 and 142 ppm. The surrounding light varies on comparable timescales. [Refitting the duration and ingress](profile.csv) with quadratic and cubic baselines gives 14.35–14.92 h and 222–312 ppm. [All 28 fits](baselines.csv) include unfavorable models.

### A spacecraft event near the center

Cadence 13721 at 389.299393 BKJD, about 35 minutes before the fitted center, carries the [reaction-wheel desaturation bit](https://lightkurve.github.io/lightkurve/reference/api/lightkurve.utils.KeplerQualityFlags.html) and has missing flux. This is a reason to investigate the spacecraft. Removing ±4 h around that cadence still leaves **287 ppm** in corrected light and **300 ppm** in aperture light. We placed the same template at the same time offset from every recorded desaturation on this star. Among 308 other usable placements the largest corrected dip was **74 ppm**. An ordinary repeatable desaturation signature looks unlikely. A one-off fault is possible. The template was selected on this event, so its rank cannot be turned into a false-alarm probability. [All flags](wheel.csv) · [Matched windows](desats.csv) · [Removal tests](removed.csv)

### Could the source be somewhere else?

The event has the highest fixed-template corrected-light score among 120 [simultaneously sampled stars](field.csv), including Kepler-100. Another star on channel 61, KIC 6442340, gives −44 ppm. No other retained event above 5.8 on a different star falls within half a day. A local detector change or a variable blended star could affect a single target.

The aperture header assigns 0.9986 of the light to the target. After pointing subtraction, the two coordinate shifts are +0.069 and +0.075 thousandths of a pixel. **40 of 280** other template placements in the quarter have at least as large a two-dimensional displacement, and **131 of 973** do in matched observing seasons. Fitting the pointing coefficients instead gives 98 of 280. The centroids do not locate the source reliably. See the [control positions](offphase.csv), [centroid tests](centroids.csv) and [known-planet checks](known.csv).

### What repeats?

The [100-arcsecond cross-match](crossmatch.csv) finds no transiting catalog clock close to the dip. The NASA planetary systems extract includes **Kepler-100 e**, discovered by radial velocity, with a 60.888588 d period. At that spacing and the phase of this dip, the [17 other usable windows](repeats.csv) average **9 ± 8 ppm** in corrected light, where the error is the sample standard error. Their maximum is 109 ppm. Omitting the dip and searching all phases at 60.888588 d gives a maximum score of 4.03. Among [neighboring trial periods](rvclock.csv) within one day, the best dimming reaches 5.68 and the best brightening 7.41. There is no persuasive match to that clock.

The dip also seeded a 153.8722 d solution. The other seven usable windows average 34 ± 13 ppm, far below the selected event. There is no secure period on which to base an odd/even or secondary-eclipse claim. The first [interval completely missed by the masked data](blind.csv) for a fixed 15.74 h event is 341.272–341.612 d. Many other intervals survive.

### Conditional physical scale

If the event is a transit on Kepler-100, a small-planet model can fit the data. In one circular-orbit calculation with a Matérn noise model, the middle 68% of the conditional fits span roughly **2.48–3.48 Earth radii**. The median planet-to-star radius ratio is 0.0189. Across 12 assumption sets the median periods range from 1,309 to 1,650 d, with much wider intervals in each model. These estimates depend on the stellar properties, a narrow center and duration range, orbital priors and a strict rule that every other event misses the usable exposures. They cannot determine an ephemeris. [Conditional fits](conditional.csv) and [period sensitivity](sensitivity.csv) include the semimajor axis only under these assumptions.

**Decisive follow-up.** Examine the [short-cadence series](https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0065/006521045/kplr006521045-2010049094358_slc.fits) for resolved ingress and egress and the [quarter 4 pixels](https://stpubdata.s3.amazonaws.com/kepler/public/target_pixel_files/0065/006521045/kplr006521045-2010078095331_lpd-targ.fits.gz) for a spatially localized change. The archive returned HTTP 503 during retrieval. A difference image and a separate literature review are needed before interpreting the event as a planetary candidate.

## Kepler-834, a disfavored signal

**KIC 8874090 · KOI-1404 · TIC 158392088 · Gaia DR3 2106246984096567552**  
RA 287.05453°, Dec +45.18037°. In [quarter 2](https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/0088/008874090/kplr008874090-2009259160929_llc.fits), a 14.71 h template at 171.4803 BKJD gives 2,858 ppm and a score of 9.19. The surrounding light shows strong variations of both signs. A nearby brightening has a higher initial score. The correlated-noise models give only 2.55–2.59 for the dip and favor a discontinuity. The fitted center and duration change markedly.

The pointing-corrected centroid displacement ranks in the outer 2 of 272 comparable placements with the short baseline, but 21 of 276 with a wider fit. The apparent displacement changes direction. Instrumental and stellar variability remain plausible. Check the pointing history and difference pixels near the start of the quarter before attributing a source. The data do not justify assigning an orbital period or planet radius.

## How often does the search succeed?

The [148 systems](cohort.csv) include the 92 eligible prior systems and 56 additional hosts, with two or more non-false-positive Kepler objects of interest. The latter add 972 quarters to the study. Of these, 971 were newly downloaded and one came from an incomplete earlier acquisition. The full search used **2,573 light curves**, 8,485,813 quality-zero observations and 7,661,810 samples outside known transit masks.

| Search stage | Dimming | Brightening |
|---|---:|---:|
| Retained single events at score ≥8 | 93 | 103 |
| Pass initial shape tests | 14 | 11 |
| Also beat the step and decay alternatives | 2 | 0 |
| Five leading predictions per host with later data | 501 | 515 |
| Highest later score among those predictions | 2.90 | 3.17 |

The last two rows concern a separate periodic search. There were 35,582,737 usable local fits, 20,057,311 pair and cycle trials, and 123,468,361 tests for opposing edges. Kepler-100 ranks fourth among per-star dimming maxima in the [edge search](jumps.csv). The searches and controls share observations and many overlapping windows. The two final dimmings provide little evidence of a population excess. Even under the optimistic assumption of two independent, exchangeable signs, both would be dips one time in four. None of these scores is a global false-alarm probability.

![Recovery rates of synthetic planets and tests of instrumental alternatives](recovery.svg)

We added 592 [long-period transit models](benchmark.csv) to the actual light curves. At radii of 2, 3, 4 and 6 Earth radii, respectively, 44, 80, 91 and 99 of 148 host trials retained at least one event after both shape filters. A second check restored the outermost known object in 67 systems. Of 56 with periods in the paired search range, 46 returned the approximate period and phase among five leading solutions, 44 with score ≥8.

A further 740 [shape challenges](stress.csv) are especially relevant to Kepler-100. The final filter accepted **99 of 148** synthetic planet transits and **103 of 148** temporary rectangular losses of sensitivity. It rejected all 148 decaying steps and all 148 modeled flares. That test shows why a convincing box in both light curves is insufficient. The prevalence of real instrumental failures is unknown.

## Which published periods could a gap hide?

[Hansen & Dittmann (2026), AJ 172, 164](https://doi.org/10.3847/1538-3881/ae8c32) present four long-period candidates. We checked the 42 period entries of their Tables 7 and 9 and integer cycle counts for their two double events. Direct target series were incomplete or unavailable. **These are timing proxies.** For each target we used three nearby stars with files for every quarter present in the target manifest and restricted each comparison to those quarters. Missing target pixels, individual flags and small barycentric timing differences matter.

![Predicted contact overlap in one Kepler gap and a shorter window for Kepler-1811.02](windows.svg)

- **Kepler-1811.02.** The paper's text adopts 544 d as the shortest period, while Table 9 includes 515.903 ± 0.100 d. That earlier entry places repeats at BKJD 1070.343 and 1586.246. All three aperture calendars leave a common blind interval of approximately **515.785–516.077 d** for a 10.04 h event. The published 515.903 d entry deserves to stay in the follow-up list. It already appears in the paper.
- **A specific archival check.** The MAST footprint for TIC 122294261 includes TESS sector 82. At 515.903 d, cycle 10 predicts **BTJD 3546.47** with a simple accumulated half-range of 1.02 d. A [separate field’s exposure calendar](sector_sources.csv) gives 180 nominal good exposures during that event, 86–181 across a 201-point timing grid. This is an observing opportunity only. Target photometry could not be obtained. The authors previously reported no TESS detection.
- **Kepler-1897.02.** At 342.136 d, the predicted time three cycles earlier is 223.697 BKJD. A quoted 11.47 h transit would overlap **five** finite aperture measurements on every proxy. The summed squared template is equivalent to only 1.94 full-depth measurements. A central gap can still hide most of the signal. All three calendars leave a separate blind window near 559.42 d. A still shorter 333.025 d gap appears if one discards all flagged measurements, but about 25 finite aperture points cover it. Those measurements need individual quality inspection.
- **Kepler-1752.02 and Kepler-199.03.** Testing integer cycle counts down to 40 d on the aperture calendars leaves 777.78 d for the first and both 505.495 and 1,010.99 d for the second. The midpoint of the latter pair falls in an unobserved quarter.

[Published inputs](published.csv) · [All gaps](gaps.csv) · [Period intersections](aliases.csv) · [Predicted epochs](edges.csv) · [Contact sensitivity](coverage.csv) · [Exposure detail](edge_cadences.csv) · [Double-event tests](cycles.csv) · [TESS opportunities](sector_windows.csv)

### Which neighbors matter for Kepler-199?

A [Gaia DR3 query](extra_sources.csv) returned 148 sources within 75.6 arcsec of Kepler-199. Two deserve attention in a future difference image. **KIC 5113832** is 8.48 arcsec away, with G = 14.53 and an elevated Gaia astrometric fit statistic (RUWE 5.57). **KIC 5113809** is 14.71 arcsec away, has G = 13.73 and is flagged as variable. Neither property by itself identifies an eclipsing object.

For a two-star aperture with equal throughput, the variable would need an intrinsic dip of about 1,573 ppm to mimic a 734 ppm event. Its listed DR25 threshold crossing is only 30.54 ppm at a period of 1.54721 d. The nearest catalog events are displaced by 2.36 h and 13.52 h from the two reported centers. This particular clock gives a poor account of the pair. The aperture weights are unknown and Gaia G is only a proxy for Kepler brightness. [Field and dilution calculations](scene199.csv) · [Timing comparison](clock199.csv)

## Scope and priority

This search starts from a selected set of known systems. It favors smaller stars, lower noise, high duty cycle and multiplicity. It cannot estimate the frequency of outer planets in the Kepler population. The original catalog and published timings already used the mission observations. The roughly 300 ppm signal is below the 500 ppm threshold for visually retaining an isolated event described by [Hansen & Dittmann on page 7](https://arxiv.org/pdf/2608.23425#page=7). Selection criteria in one study cannot establish novelty. The time split measures predictive transfer within this sample. Morphology, edge and model comparisons beyond the [initial plan](PROTOCOL.md) were exploratory.

We checked the NASA cumulative KOI, DR25 threshold-crossing event, planetary systems and TESS object tables plus the Kirk eclipsing binary catalog. The [four-paper check](papers.csv) used explicit KIC strings and has limited recall. Neither new lead appeared under its numeric KIC in that text search. Aliases, supplemental data, other papers and citizen-science records remain incompletely checked. For Kepler-100 and Kepler-834 the ExoFOP, Gaia, SIMBAD and VSX queries returned service errors. [Access log](external.csv) distinguishes attempts from pending queries. No novelty claim is warranted.

Use [the numerical methods and replay instructions](METHODS.md) for exact masks, trial accounting, diagnostics and checks.
