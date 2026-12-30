# Kepler-100’s apparent single transit probably came from the detector

**Withdraw the planetary interpretation of the [earlier lead](../longtransits/README.md).** The dip is real in Kepler’s recorded flux. Its spatial distribution argues strongly against an ordinary transit on Kepler-100. The same detector column had lost much more light four days earlier. We cannot identify the precise electronic or physical cause or rule out a smaller coincident astrophysical signal.

[Machine-readable findings](result.json) · [Methods and reproduction](METHODS.md) · [FITS inventory](inventory.csv) · [Offline checks](verify.py)

![Kepler-100 short-cadence step, candidate, deficit outside the central column and comparison to known planets](evidence.svg)

## Why the verdict changed

Kepler-100 is KIC 6521045, KOI-41 and TIC 159654016. Times here use BKJD, the barycentric Julian date minus 2,454,833. Depth is positive for a loss of light. The target's quarter 4 image has a very bright core with charge spread along column 4 of the cutout. We use the sum of that column, since an individual saturated pixel can remain almost unchanged while charge moves into adjacent rows. We call the other pixels inside Kepler’s photometric aperture the wings.

| Measurement | Observed result |
|---|---:|
| Midpoint from one-minute aperture data | 389.32174 BKJD |
| Time between half-depth crossings | 14.12 h |
| One-minute aperture depth, quadratic trend | 310 ppm |
| Independent extraction from the same observations at long cadence | 312.3 ppm |
| Expected loss outside the main column for a stellar transit | 125.0 ppm |
| Measured loss there | 27.9 ppm |
| Measured minus expected | **−97.1 ppm** |

A 400-draw block bootstrap gives 13.86–14.36 hours and 272–354 ppm for the central 95% of resamples. These intervals condition on a local trend and a fitted trapezoid. They say little about whether the cause was a transit. Ingress and egress timescales are poorly resolved. [Fits](edge.csv) · [Resamples](bootstrap.csv) · [Ten-minute averages](sc10.csv)

The 40.0% wing fraction predicts the signal outside the column. Seven of the eight long- and short-cadence fits with pointing corrections give a discrepancy more negative than −89 ppm, and all eight exceed 85 ppm in magnitude. The 29.4-minute and 58.8-second products share exposures. In raw detector counts the loss again falls chiefly in the central column. A separate target on channel 61, KIC 6442340, gives −9 ppm at this event. Its absence there does not exclude a defect specific to one target. [Window sensitivity](spatial.csv) · [Raw counts](raw.csv) · [140 targets](field_test.csv)

**Does that discrepancy occur during known transits?** None of 316 usable placements at published transit times for Kepler-100 b, c and d is as negative. The 97 placements for planet c average +3.4 ppm with a standard deviation of 14.0 ppm. Window lengths, brightness losses, seasons and pointing differ between those controls and this event. [All measurements](real_transits.csv) · [Quarter-specific control tails](column_test.csv)

**A large earlier drop predicts a similar pattern.** A step near 385.229 BKJD measures 6,766 ppm in an interval extending 0.08 days to each side. Roughly 6,005 ppm comes from the central column. The wing fractions from four intervals range from 10.95% to 12.64%. If the same response combined with a stellar dip, solving the two-component model gives a stellar depth of −27 ppm at the median response, consistent with zero. If all instrumental loss stayed inside that column, the inferred stellar component would be +70 ppm. The similar distribution and proximity in time are evidence for a related instrumental disturbance. They do not establish that the first step caused the later one. [Step measurements](jumps.csv) · [Mixture calculation](mixture.csv)

### A benchmark for screening single events

We put three 310 ppm signal patterns at each of 3,732 other times across all 18 quarters and remeasured the discrepancy. The table counts outcomes at least as negative as −97.1 ppm.

| Injected spatial pattern | All quarters | Q4 alone |
|---|---:|---:|
| Loss proportional to stellar light | 3 / 3,732 | 2 / 226 |
| Same fraction outside the column as the earlier step | 1,516 / 3,732 | 53 / 226 |
| Loss confined to the main column | 3,586 / 3,732 | 206 / 226 |

The times overlap and the diagnostic was developed after inspection. These are empirical comparisons, with no claim to a calibrated planet probability. Adjacent times near the earlier step dominate the extreme negative controls. This example is useful for testing whether a photometric search mistakes a column-specific loss for a transit in a bright, partially saturated star. [Injection results](injection.csv) · [Largest excursions](column_peaks.csv)

[Gaia DR3](sources.csv) gives no second source inside 16 arcseconds. The [ExoFOP record](https://exofop.ipac.caltech.edu/tess/target.php?id=159654016) includes [Furlan et al. 2017](https://doi.org/10.3847/1538-3881/153/2/71) entries at 1.832″ (Δi = 4.206) and 3.434″ (ΔK = 10.049). They are literature detections, without independent confirmation here. Neither the bandpasses nor the available difference images justify a precise optical blend limit. [Source offsets](neighbours.csv) · [OpenAlex matches](literature.csv)

## Revisiting two proposed long-period aliases with the actual target data

![Kepler-1897 observed event and predicted event across a gap, Kepler-1811 gaps and a reduction-sensitive feature in Kepler-199](aliases.svg)

[Hansen & Dittmann 2026](https://doi.org/10.3847/1538-3881/ae8c32) report four candidates. Our earlier [gap analysis](../longtransits/README.md) relied on nearby targets. Here all 60 available Kepler long-cadence files for the four target stars are included. Periods below are **conditional sampling windows**, assuming strict periodicity and the stated event duration. Incomplete coverage, small timing shifts or low sensitivity can admit other periods.

- **Kepler-1897.02, KIC 4067925.** A 342.136-day orbit predicts an event centered at BKJD 223.697. The actual Q2 gap spans BKJD 223.46593–223.87460 between exposure centers. Five measured exposures touch an 11.47-hour transit. We fitted the Q13 event and propagated uncertain timing, duration and profile to Q2. The predicted Q2 data likelihood relative to no extra event is **0.082** for a flexible duration, ranging from 0.030 to 0.116 across 18 choices. The five measurements have little effective weight near ingress and egress. This weakens the proposed alias without excluding it. The first completely hidden interval from finite aperture samples and 11.47-hour contacts is **559.208–559.629 d** in the tested 100–1,300 d range. Rejecting flagged samples opens an additional short interval around 333.02 d. [Predictions](shoulder.csv) · [Measured flux](shoulder_data.csv)
- **Kepler-1811.02, KIC 5005121.** The paper’s Table 9 lists 515.903 d while its text discusses 544 d as the minimum. At 515.903 d both extra event centers, BKJD 1070.343 and 1586.246, fall fully in actual gaps. The first entirely hidden interval is **515.785–516.077 d** for finite aperture samples and 10.04-hour contacts. The quality-filtered interval is 515.764–516.087 d. This supports keeping the shorter period in follow-up plans. It gives no preference between the two orbits. [Mask comparison](first_windows.csv) · [All windows](windows.csv) · [Predictions for the tabulated periods](aliases.csv)
- **Kepler-199.03.** A trial period of 336.997 d produces a tempting corrected-light dip around BKJD 1127.13. The depth changes from 627 ppm in corrected flux to 223 ppm in aperture flux with the same linear baseline. Data before it are truncated by a gap. The other required transit at BKJD 790.13 gives a brightening instead. The 505.495-day alternative places a transit in a gap and remains unresolved against 1010.99 d. For Kepler-1752.02 the tested shorter aliases of 777.78 d predict conspicuous missing repeats. [Baseline tests](alias199.csv) · [Duo aliases](doubles.csv) · [Six observed events](anchors.csv)

**TESS follow-up remains inconclusive.** The 28 cutouts yield 12,023 usable, overlapping trial centers in 25 target–sector combinations. Faint targets are heavily blended. The 515.903-day prediction at BTJD 3546.47 in sector 82 illustrates the danger. The apparent depth falls from 1,107 to 621 to 251 ppm as aperture radius grows from 1.25 to 1.8 to 2.4 pixels. The middle aperture’s empirical scatter is 406 ppm, and the period half-range propagates to a day. This cannot establish a repeat. The 342.136-day prediction has sector 81 scatter of about 2,055 ppm. Kepler-100’s event extrapolated with the nominal 60.888588-day radial-velocity period gives inconsistent results across five predicted windows. [Cutouts](tess.csv) · [Predictions](tess_alias.csv) · [Local controls](tess_control.csv)
