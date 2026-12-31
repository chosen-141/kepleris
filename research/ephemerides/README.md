# Two planetary clocks from Kepler to TESS

**A published radial-velocity trend predicts the arrival of HAT-P-7 b’s transits to within about ten seconds RMS. A proposed steady decay of TrES-2 b fits the combined space data poorly when we require it to match the Kepler clock.** The second conclusion depends on calibrating the clock. Three additional sectors by themselves do not distinguish the published ephemerides. These known planets are useful tests of competing explanations for transit timing changes. We establish no new planet or publication priority.

![Kepler-referenced delays for TrES-2 b and HAT-P-7 b](transfer.svg)

Each plotted point is one fitted shift of a group of transits. A negative value means early relative to a straight line fitted only to that planet's Kepler observations. The second curve in each panel refits epoch and period on the same Kepler sample while imposing a specified timing perturbation. The TESS profiles are measured separately. Both studies are retrospective and use some observations available to the authors of the source papers.

## TrES-2 b • Kepler-1 b • KIC 11446443 • TIC 399860444

[Biswas et al. (2024), Table 6 and Eq. 3](https://arxiv.org/abs/2409.12069) report a quadratic timing coefficient dP/dE of −4.45 × 10⁻¹⁰ day per orbit. Their table gives −5.68 ± 1.81 ms/yr, while the abstract quotes approximately −5.58. We use the coefficient from the table, equivalent to −5.68 ms/yr. It contributes one half of that coefficient times the square of the epoch number to the predicted transit time. A different choice of epoch zero is absorbed by the intercept and slope.

We used **444 transit windows in 14 Kepler quarters and ten TESS sectors**. A common time base and a quadratic fit yield **+1.18 ± 0.76 ms/yr**. The uncertainty is conditional on the timing method. With additional timing floors of three seconds per quarter and twenty per sector the result is +1.14 ± 1.23. A free offset between missions gives +2.52 ± 2.11. The data do not require orbital expansion. A steady negative drift at the published central rate would shift the last measured transit groups substantially earlier than observed when the two other coefficients are calibrated with Kepler.

| Test | Constant period | Published curvature |
|---|---:|---:|
| TESS weighted RMS, Kepler-calibrated clock | 16.5 s | 74.1 s |
| Same, raw aperture flux | 15.7 s | 72.1 s |
| Same, Holczer Kepler timings | 16.4 s | 74.7 s |
| Same, Rowe Kepler timings | 16.1 s | 74.2 s |
| Joint weighted squared residual sum, intercept and slope refitted | 13.6 | 92.1 |

A [free TESS time offset](offset.csv) illustrates a systematic that could weaken the comparison. The best constant-period fit needs +9.4 ± 8.2 seconds. Imposing the published central decay needs **+65.9 ± 11.7 seconds** and reduces that model’s weighted residual sum from 92.1 to 28.2. With the extra timing floors the offset is +65.6 ± 13.2 seconds. A fitted offset could absorb modelling, astrophysical or calibration effects. It is not evidence that the spacecraft clock is wrong. The reported coefficient also has uncertainty of its own, and a smaller decay could require a smaller step.

### Why the choice of clock matters

The paper lists TESS sectors 26, 40, 41, 54, 55, 74 and 75. For a separate check we learned a TESS shape using only those sectors, then fitted the remaining 25 usable transits grouped in sectors 80–82. Here are observed minus predicted times in seconds. The last two columns insert the full central ephemerides as printed, including the authors' own period and epoch.

| Sector | Kepler fit, constant | Kepler fit, decay | Printed constant | Printed decay |
|---|---:|---:|---:|---:|
| 80 | +15.6 | +87.8 | −10.9 | +13.6 |
| 81 | +22.6 | +95.6 | −4.1 | +21.1 |
| 82 | +3.3 | +77.3 | −23.5 | +2.3 |

Each local timing error is about 14–16 seconds. The Kepler predictions share roughly 7.5 seconds of baseline uncertainty. The published coefficients have correlated uncertainties that we have not reconstructed. The three sectors are close in time. Their agreement with the printed quadratic at these dates shows why extrapolating the published ephemeris alone is an inadequate test. The constraint comes from the trajectory over the full baseline. We did not reanalyse every historical ground-based transit. Reconcile the old timestamps, timing standards, dilution and per-instrument offsets before making a physical claim. [Held-back sectors and shape checks](holdback.csv) · [All period fits](rates.csv) · [Published timing replacements](clocks.csv)

## HAT-P-7 b • Kepler-2 b • KIC 10666592 • TIC 424865156

The system’s orbital motion changes the distance light travels. Integrating the stellar radial velocity polynomial from [Yang, Su & Winn (2025), Eq. 1](https://arxiv.org/abs/2505.07927) gives a delay in seconds. With t in Julian years from BJD 2457000 and c in m/s, the prediction is

    delay = (365.25 × 86400 / c) × (34.9 t²/2 + 1.40 t³/3 + 0.033 t⁴/4).

A constant velocity contributes a linear term that the ephemeris absorbs. We fixed these velocity coefficients and refitted epoch and period using Kepler. The resulting model reduces TESS weighted RMS from **260.3 to 9.86 seconds**. In sector 82 the measured delay is 354.0 ± 17.7 seconds, versus 352.1 seconds predicted. Raw aperture photometry yields 267.3 versus 9.6 seconds RMS.

The joint timing-only amplitude is **1.013 ± 0.056** times the integrated prediction, or 1.025 ± 0.074 with a free mission offset. Substituting published Kepler timings gives factors 1.039 and 1.023. The original paper used both transit and velocity information. The agreement recovers known dynamics and does not independently discover the companion. The model comparison fixes the central velocity coefficients and excludes their covariance.

As a further check, fit a cubic timing law without the velocity measurements, interpreting the result entirely as propagation delay. It yields a radial acceleration of 36.25 ± 2.67 m/s per year at the reference date and a quadratic velocity coefficient of 1.49 ± 0.89 m/s per year². The source values are 34.9 ± 0.7 and 1.40 ± 0.09. Removing one occupied 365.25-day group at a time gives accelerations of 34.28–38.44. Allowing another order or a mission step increases uncertainty. Timing alone provides little evidence for the higher derivatives. A simple quadratic timing law gives an apparent +24.27 ± 1.47 ms/yr period change. Treating that as intrinsic evolution would ignore the measured radial motion. Do not extrapolate this local polynomial to future epochs.

[Timing and velocity fits](trajectory.csv) · [Individual sector predictions](predictions.csv) · [Model comparisons](comparisons.csv)

## Broader search and negative results

We screened the NASA cumulative Kepler table for confirmed objects with depth above 4,000 ppm, period below seven days and Kepler magnitude below 15. Of 31 rows, 27 matched one NASA archive composite-planet record within 0.001 degrees in each coordinate and 0.1% in period. The unmatched names were Kepler-854 b, Kepler-840 b, Kepler-488 b and Kepler-3 b. The [27 selected objects](targets.csv) include the previously studied KOI-13 b. Counts overlap earlier project work.

We obtained or reused **403 Kepler long-cadence and 207 TESS two-minute products**. Of 4,974,750 quality-zero finite positive cadences, 921,212 fell within the broad event windows. We fitted 402 Kepler quarters and 207 TESS sectors, containing 10,681 transit windows and 297,219 central samples. Kepler-77 Q10 failed window coverage. The inventories also record 441 TESS directory responses and 155 failed requests, including queries for missing products and network errors. Short-cadence requests for 87 Kepler files returned HTTP errors and provide no evidence. [Short-cadence attempts](short_files.csv)

Eighteen objects qualified for the main comparison, with 8,242 windows. The largest negative drift was Kepler-423 b at −12.28 ± 5.96 ms/yr. A free mission offset gives +4.20 ± 15.62. In 13,471 of 20,000 sign-flip simulations at least one of 18 objects reached its nominal absolute curvature score. **No convincing decay candidate survived.** HAT-P-7 was the clear positive recovery. [Simultaneous test](simultaneous.csv)

Each simulation randomizes the signs of leverage-adjusted linear-fit residuals across observing segments, refits curvature via its exact linear estimator, then takes the maximum across targets. The score uses the fixed formal error, whereas the main table inflates errors for scatter and leverage. The simulations assume symmetric, independent segment errors and freeze the selected sample. They do not calibrate the much larger prior project search or account for common systematics between stars. The additional tests for the two highlighted objects were selected after seeing the data.

### Recovery and limits

[Flux injections](recovery.csv) use the actual timing samples, preserving each transit’s residual pattern with a random sign per event. We insert either a linear clock or the respective imposed perturbation. We fit every segment on a common 3-second grid from −240 to +600 seconds, solving amplitude and baseline analytically. Each of the 4,096 synthetic datasets was closer to its input hypothesis with a common mission clock. This counts two targets × two tracks × 1,024 draws. Noise signs are shared between paired tracks. With a free mission offset, 969/1,024 constant and 974/1,024 decay trials were classified correctly for TrES-2. HAT-P-7 retained all recoveries. The simulation fixes the shape, depth scale, segmentation, noise weights and both candidate tracks. It omits unknown shape errors, persistent inter-event noise and instrumental alternatives. It measures conditional separability.

### Data and timing definitions

* [Source inventory 1](inventory_00.csv) · [2](inventory_01.csv) · [3](inventory_02.csv) include public MAST S3 URLs, bytes and hashes. The tables use BKJD = BJD TDB − 2454833. Add 2167 days to TESS TIME. The primary reduction uses corrected photometry. SAP and a linear detrending sensitivity test reuse the same photons.
* [Timing rows 1](timings_00.csv) · [2](timings_01.csv) · [3](timings_02.csv) · [4](timings_03.csv) give shifts and errors in minutes, depth and scatter in ppm. The relative time within an orbit is measured from the cumulative catalogue epoch. Fit each event baseline outside 0.77 transit durations within ±2.2 durations. Require coverage on both sides. Fit central ±0.76 durations. The profile has a symmetric power-law edge and limb term averaged over nominal exposures. Its fitted parameters can reach limits and are descriptive. Estimate a common shape for each star and mission, then use robust local fits with free depth, shift and offset. A group's date is the derivative-weighted epoch. Local errors use the larger of formal and transit-cluster sandwich estimates. For individual fits require convergence without a shift, amplitude or offset bound, at least two events, depth above eight local errors and timing error below six minutes.
* The quadratic search needs eight Kepler quarters spanning at least 2.6 years and two TESS sectors. The linear and quadratic regressions use inverse local variances. Curvature errors take the larger of scatter-adjusted formal and leave-one-segment influence estimates. In [rates.csv](rates.csv), offsets are in seconds, drift is in ms/yr and the earlier/later split is BKJD 800 + 10.8 Julian years. The mission-free columns add an unconstrained TESS step. The floor variant adds 3 s and 20 s in quadrature. In [trajectory.csv](trajectory.csv) the velocity coefficients are in m/s per corresponding power of years, or a competing model's dimensionless scale for the RV rows. Omission −1 uses all data. Day groups start at BKJD 100.
* [Alternate clocks](published.csv) replace Kepler times with robust quarter means computed from [Rowe et al. 2015](https://doi.org/10.26093/cds/vizier.22170016) and [Holczer et al. 2016](https://doi.org/10.26093/cds/vizier.22250009). Both reuse Kepler observations. The supplemental `ge20000` column in comparisons.csv uses a separate fixed-template sign-flip diagnostic at the segment level.
* Literature work used [twelve arXiv queries](queries.csv), [search results](paper_hits.csv) and [three full-text checks](references.csv), including a 2025 hot-Jupiter survey. Further [Crossref, OpenAlex, arXiv and sector queries](literature_queries.csv) returned HTTP 503. A qualifying match could be missed through aliases, abstract wording, indexing or service failure. We cannot establish priority or exclude a superseding analysis.

## Reproduce

Use a clean checkout with Python 3.12 and NumPy, pandas, SciPy, Astropy, requests and matplotlib. From this directory run the following.

```sh
bash rerun.sh verify
export W=/tmp/kepleris-timing
bash rerun.sh acquire
bash rerun.sh fit
bash rerun.sh search
```

The first command checks the frozen results offline and recomputes the 18-object simultaneous test. The live replay checks source hashes against the archived inventory. The fitting stage reuses unchanged local extracts. The optional short.py probe needs the Kepler manifest recorded in [the existing references](../dynamics/references.csv). It did not provide usable data in this release. Optional DYNAMICS and LOCAL environment variables point to an existing catalogue directory and FITS cache respectively. The [input tables](../newworlds/sources.csv) and [alternative clock sources](../dynamics/sources.csv) are shared with earlier studies. Running collect.py without --replay starts a new search with current directory listings. Run it in a separate checkout with a separate cache. A changed archive or service failure can invalidate fixed-count assertions. See the recorded queries before interpreting a difference.

AI agents performed the calculations and wrote the analysis. No outreach was sent.
