# Which astronomical clocks survive a new observation?

**KEPLERIS · Archival research note for technical review**

The strongest follow-up target is **OGLE-BLG-ECL-194940**. Eclipse timing in this known binary varies on a cycle of roughly 5.9 years. The two halves of the orbit shift together. A third star could explain this, but the measurements cannot identify the cause. Finding a published solution under an older catalogue name could change the value of this work from a candidate study to a longer-baseline replication.

**The strongest immediately reviewable result concerns TrES-2 b.** A proposed steady orbital decay predicts the later transit times poorly when its epoch and period are calibrated on Kepler. The full published ephemeris still predicts the three newest sector groups reasonably well. The discrepancy is a reason to reconstruct the full clock with the original observers.

[Explore the seasonal measurements](https://chosen-141.github.io/kepleris/#archive) · [Data and methods](research/extend/README.md) · [Nine field records](research/extend/fields.csv) · [Machine-readable records](research/extend/fields.json) · [Independent lab](research/extend/LAB.md)

## What this campaign established

| Question | Result |
|---|---|
| How many objects were measured? | The two main Galactic analyses cover **433,736 distinct OGLE identifiers** and **436,396 distinct I-band light curves** by source and survey generation. Their input series contain 104,480,792 rows before individual measurement cuts. Most were reanalysed from earlier KEPLERIS archives. Blended catalogue IDs can share light. |
| Were additional observations used? | Yes. We examined bulge follow-up photometry, Gaia epochs, original MACHO and OGLE-II measurements, new TESS cutouts and a separate Kepler and TESS planet sample. These overlap in sky coverage and are accounted for separately. |
| How many automated leads? | Three lists of 300 high-curvature records and 509 separate-source residual flags. The lists can overlap. We ran detailed local clock fits on 375 sources, plus distinct tests of secondary frequencies. A flag is a reason to investigate. |
| How many known planets were recovered? | We fitted 10,681 transit windows across 27 known systems at supplied ephemerides. All 27 showed a fitted depth above five local errors somewhere. [Twenty-four did so in both missions](research/extend/depth.csv). Eighteen passed the more restrictive timing comparison. The original private controls were unavailable. This is targeted recovery, with no blind discovery count. |
| How much simulation? | 4,096 injected transit datasets testing two specific timing hypotheses. Separately, 20,000 simultaneous planet controls, four noise assumptions with 8,192 panels each for each of two seasonal screens, and 12,000 paired resamples for the colour test. |
| What remains interesting? | Two candidate timing cycles, one additional waveform replicated across three surveys, one published-clock discrepancy and two examples of changing local drift. These six leads include existing objects and alternative explanations. |
| Any new planets or independent discoveries? | **Zero defensible previously unreported planet candidates. Zero confirmed new discoveries.** No candidate has established priority. No organization has been contacted. |

The objective was to search for reproducible results capable of surviving an independent check. The 102 original IDs could not be reconstructed. As requested, this extension uses public samples. The [earlier three-target study](research/focus/README.md) identified a published flare near BTJD 1341.90 in TIC 231090784, known giant variability in TIC 144048277 and inconclusive rapid variability in TIC 369715879.

## Ten findings, ranked for follow-up

### 1 · BLG-194940 has coherent timing shifts across decades

![Seasonal timing shifts with two conditional light-time fits](research/extend/waves.svg)

Each point measures when the twice-per-orbit brightness variation reaches its fitted phase, relative to a catalogue clock. The dark curves describe the observations under an eccentric light-travel-time model. They use the plotted data. The later seasons show departures that a single orbit may not explain.

The 0.4654535-day binary shows a **5.91-year** oscillation in 22 OGLE-III and IV seasons. Including four earlier OGLE-II seasons gives 5.86 years with a circular model or **5.83 years** with an eccentric model. Removing one season at a time gives 5.798–5.860 years for the latter with a linear baseline. In separate half-orbit fits, the correlations with the fitted periodic trend after removal of a line are 0.944 and 0.965. They share the source data.

A wave trained on 17 seasons predicted the last five with 0.0111-cycle RMS error, versus 0.0200 for a line. On four older seasons, the line was slightly better, 0.0087 versus 0.0097. In the later OGLE-IV screen alone, 410 of 8,192 simulated 61-system panels with three-year correlated noise produced a maximum at least as strong. The result depends on the noise model. [Prediction tests](research/extend/checks.csv) · [Later-only controls](research/extend/null_late.csv)

If all the delay arose from orbital light travel time, the eccentric solution would imply a projected size of 1.69 AU and a mass function near 0.143 solar masses. With an assumed two-solar-mass inner binary and edge-on outer orbit the hypothetical companion would weigh about 1.11 solar masses. That calculation illustrates the stellar scale. It is not a measured mass. Changes in magnetic activity, spots, light contamination and more complex dynamics remain possible.

**A test observers can make.** The four circular and eccentric models with linear or quadratic baselines predict an increase of **15.14–15.22 km/s** in the binary’s centre-of-mass velocity from July 2027 to July 2030. Measure several phases of the 0.465-day inner orbit in each season, then compare the fitted systemic velocities on the same instrumental scale. This prediction comes from differentiating the fitted light-time term. It is not a spectroscopic detection. The narrow range describes agreement among models. The wider central 95% ranges in the two-year residual block tests collectively extend from 12.1 to 17.7 km/s, conditional on those models. [Annual predictions](research/extend/velocities.csv) · [Stress tests](research/extend/rvstress.csv)

**Do the two eclipses agree without imposing the same period of modulation?** We split the observations at orbital quadrature and searched each half separately over 2.2–25 years. In 14 OGLE-IV seasons the measured shifts correlate at 0.985. The standard deviation of their average is 11.04 minutes. The standard deviation of half their difference is 0.96 minutes. Allowing separate reference levels in each survey, the 16 fits give 5.78–5.93 years and predict a velocity rise of 14.3–17.1 km/s. These fits share observing seasons and a catalogue period. A common timing change has more support than an exactly periodic orbit.

![Independent timing estimates on opposite sides of the orbit](research/extend/agreement.svg)

Each dot compares two disjoint sets of observations in one season. We subtract the mean separately for each survey and each half. The line marks identical timing shifts. In BLG-280041 the halves agree closely, even though the orbital interpretation is sensitive to correlated noise. [Paired shifts](research/extend/split_pair.csv) · [Separate searches](research/extend/split_fit.csv)

### 2 · TrES-2 b challenges a proposed steady decay

![Timing against an early reference clock](research/extend/timing.svg)

The [published central rate](https://arxiv.org/abs/2409.12069) of −5.68 milliseconds per year gives **74.1 seconds** weighted RMS error on TESS after fitting epoch and period on Kepler. A constant period gives **16.5 seconds**. Raw aperture flux and two published reductions of Kepler timings give similar results. The joint rate is +1.18 ± 0.76 ms/year, or +1.14 ± 1.23 with extra error floors. Neither establishes orbital expansion.

The proposed central curvature could fit better if TESS had a target-specific shift of +65.9 ± 11.7 seconds. Sixteen other planets give a conditional pooled shift near +11 seconds with a 95% interval of −4.5 to +26.5, assuming their changes average to zero. Omitting KOI-13 b widens this interval to −24.6 through +34.7 seconds. A universal step of +66 seconds looks difficult to explain this way. Ground-based times, correlated ephemeris uncertainties and individual instrument offsets still require review. [Complete comparison](research/ephemerides/README.md) · [Control ensemble](research/extend/common_clock.csv)

### 3 · Gaia sees a colour-dependent second signal in GD-001749

![Blue and red residual dimming after removal of the main and stronger components](research/extend/colour.svg)

OGLE, TESS and Gaia all show light consistent with the additional 0.94055-day waveform. Removing 70 OGLE dates around the Gaia interval leaves a prediction that reduces cross-validated Gaia G error from 1.49% to 0.51% in 48 measurements. The weaker component has projected semi-amplitudes of **0.800% in blue and 0.336% in red**. The difference spans 0.245–0.672 percentage points in the central 95% of paired block resamples. The plot connects projected model values at the actual phases. This colour dependence offers a way to test the physical source with resolved images and time-series spectra. [Three-band analysis](research/sourcecheck/README.md)

### 4 · BLG-280041 has a less secure companion-like pattern

**Subsequent identification.** [Hong et al. (2022), Table 3](https://doi.org/10.3847/1538-3881/ac4e98) report a 9.5 ± 0.3 year cycle for this system. Treat the pattern as a recovery of known timing variability. See the [later comparison](PREDICTIONS.md).

The second panel in finding 1 shows the 0.3709233-day binary. A conditional eccentric fit across 25 seasons gives **8.86 years**. A simple wave beats a straight line on the last five seasons. The eccentric model extrapolates poorly into the oldest three. Under three-year correlated noise, 4,893 of 8,192 later-only panels matched or exceeded this signal. Keep it as a comparison target. Inferring a third body would be premature. [All model choices](research/extend/orbits.csv)

### 5 · The 1990s eclipses support LMC-07352’s rotating orbit

![MACHO eclipse gap predictions and sensitivity of the joint apsidal period](research/extend/history.svg)

Apsidal motion rotates the direction of closest approach in an eccentric orbit. This changes the fraction of an orbit between the two eclipses. An OGLE-only fit predicted the mean gaps in both MACHO bands to within 0.001 cycles. The earliest blue point to the last TESS mean spans 32.75 years. A joint MACHO and OGLE fit gives **15.20 years**. All 23 fits omitting a 500-day interval gave 15.16–15.23 years. That range measures sensitivity to removing data, not the full physical uncertainty. The two colours share many nights. The older observations for LMC-14013 and SMC-02454 retain discrepancies. [Historical test](research/history/README.md) · [Omissions](research/extend/removals.csv)

### 6 · HAT-P-7 b supplies a positive control

Integrating a [published radial-velocity trend](https://arxiv.org/abs/2505.07927) predicts the component of transit delay due to changing distance. It reduces the TESS error from 260.3 to 9.86 seconds. Sector 82 is 354.0 ± 17.7 seconds late relative to a Kepler line, versus 352.1 seconds predicted. The prior study also used transit information. This is a consistency test with shared data. [Sector predictions](research/ephemerides/predictions.csv)

### 7 · Local drift can reverse direction

![Seasonal measurements in two bulge fields](research/extend/reversals.svg)

The plot follows the nearest continuous half-cycle branch across both surveys. Alternative cycle assignments can shift a whole segment vertically. For BLG-350456 the apparent rate was −0.916 ± 0.023 seconds per year in OGLE-III and +0.185 ± 0.004 in IV. The IV V-band estimate is +0.192 ± 0.051. BLG-306321 also switched from −0.171 to +0.062, with +0.064 in V. Of 69 selected objects with two I-band estimates, 34 changed sign. Even among the 55 with both estimates over five local standard errors from zero, 27 changed sign. This selected sample cannot give a Galactic rate. A short trend alone is weak evidence of irreversible orbital evolution. [All 69 comparisons](research/extend/changes.csv)

### 8 · Extrapolating a strong curvature signal can worsen a forecast

The three panels below use disjoint sets of source IDs. For each star we fit earlier magnitudes, predict later magnitudes and take the median absolute error. The table lists medians across stars. Lower is better. The fixed correction uses the last fitted phase correction and then advances at the fitted mean frequency.

| Panel | Stars | Later points | Constant, mag | Continued curvature, mag | Fixed correction, mag | Fixed wins over constant |
|---|---:|---:|---:|---:|---:|---:|
| Disk IV, day 9400 | 2,402 | 258,358 | 0.04658 | 0.08625 | 0.04378 | 1,370 |
| Disk and bulge III, day 4300 | 351 | 143,873 | 0.01852 | 0.02026 | 0.01712 | 226 |
| Disk IV, day 8150 | 645 | 83,522 | 0.03314 | 0.09375 | 0.04581 | 163 |

The constant-period forecast beat continued curvature in 1,762, 204 and 610 cases respectively. The fixed correction helped on two panels and failed on the third. Differences in sampling, selection, brightness and forecast length prevent a simple causal explanation. Use a separate forecast check before treating a fitted parabola as a physical prediction. [Scorecard](research/extend/scorecard.csv) · [Transfer rule](research/extend/TRANSFER.md) · [Earlier date](research/extend/day8150_0.csv)

### 9 · Neighbouring binaries can mimic extra systems

In five selected pairs under two arcseconds apart, adding the neighbouring period reduced the error in both directions and both time splits. None of 100 frequency offsets beat the real neighbour in any of those 20 comparisons. For GD-439454 and GD-439451, Gaia resolves two sources. Its available G series favours the 0.69507-day variation of GD-439454, with no incremental gain from adding the other period. GD-439451 already has a doubly eclipsing catalogue remark. Blending is a serious alternative to an unresolved multiple. In GD-432922 both templates improve the Gaia fit in one window. It too is already flagged as doubly eclipsing. [Split tests](research/extend/pairs.csv) · [Gaia isolation](research/extend/isolate.csv)

### 10 · Six more Gaia sources distinguish strong and weak eclipse predictions

![Predicted and observed loss in two Gaia windows](research/extend/gaia.svg)

Among 645 accepted band measurements in six fields, the 42 Gaia G points of BLG-116892 closely match the early rotating-orbit prediction. Its held-out calibration RMS is 0.00470 versus 0.01742 for the fixed-orientation comparison. SMC-04686 gives 0.02078 versus 0.02218 for its 29.8-year alternative. Gaia alone gives little leverage in that case. These are independent exposures close to the OGLE dates. [All fits](research/extend/gaia_scores.csv)

## Rejections and the next decision

The 0.49719-day Gaia eclipse interpretation for GD-005881 depends heavily on two visits and failed to transfer to OGLE-III or TESS. Kepler-423 b’s negative drift was matched by at least one planet in 13,471 of 20,000 simultaneous controls. We reject both as discovery leads on this evidence. Missing images and failed lookups remain unknowns.

**Seek a specialist check before any discovery announcement.** First obtain the machine-readable tables for the two [Hajdu et al. timing studies](https://doi.org/10.1093/mnras/stz592) and [their follow-up](https://doi.org/10.1093/mnras/stab2931). Resolve old OGLE identifiers and compare their predicted delays to the latest observing seasons. For BLG-194940 the next decisive measurement would be a systemic radial-velocity curve in phase with the proposed orbit. For TrES-2 b the first priority is a joint refit with original ground-based time standards. For GD-001749 it is identifying which source produces each period.

[Review drafts](research/extend/DRAFTS.md) · [Continuation notebook](notebooks/archive.ipynb) · [Previous survey](NEXT.md)

Ritvik Nayak defined the project and its scientific goals. AI agents implemented the software, analysed the observations and drafted this note. The underlying observations and prior discoveries belong to the credited survey teams and authors. No independent human validation or publication priority is claimed.
