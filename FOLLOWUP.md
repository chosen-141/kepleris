# What the additional observations changed

**Kepler and TESS agree on the transit of Kepler-1517. Its mass remains disputed.** A star’s changing brightness can complicate a planet measurement even when the transit itself is clear. This follow-up identifies a nearby oscillation that explains much of the changing signal in Kepler, tests the explanation in TESS and compares the photometry to published radial velocities. It also measures how often a search pipeline recovers known planets and where it confuses neighbouring stars.

The expanded study supports **no newly confirmed planet, independently validated new candidate or established new class of phenomenon**. It supplies measurements, competing explanations, a contamination catalogue and reproducible tests. The 32 systems in the additional search are already well studied. The evidence does not establish priority over prior literature.

## The main correction

[Kepler-1517 b](research/full/README.md), also listed as KOI-3728.01, was described in the first report as a known planet recovery. The NASA archive calls it confirmed. A [2016 peer-reviewed analysis](https://doi.org/10.1051/0004-6361/201528002) argues for a companion near the boundary between brown dwarfs and stars. The original count was too confident. We count it separately as a disputed transit recovery. The published photometric mass is not an independent measurement in this study.

## Ten results

1. **A repeatable transit.** A linear fit to 250 windows in 17 Kepler quarters and ten TESS sectors gives 5.546085 days. The [timing fits](research/full/ephemeris.csv) support a working timetable. They do not establish orbital evolution.
2. **A nearby oscillation.** Adding a signal near 0.35882 cycles/day to the orbital model reduced the mean squared prediction error in every Kepler quarter when trained on the opposite portion of the mission. An unchanged model performed worse in the [later TESS data](research/full/external.csv).
3. **A spectroscopy discrepancy.** At almost the same predicted phase, two nights of published velocity data differ by 21.6 km/s. Different likelihoods give quite different amplitudes. The [40 observations and mass consistency checks](research/full/README.md) do not settle the companion’s nature.
4. **Seven likely blends.** Lost light favours nearby eclipsing binaries in all six original cutouts and 33 of 34 additional cutouts. Some share pixels, so they are not independent measurements. [Spatial evidence](research/full/SURVEY.md)
5. **A screening resource.** Of 34,032 mission triggers, comparisons to a binary catalogue produced 511 period-and-epoch matches across 482 targets. All available same-period KOI matches are false positives. The [511-row table](research/full/neighbours.csv) is a list of warnings, not a count of new objects.
6. **58 known signals recovered under a two-filter rule.** Among 31 controls used to choose the rule, 31 passed. It then recovered 27 of 30 different controls on the same hosts. [Protocol](research/full/PROTOCOL.md) and [second results](research/full/combined2.csv). These planet labels follow the NASA catalogue. No validation is implied.
7. **A weak dip near Kepler-92.** KIC 6196457 has a trial 21.40466-day signal. Strict cuts yield 27.6 ± 5.2 ppm across 43 windows. A shorter filter failed to retain this period among its ten leaders. The overall search also finds comparable brightening controls. Keep this as a test location only. [Checks](research/full/checks.csv)
8. **KIC 5395645 disagrees with a catalogue period.** The strongest Kepler period is 1.86140 days versus a VSX entry at 1.992. A sum-frequency term helps predict later measurements in 13 of 13 additional long quarters. A simpler direct prediction performed slightly better on average, limiting claims about the physical mechanism. [Study](research/oscillations/README.md)
9. **TIC 271891181’s first brightening was published.** Tu et al. list the Sector 1 and 13 peaks. The fixed search missed their weaker Sector 6 event. It also returned two later events outside the paper’s coverage. Four images favour the target system. [Literature and pixels](research/pulse/README.md)
10. **TIC 231090784’s apparent clock is fragile.** The three peaks span distinct rotation phases. A seven-point average changes the successive-interval mismatch from about two to ten minutes. The corresponding [pixel and activity tests](research/rotation/README.md) favour flares without establishing a periodic source.

## Accounting across both releases

| Quantity | Measured scope |
|---|---|
| Catalogue screening | 200,038 KIC identifiers, unchanged |
| Distinct light-curve products analysed | 994 initial + 750 additional = **1,744** |
| Additional products by mission | 707 Kepler and 43 TESS curves |
| All photometric target labels | 498 KIC and 67 TIC identifiers. At least one cross-mission duplicate is identified. |
| New 32-system search | 569 Kepler products in both filters, 27,522,304 trial periods counted with repeats |
| Synthetic tests | 1,024 transit injections in the original study and 2,100 separate flare injections in the follow-up |
| Planet discoveries, credible unreported candidates, independent new confirmations | 0, 0, 0 |

The [product ledger](research/full/ledger.csv) counts SHA-256 digests only once. Pixel and validation files, catalogue rows, repeated fits and simulated tests are excluded from light-curve counts. The two additional surveys share data. No combined occurrence rate or discovery probability is estimated.

## What could resolve the remaining questions?

1. **Kepler-1517.** Obtain new high-resolution spectra on multiple nights near opposite velocity extrema and inspect line distortions. Resolve the discrepancy between the two archival nights. Test the oscillation and orbital model against independent data with passband-specific terms.
2. **Kepler-92.** Freeze the exploratory period, epoch and duration before examining new photometry. Propagate timing uncertainty and require independent repeat detections, pixel localization and noise tests. Do not use these same selected observations to validate the dip.
3. **Blends and variables.** Check source attribution with a pixel-response model. Compare the KIC 5395645 frequencies with independent short-cadence measurements. Seek additional literature for the two later TIC 271891181 flares.

[Reproduction commands](research/full/RUN.md) · [Original survey](FINDINGS.md) · [Contributions](CONTRIBUTIONS.md) · [Independent student workbook](research/workbook.md)

The computations, source checks and interpretations are AI-generated. Human scientific review remains outstanding. No external research report or message was sent.
