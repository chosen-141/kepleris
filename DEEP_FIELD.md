# Which star actually changed?

> **Subsequent result.** [Hubble and CFHT observations](research/resolve/README.md) now strongly favor the faint source near KIC 2569880. The original account below records the evidence available before those observations were analyzed.

**The leading unresolved result is a displaced eclipse near KIC 2569880.** Light disappears about 1.5 arcseconds northeast of the star associated with a known binary. We measured the displacement in five Kepler quarters. Sloan and Pan-STARRS images show excess light nearby, but their timing does not establish that this light eclipses. This is a specific source to test with sharper images.

The strongest resolved result concerns **V691 Lyr**. A different star from the one associated with the signal in a 2023 study varies at the predicted frequency and phase in independent Gaia observations. Two additional proposed corrections also agree with earlier ground observations. Another investigation connects a rejected Kepler planet alert to an eclipsing binary and explains a striking change in its apparent depth.

**Discovery accounting** — zero new planets, zero independently validated new candidates, zero compelling planetary signals with established novelty and zero confirmed discoveries of previously unknown phenomena. This work identifies three probable catalog association corrections, two unsettled source assignments in the primary five-field sample, and additional follow-up questions below. No priority claim has been established for the measurements. Published variability is counted as known even when the identification is disputed.

[Live sky maps](https://chosen-141.github.io/kepleris/#cluster) · [Public code and data](https://github.com/chosen-141/kepleris) · [Previous report](FOLLOWUP.md) · [Contribution record](CONTRIBUTIONS.md)

## Ten results worth investigating

1. **KIC 2569880.** Across 1,316 usable windows, both alternating minima of the 0.51323169-day binary lie northeast of the named star. The [difference images and 5,376 injection tests](research/stamps/README.md) favor a real displacement. The available common calibration set covers only 12 stars. Six well-measured Pan-STARRS visits near minimum do not beat the timing controls.
2. **V691 Lyr.** Kepler's variability position is 0.085″ from Gaia DR3 2051291228279112448 and 2.406″ from the published counterpart. Across [46 independent Gaia G visits](research/stamps/priority/README.md), the predicted 0.271828-day double wave explains 74% of the variance with free phase. Correlation at the prescribed phase is 0.856. This is the best supported reassignment.
3. **Two more probable host corrections.** The Kepler signals on KIC 2438148 and 2437760 land within 0.12″ of fainter Gaia stars. These also agree with ground-survey sources 09831_9 and 07483_9. The bright giant associated with the first need no longer explain the 7.07-hour modulation. V522 Lyr remains ambiguous. [Five cases](research/stamps/candidates.csv)
4. **KOI-4909.01 and V31.** We recovered alternating deep and shallow eclipses near KIC 2437884. A [3.306406-day period](research/stamps/TRANSIT.md) connects a historical eclipsing binary, a half-period alert on a neighbor and the full-period Kepler pipeline detection. A separate brightness wave near 3.23 days survives removal of both eclipses. A planet interpretation is disfavored.
5. **An apparent 2.65-fold change explained by observing geometry.** V31's primary depths follow the same rank order in all four complete spacecraft roll cycles. Accounting for the orientation cuts held-out squared error by 84%. Raw aperture losses vary much less. This [repeatable extraction effect](research/stamps/seasonal.csv) illustrates why interpreting a change in depth as changing orbital geometry can fail.
6. **TIC 197960398.** TESS recorded 8.70 times the reference flux in sector 105. All 12 measured aperture pixels brightened. The excess through one hour after peak corresponds to 9,211 seconds of reference flux. A [hot-continuum calculation](research/energy/README.md) gives an isotropic-equivalent scale near 10³⁶ erg. The temperature, source multiplicity and emitting geometry are uncertain.
7. **TIC 206327797.** In a seven-sector fold at 0.223864155 day the deeper of two minima switches sides between sectors 29 and 95. Pixel phases favor this star over its brighter neighbor. Starspots, binarity and ambiguity in counting cycles across the gaps remain relevant. [Eight-year comparison](research/coolstars/extension/README.md)
8. **TIC 124494465.** The sector 109 peak reached 4.32 times the baseline. The excess centroid is 0.115 pixel from the expected position. A neighbor is only 0.494 pixel away. Both this flare-like pulse and the sector 105 event occurred in previously catalogued variables. [Position measurements](research/coolstars/extension/differences.csv)
9. **Kepler-1517.** Two oscillation frequencies differ by 0.35882312 cycles/day, within 0.00000006 of the 112 ppm wave near twice the orbital frequency. This [frequency relation](research/companion/README.md) predicts both halves of Kepler. It leaves causation open. If the orbital sine term were entirely due to Doppler beaming, one model would require 76.8 Jupiter masses. Independent spectroscopy is essential before assigning a mass or planetary classification.
10. **Kepler-92.** The 21.40466-day feature is 27.9 ± 5.2 ppm in long-cadence Kepler, 19.3 ± 10.4 in overlapping short exposures and 43.8 ± 85.2 in TESS. A 21.615-day fold competes on largely different events. [Only 25 of 1,024 centered TESS injections](research/kepler92/README.md) passed versus nine blanks. TESS has insufficient sensitivity to rule out the signal. No new planet is established.

## Exactly what was counted

| Measurement | Scope |
|---|---|
| Catalog screening | 200,038 distinct Kepler catalog identifiers across the project, unchanged. The earlier owner sample was unavailable. New comparison samples were independently selected from archives. |
| Analyzed light curves | 1,744 previous products + 564 TESS + 22 additional Kepler-92 products + 240 IRIS + one Gaia G series = **2,571**. This extension added 827. |
| Targets | 738 KIC, 347 TIC and one Gaia label = 1,086 identifiers in the photometric tally. Cross-mission aliases, multiple extractions and blended apertures preclude an exact count of distinct physical sources. |
| Additional pixel products | 79 Kepler cluster tiles, 13 TESS stamps and one Kepler-92 pixel product. Additional imaging includes five Sloan frames, five Pan-STARRS stacks and 125 individual exposures. |
| Cluster discovery screen | 56,000 Q1 pixel series, 210 local maxima, 76 selected directions. All have literature counterparts, including [30 in NGC 6819](research/stamps/literature6819/README.md). 13,708,874 IRIS measurements entered the follow-up. |
| Nearby cool stars | 278 paired-sector targets, including the 63-target pilot. With extra sectors and a control neighbor, 564 light curves and 8,265,261 samples. Of 98 initial dip flags, 79 repeated. |
| Known signal recovery | Earlier two-filter test recovered 58 of 61 catalogued controls. The paired screen recovered four confirmed TOI signals or harmonics, 134.01, 455.01, 1078.01 and 1201.01. Independent TESS data also recover Kepler-92 b and c. Counts have different selection rules. |
| Artificial signal tests | 1,024 earlier transit and 2,100 earlier flare trials, 5,376 spatial injections and 1,024 new Kepler-92 placements = **9,524** placements across different experiments. Reusing offsets with timing drift, phase controls, permutations and bootstrap draws are excluded from this sum. |

The [photometry tally](research/totals.json) deduplicates by product digest. It cannot remove shared photons across reductions, e.g. short and long cadence or IRIS and Kepler pixels. Screened catalog rows need not have corresponding analyzed time series. [Recompute the tally](research/tally.py) from the repository root. The wider list of rejected and weak detections remains available in the linked tables.

## What to do next

- **Resolve KIC 2569880 first.** At RA 290.217617°, Dec +37.857685°, compare red images at both eclipses and just outside them. Aim for better than 0.6″ seeing. Update the ephemeris before scheduling. A repeatable difference centered on the bright Gaia star would challenge the displacement hypothesis.
- **Check the proposed identifications independently.** Refit the pixels with a spatially variable response and several simultaneous stars. Test the V31 prediction on an independently reduced, resolved light curve. Use continuum colors during a future flare to narrow the energy scale.
- **Break orbital degeneracies.** For Kepler-1517 use phase-resolved velocities and line-profile changes. For Kepler-92 test both competing periods with fresh high-precision photometry.

## Reproduction and scope

This additional run began at 09:21:35 UTC on the workspace clock. The scientific analysis, website deployment and main checks were complete within 58 minutes. Packaging and verification continued within the hour. No paid resources or external outreach were used. All new calculations and interpretations were AI-generated. The original three TESS case studies, student workbook and answer key remain separate.

The run used Fourier searches, Lomb–Scargle scans, robust detrending, box least squares of both signs, integrated transit and eclipse templates, harmonic regression, timing and velocity fits, pixel subtraction, image registration, profile fitting, signal injections, blocked validation and thermal response integration. Exploratory ranks, conditional error bars and phase controls do not establish discovery significance across the survey.

Use the pinned [dependencies](requirements.txt), then follow the [field replay](research/stamps/RUN.md), [paired sectors](research/coolstars/extension/README.md), [energy calculation](research/energy/README.md), [Kepler-1517](research/companion/README.md) and [Kepler-92](research/kepler92/README.md) commands. Processed measurements are included. Raw files are reacquired from public archives. The following checks use saved results.

```bash
export PYTHONPATH=src:research/coolstars OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python research/tally.py
python -m pytest -q tests research/full/test_followup.py research/rotation/test_rotation.py research/independent/test_independent.py research/stamps/test_stamps.py research/stamps/test_v31.py
python research/oscillations/verify.py
python research/kepler92/checks.py
python research/companion/verify.py
python research/stamps/transit_pixel/check.py
```
