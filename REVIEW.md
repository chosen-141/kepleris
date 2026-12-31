# Two eclipse timing tests for independent review

**KEPLERIS follow-up** · Ritvik Nayak set the research objectives. AI agents performed this analysis and wrote the code and report. Neither a new companion nor publication priority has been established.

**The strongest new evidence is for the timing pattern in OGLE-SMC-ECL-03437.** Its 596-day clock predicted the direction and approximate size of the shifts measured by NASA TESS. The evidence justifies checking the system with spectroscopy. It leaves open why the clock changes.

[Interactive data](https://chosen-141.github.io/kepleris/#phaseCheck) · [Original timing study](PREDICTIONS.md) · [Review drafts](research/clocktest/DRAFTS.md) · [Source code](https://github.com/chosen-141/kepleris/tree/main/research/clocktest)

![OGLE timing predictions against TESS harmonic timing measurements](research/clocktest/independent_phase.svg)

Each point compares the slow OGLE prediction with the phase of a component of the TESS brightness curve in one sector. The diagonal marks agreement. The second and fourth harmonics use the same images. The conspicuous LMC fourth-harmonic outlier is sector 28. All points were retained. [Plotted measurements](research/clocktest/phase_plot.csv)

## A new telescope test of SMC-03437

We retrieved all nine listed [MAST TESScut products](research/clocktest/sources3437.csv). Sector 2 failed the pre-existing image filter. The remaining eight sectors supplied 49,788 measurements. The [previously published project fits](https://github.com/chosen-141/kepleris/blob/91aab6b1f9aeb4331253acbe2feabcb116c3eeee/research/clocktest/cloud_models.csv) and brightness template from OGLE set the phase. We compared correlation with observed dimming without adjusting the TESS phase.

The cycle beat steady and quadratic clocks in **all eight usable sectors** under all four reductions. The median increase over the better alternative was only 0.00267 in the primary aperture. Sector 94 improved by just 0.00022. The three latest sectors, 94–96, are particularly useful because their mean times are beyond the OGLE training interval. A Gaussian fit to the image of the modulated signal gives a median displacement of 1.87 arcsec and maximum of 4.15 arcsec. A TESS pixel spans about 21 arcsec. Subpixel fitting cannot rule out a nearby variable.

To check whether success hinged on the OGLE template, we measured the phase of each harmonic directly in each sector. The second harmonic traces two variations per orbit. The fourth traces finer eclipse structure. A simple delay should move both together. We used the catalogue inner period and five Fourier harmonics. We unwrapped the phase separately for each harmonic and removed an intercept and linear drift independently from data and prediction. A fitted scale of one would reproduce the predicted amplitude exactly.

| System | Sectors / year groups | Second harmonic scale | Fourth harmonic scale | Second harmonic RMS with steady clock → with predicted cycle |
|---|---:|---:|---:|---:|
| SMC-03437 | 8 / 4 | 0.996 | 1.022 | 541 → 155 s |
| LMC-20642 | 38 / 6 | 1.072 | 0.983 | 1,293 → 351 s |

The RMS column uses fixed unit amplitude. Leaving out one year at a time, the second harmonic fitted scales range from 0.91 to 1.10 for SMC and 1.03 to 1.31 for LMC. With the slow variation fixed and the linear baseline fitted to the other years, the median of the yearly median absolute errors falls from 986 to 160 seconds in SMC and from 1,694 to 332 seconds in LMC. We reused the previously acquired LMC sectors. Only four year groups constrain the new SMC comparison, so eight wins do not represent eight independent experiments. Different reductions use the same data. In SMC the fitted fourth-harmonic scale reaches 1.40 in one alternative reduction.

[All sector scores](research/clocktest/tess3437.csv) · [Phase and centroid estimates](research/clocktest/space_phase.csv) · [Aperture and model comparisons](research/clocktest/space_compare.csv) · [Year deletions](research/clocktest/omit_year.csv)

## Can the brightness pattern change instead?

We fitted OGLE III and IV I-band magnitudes directly, without making seasonal timing bins. Each survey gets its own eight-harmonic waveform and brightness offset. Trial clocks include linear and quadratic drift, a sinusoidal common delay, an eccentric Keplerian delay and an opposite shift modulated by the cosine of orbital phase. A flexible shape model allows the first two orbital harmonics to change sinusoidally. This is a limited proxy for spots or changing geometry. It does not include arbitrary surface evolution.

The table shows median absolute errors in thousandths of a magnitude on dates from HJD 2459000. Each model was fitted on earlier measurements. These are retrospective tests because the catalogue, targets and starting slow periods were already known.

| System | Later samples | Steady | Quadratic | Shape changes | Opposite shifts | Circular delay | Eccentric delay |
|---|---:|---:|---:|---:|---:|---:|---:|
| SMC-03437 | 1,683 | 8.65 | 7.73 | 8.07 | 8.64 | 7.20 | 7.18 |
| LMC-20642 | 4,852 | 11.98 | 15.50 | 8.62 | 11.83 | 5.77 | 5.68 |

The common circular delay also beats the four non-orbital comparison models in each of four interleaved year splits for both stars. The improvement over the shape model is clearer in LMC. The slight improvement from eccentricity does not establish eccentric motion. A common intrinsic period variation could mimic this signal.

[All 72 fits](research/clocktest/unbinned.csv) use inverse variance weights with a 0.008 mag floor. At each trial we solve weighted least squares for the shape and apply a soft loss to the standardized residuals in the outer optimization. Slow periods can move by 7% from the prior fit. Interleaved folds use the year index modulo four. These fits probe local model sensitivity, not all possible aliases. For the shape model the second fitted parameter in column a is its slow period. [Implementation](research/clocktest/unbinned.py)

## What to ask an observer

| Target | Epochs, on the 15th of each month | Previous binned models | Direct full-data fits | All direct fits including omissions |
|---|---|---:|---:|---:|
| SMC-03437 | January to October 2027 | +65 to +68 | +72 to +73.5 | +67.7 to +76.3 km/s |
| LMC-20642 | January 2027 to January 2030 | +38.9 to +40.7 | +41.0 to +41.4 | +39.8 to +42.6 km/s |

All entries predict the change in the **common velocity of the eclipsing pair** in km/s, conditional on orbital light travel time. The previous SMC range understated the variation across fitting methods. These are model ranges, not confidence intervals or measured velocities. The dates were selected after considering expected velocity differences. A precise near-zero or opposite change would directly challenge this explanation. First confirm current eclipse phases, then obtain several spectra near both quadratures in each campaign and fit the fast inner orbit. The previous [SMC windows](research/clocktest/quick_windows.csv) and [LMC windows](research/clocktest/windows.csv) require recalculation before scheduling.

## Negative and mixed checks

* **Two additional fields.** Another 86,531 TESS measurements gave six wins in seven sectors for SMC-01775, but its sector 1 peak lies 107 arcsec away. Even LMC-17823, whose timing cycle failed historical tests, won five of seven sectors. It lost badly in sector 98. Short spans can reward a poor long-term model. In all, this extension obtained 24 target-sector products across three fields, of which 22 passed the filters, yielding 136,319 new cadences. [Comparison scores](research/clocktest/challenge.csv) · [Receipts](research/clocktest/challenge_receipts.csv)
* **Gaia and precedence.** The LMC cycle predicts Gaia’s apparent inner period within 0.19 seconds compared with 4.60 seconds for the steady clock. The formal error is 1.39 seconds. Many trial phases fit well. Adding timing curvature to Gaia’s fitted waveform worsened both stars’ RMS. The SMC period comparison is ambiguous. The search of 29 documents and additional catalogue and literature queries did not settle precedence. [Full limitations and sources](research/precedence/README.md)
* **Published table.** Two rows of the 1,536 timings in [Hong et al. 2024](https://doi.org/10.3847/1538-3881/ad10aa) stand out under a separate calculation. Both belong to BLG-314826. The integer field cannot encode the inferred half cycles. A small rounding inconsistency remains. Ask the authors to check the original data before treating this as an erratum. [Independent audit](research/labels/README.md)
* **Kepler planets.** The new search of 60 known multi-planet systems used 3,020,984 retained measurements and 377,625 host-period combinations near small integer period ratios. Only one of 204 eligible dimming predictions ranked in the best 1% against displaced phases, versus two of 209 brightening controls. Kepler-164 and Kepler-341 deserve caution because their ranks weaken under other reductions. **No compelling new planet emerged.** [Search, controls and rejected peaks](research/residual27/README.md)

## Reproduce and review

From a checkout with Python, NumPy and pandas installed, run these offline checks.

```sh
(cd research/clocktest && python audit_review.py)
(cd research/precedence && python verify.py)
(cd research/labels && python verify.py)
(cd research/residual27 && python verify.py)
```

For a live replay first follow the [clock study](research/clocktest/README.md) through the south stage in a separate checkout. Run `bash rerun.sh review` from research/clocktest using those same caches. The three linked companion notes describe their own raw inputs and commands. Published links and results may change with archive versions. The review materials are unsent.
