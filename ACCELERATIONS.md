# A 17-hour shift between eclipses in the Large Magellanic Cloud

> **Literature update.** [Zasche et al. (2020)](https://arxiv.org/abs/2008.08362) reported apsidal motion in OGLE-LMC-ECL-14013 and estimated a 40.1 ± 11.1 year cycle. The 17-hour change below remeasures a known effect. [Our comparison of 342 published solutions](research/priority/README.md) finds prior work on 23 of the 68 systems and tests three candidate period revisions.

**KEPLERIS · research note and verification register**  
[Explore the 17-hour shift](https://chosen-141.github.io/kepleris/#rapid) · [68 other systems](https://chosen-141.github.io/kepleris/#cycles) · [Measurement index](research/accelerations/evidence.csv) · [Follow-up list](research/accelerations/priorities.csv) · [Run the analysis](research/accelerations/README.md) · [Independent lab](notebooks/check_clocks.ipynb)

## What changed

In **OGLE-LMC-ECL-14013**, the interval between two eclipses fell from about 35.3 hours to 18.2 hours in 16 years. The stars complete an orbit in about 54.55 hours. It is the spacing of the two eclipses that changed so dramatically. Seven separate estimates follow the same downward trend. An eccentric orbit that slowly turns predicts later measurements better than the alternative timing curves we tested.

Across the two Magellanic Clouds, a model using early eclipse shapes found 223 of 344 large timing changes in the highest-ranked tenth of a separate sample. The result is useful for choosing observing targets. A review of sparse targets led to the 17-hour measurement.

**No new planet or previously unknown phenomenon is confirmed.** All these OGLE stars are catalogued. Some or all timing behaviour may already have been studied. This work supplies measurements, predictions, tests, and a reproducible target list for review. The numerical results come from public observations analysed by AI. Ritvik Nayak set the research objective. We have no independent human validation or basis for a priority claim.

![Rapid evolution of the gap and predictions of the earlier model on separate observations](research/accelerations/rapid.svg)

## Ten findings worth checking

### 1. The strongest sparse-data lead is OGLE-LMC-ECL-14013

At RA 80.620542°, Dec −68.081917°, the measured gap is 0.64771, 0.60488, 0.53390, 0.47869, 0.44834, 0.38645 and 0.33287 cycles across seven windows. The earliest and latest are centred on HJD 2452580 and 2458410. The difference of **17.18 hours** is insensitive to a common phase shift. The model uses 1,262 earlier I-band points. In 85 later I observations the predicted fractional-flux RMS error was 0.0235, versus 0.0569 for two lines and 0.0335 for two independent cubics. Excluding the primary eclipse leaves 64 points, five with predicted losses over 6%. A second filter, V, supplies 125 further checks.

The late advantage survives dropping every individual observation or occupied 60-day block in turn. Outside the primary in V, a cubic timing control slightly outperforms the eccentric Gaussian fit. [Robustness results](research/accelerations/leverage.csv).

The fitted rotation period changes from 59.0 to 51.7 years when the later I observations are included. Do not treat either value as a precisely measured period. Near HJD 2463200 the two fits predict gaps differing by about 3.4 hours. A new season timing both eclipses can test the divergence. Read the [dossier, controls and assumptions](research/accelerations/SPARSE.md).

### 2. Early light curves can help prioritize later observations

We trained a gradient-boosted tree classifier using five shape measurements and the catalogue period. A large change means an absolute shift of at least 0.020 cycles from early to late OGLE-IV I. After excluding the 70 examples that prompted the duration study, we trained on one Cloud and applied the model to the other.

|Test sample|Usable|Large changes|Top 100 hits among usable|ROC area|Average precision|
|---|---:|---:|---:|---:|---:|
|Small Cloud, trained on Large|3,485|401|82|0.930|0.670|
|Large Cloud, trained on Small|7,002|460|85|0.939|0.638|
|Separate sample without a close OGLE-III match|4,953|344|See coverage below|0.889|0.540|

For the additional test 7,071 of 11,753 systems had measurable early profiles, then 2,118 of those failed later quality criteria. Among 4,953 usable systems the highest-ranked 496 contained 223 large changes, a precision of 45.0% compared with 6.95% overall. A simpler ranking using the early offset from half an orbit found 150. The precision sensitivity interval from resampling sky regions was 40.8–49.2% for the classifier. **Before filtering on later coverage**, the first 100 included 51 large changes, 16 smaller changes and 33 unresolved. These are retrospective tests with a catalogue ephemeris that may incorporate late measurements. Scores are ranking aids.

![Cumulative recovery and width direction test](research/accelerations/ranking.svg)

Of 23,083 additional early profiles with sparse late data, 100 were selected for follow-up. Earlier measurements show changes exceeding 0.020 cycles for 31 of the 36 evaluable priorities and 17 of 209 evaluable matched comparisons. A different profile still gives 29 direction-consistent large changes. OGLE-LMC-ECL-01916 and 19727 warrant further work. The rest include upper limits, unresolved cases and previously noted variables. [Design](research/accelerations/TRANSFER.md) · [Cross-Cloud results](research/accelerations/ranking.csv) · [Transfer counts](research/accelerations/transfer.csv) · [Priority checks](research/accelerations/sparse_prior.csv).

### 3. Multiple systems show reversals, with a roughly 15-year example

Among 28,386 systems with adequate early and late coverage, 2,960 were refitted and 931 passed the timing screen, including 19 with OGLE-IV apsidal-motion flags. All are screened measurements. Of 911 stable under a change of eclipse shape, 727 had useful earlier I data. There were 477 strong extensions in the same direction and 70 strong reversals. Shorter windows allowed illustrative periodic fits in 68. When V timing checks were possible, all 24 systems had lower mean absolute phase error with the curved fit than with a straight line. Some had only one V window. Selecting reversals favors curvature.

![Four trial cycles and independent filter measurements](research/accelerations/turns.svg)

**OGLE-LMC-ECL-07352** has an orbital period of 1.33014 days. Eight accepted I windows span 21.06 years. The best trial cycle is 15.075 years, or 15.15 with the alternative profile. Deleting any one accepted timing window yields 14.975–15.250 years. The V error is 0.0022 cycle versus 0.0321 for a straight line. Near HJD 2461700 the model predicts a gap of 0.462 cycle, about 14.7 hours. Other examples are LMC-17433 at 17.10 years and LMC-20608 at 18.30 years. The 100-year grid boundary limits some other cases. [All trials and predictions](research/accelerations/rotations.csv) · [Methods](research/accelerations/METHODS.md).

**Archival prediction test.** We found 27 positional and period matches to older OGLE-II binaries. At an approximate common epoch, 20 signed phase predictions agreed within 0.01 cycle. Using the absolute offset from 0.5, which is unchanged if the first and second labels are exchanged, 26 of 27 agreed that closely. This second comparison followed inspection of the signed differences. Mean absolute error was 0.00391 versus 0.01737 holding the earliest fitted I window fixed. Neither 07352 nor 14013 was in this comparison. [Crosswalk](research/accelerations/legacy.csv) · [Date sensitivity](research/accelerations/backwards.csv).

![Checking timing fits with published OGLE-II phases](research/accelerations/backwards.svg)

### 4. Eclipse durations provide a separate geometric check

A rotating eccentric orbit predicts a linked change in how long the eclipses last. In 67 of 68 timing fits, the difference of widths moved in the expected direction for prograde motion. The count is 60 of 68 with a different profile. Artificial fixed-width pairs sampled at the actual timestamps gave 33 of 68. Using V measurements with timing parameters supplied by I, 43 of 47 usable systems had positive slopes. These tests share some assumptions and the sample was chosen for strong timing changes.

In the larger sample, excluding those 70 initial systems, early IV widths predicted the direction between two *other* epochs, III and late IV. For normalized width contrasts ≥0.04, the rule was correct in **3,319 of 5,261** cases, or 63.1%. The majority class alone gives 54.3%. Resampling 129 sky cells gives a 61.5–64.7% sensitivity range. For smaller contrasts the result drops to 53.1%. Many real changes are below the uncertainty of a single measurement. [Plan](research/accelerations/WIDTH_PLAN.md) · [Detailed results](research/accelerations/directions.csv) · [V results](research/accelerations/vwidth.csv).

### 5. Assuming that a trend continues at half strength improved forecasts

We used position-matched OGLE-III and early IV data to select 612 targets. Of these, 532 passed later measurement cuts. Continuing half the earlier trend improved 384 of 532 predictions over holding the gap fixed. Mean absolute error fell from 0.04827 to 0.03504 cycles, **27.4%**. The improvement ranged from 0.0110 to 0.0154 cycles under sky-cell resampling. Full-speed continuation lost to the half-rate rule on mean error but won on median error. The best multiplier fitted in the LMC, 0.76, helped in the SMC relative to a fixed gap but lost to 0.5 there. [Plan](research/accelerations/FORECAST.md) · [All scores](research/accelerations/scores.csv).

![Timing prediction errors and timing-width consistency checks](research/accelerations/testing.svg)

### 6. A second eclipse pattern changes inside OGLE-LMC-ECL-06746

The catalogue period is 1.6359714 days. An additional 1.369465-day pattern has two minima whose spacing fell from 0.5533 to 0.4264 cycles, about **4.17 hours earlier** between the first and last fitted epochs. We modeled the other variations with six, ten or fourteen harmonics, changed the dip shape, excluded the main eclipse neighborhoods and [fitted all four dips](research/accelerations/fourdips.csv). The change persisted. The shifts in the two pairs' mean times between the final seasons go in opposite directions. [Shorter slices](research/accelerations/tandem.csv) are irregular. There is no secure common outer orbit.

![Motion of the additional eclipse and two extrapolations](research/accelerations/moving.svg)

None of 4,096 fixed-profile, 15-day residual-block sign trials reproduced the endpoint contrast using a separate Fourier estimator. This is a conditional check after selecting the target. In eleven shorter I windows a straight line fits adequately, with weighted squared error 8.99 for nine degrees of freedom at a 0.004-cycle extra error floor. A cosine fits better but its period is poorly constrained. At HJD 2463200 their predictions differ by 0.084 cycle, about 2.8 hours. The line predicts 0.372 and the cosine 0.456. Test these by timing both minima. [Measurements](research/accelerations/drift.csv) · [Alternatives](research/accelerations/trials.csv).

Separately, we revisited 129 residual signals, found 57 with additional shape evidence and [ten alternating-depth leads](research/accelerations/secondaries.csv). In LMC-ELL-03995 the 2.176959-day pair loses about 2.34% and 0.69% in late blended light. In LMC-ECL-04559 a 0.624271-day pair loses 6.39% and 3.06%. LMC-15866 lacks equally strong support for the shallower older dip. LMC-08694 has weaker high-order structure. Two unrelated stars in one aperture could produce these signals. [Flux fits](research/accelerations/fluxfits.csv).

![Observed residual light curves compared with earlier templates](research/accelerations/predict.svg)

### 7. Independent TESS data support two rapidly changing clocks

Of 93 TESSCut cubes, 92 were usable and yielded 485,453 exposures. Fixed OGLE waveforms project with positive sign in all 92. Curved timing beats a separately fitted constant period in 88, including **all 22 sectors wholly after the final OGLE observations**, with 216,499 exposures. Each uses a nonnegative scale estimated from the other TESS sectors. Sector tests share information.

|OGLE clock|Earlier I rate at HJD 2457700|TESS-only local rate near HJD 2459500|Curved timing wins|
|---|---:|---:|---:|
|SMC-ECL-09446|−7,952 s/yr|Ambiguous aliases|6 / 7|
|LMC-ECL-45447|−30.94 s/yr|−29.46 s/yr|43 / 43|
|LMC-ECL-30241|−99.81 s/yr|−81.65 s/yr|39 / 42|

TESS-only fits started near catalogue periods. Deleting one year at a time gave roughly −30.0 to −28.4 s/yr for 45447 and −96.7 to −63.4 for 30241. This second difference may reflect evolution or modelling. Crowded fields contain 20–62 Gaia sources within ten arcseconds. These are field-level detections. [Prediction tests](research/accelerations/predictions.csv) · [Independent fits](research/accelerations/independent.csv) · [Gaia](research/accelerations/gaia.csv).

### 8. The SMC clock extends to 1997, with limits on pure travel delay

The older source OGLE005115.43-730938.7 lies 0.402″ from SMC-09446. In 311 OGLE-II difference-image measurements the fitted period is about 73.644 days versus 73.906 from backward extrapolation. An alternative reduction gives 73.629 days and shares the same photons. Independent later segments run from about 72.69 to 71.50 days. The simple phase law does not extrapolate indefinitely. TESS alone admits conflicting periods, including an apparent positive rate. No merger date follows.

![Earlier observations of SMC-09446 and TESS timing for 45447](research/accelerations/baselines.svg)

We derived a [three-epoch inequality](research/accelerations/BOUND.md) for a constant clock with delay caused solely by one bound Keplerian companion. Timing markers imply conditional mass floors of 223,912, 160 and 93 solar masses respectively in the order above. With timing allowances, two template orders and ±1 cycle in each interval the lowest floors were 102,664, 116 and 48. These numbers test a hypothesis. They are **not inferred companion masses or evidence for black holes**. Changing waveforms, wrong cycle counts or intrinsic period evolution can invalidate the premise. A million simulated orbits checked the inequality. Sixty-five of 69 selected clocks allowed the timing test. [Table](research/accelerations/population.csv).

![Sensitivity of the strongest pure-delay exclusions](research/accelerations/travel.svg)

### 9. KOI-972.02 has moderate independent TESS support

At a frozen 7.82192464-day Kepler ephemeris, 30 TESS events in 12 sectors yield 54.13 ± 16.15 parts per million. The sign is positive in all five annual groups, but alternate detrending weakens it, phase offsets can compete and there are only five groups. The original catalogue candidate has score zero and flags for morphology and saturation. The host and nature remain unresolved. For the established outer planet TOI-4588 b the combined constant-period fit gives 13.118960884 days with a 0.425-second group-deletion sensitivity. [Full dossier](research/orbits/README.md).

### 10. The Kepler-100 transit interpretation is withdrawn

Only about 28 ppm was lost outside the main column compared with about 125 ppm expected. Three of 3,732 stellar injections were at least this discrepant. A large step on that same column four days before strengthens the detector explanation. The earlier dip stays in the record as a useful negative control. [Pixel evidence](research/k100/README.md).

Kepler-192 peak B at 33.339 days remains unverified. A particular companion and shared channel noise are less likely after 17 quarters of pixel checks and 695 comparison files. TESS would recover only about 2.4% of B-size injections at the stated threshold. The separate 37.998-day peak at KIC 9145984 has positive losses in 30 of 33 restored windows. However, 17 of 64 randomized searches matched or beat its normalized dip score. Neither qualifies as a new planet candidate with compelling evidence. [Kepler-192](research/confirm192/README.md) · [Field search](research/confirm192/FIELD.md).

## Accounting and next observations

The [count audit](research/accelerations/counts.json) records **62,728 distinct catalogue targets** and a lower bound of **80,330 light-curve series or products** for these extensions. We read 130,260,729 IV measurements from 65,232 non-contact entries. Of those, 62,613 entered early fitting. Another 64 were included through separate clock studies. Add 51 KIC targets. Series counts use 62,677 IV I series, 16,630 eligible older III series and 1,023 space products, including separate cadence modes or sectors. These can share photons. The totals exclude additional filter checks and overlapping re-extractions. Earlier releases must not be added to them.

Planet-related sensitivity checks include 30,595 Kepler-192 additive evaluations, 11,196 Kepler-100 spatial injections at 3,732 times, 977 edge injections and three KOI-972 injected cadence reductions. These **42,771 evaluations** include correlated trials and analytical responses. The binary simulations and fixed-profile checks are separate. The 39-star Kepler field scan used 3,044,718,519 correlated grid cells. Known controls recovered include Kepler-192 b, c and d and TOI-4588 b. Confirmed new planets, compelling previously unreported planets and established first reports each total **zero**.

Prioritize new timings for 14013, 07352 and 06746, resolve the sources contributing to the two-period fields, and obtain radial velocities for 45447. Compare identifiers against the complete apsidal-motion supplements before claiming originality. Some OpenAlex, SIMBAD, Gaia epoch and additional MAST queries failed. See [methods and sources](research/accelerations/METHODS.md), [reproduction commands](research/accelerations/README.md), [unsent drafts](research/accelerations/DRAFTS.md), [student lab](research/accelerations/WORKBOOK.md), [answer key](research/accelerations/KEY.md) and [contribution record](CONTRIBUTIONS.md).
