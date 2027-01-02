# Changing eclipse depths in the Magellanic Clouds

**KEPLERIS • exploratory research release**  
Research direction by Ritvik Nayak. AI performed the computations and wrote this report and software. No peer review or priority determination has been completed.

[Interactive atlas](https://chosen-141.github.io/kepleris/depth.html) · [Evidence for all 47 systems](evidence.csv) · [Coordinates and periods](targets.csv) · [Methods and reproduction](METHODS.md)

**The strongest result is the disappearance of deep dips in OGLE-LMC-ECL-01166.** The strongest independent telescope follow-up is the increasing eclipse signal of LMC-29543. The most interesting possible reversal is LMC-32192. All are already catalogued binaries. The new work measures how their light changes. Neither the physical causes nor the novelty of those changes is established.

![Three systems compared in OGLE and TESS](comparison.svg)

The left panels show OGLE-IV annual eclipse fits with approximate errors, omitting seasons with very little eclipse coverage. The right panels show independent TESS sectors at fixed OGLE phase. A positive value indicates dimming. Each instrument has its own scale. The 2018–2025 TESS window starts after the deep dips of LMC-01166 have faded.

## What survived the search?

* We scored **57,767** OGLE-IV binary records with **127,099,966** usable I-band observations. Of these, 50,959 entered a short-period comparison at matched orbital phases. We [refitted 1,135 systems](refits.csv) with independent primary and secondary eclipses.
* We froze [47 targets](https://github.com/chosen-141/kepleris/commit/8fccc3e5dcf256f4a750d75b195b46f89abab581) before running the new V test. Twelve have a transient flag or a match in Juryšek et al. (2018). **35** passed the I-band cuts without those matches or other OGLE-IV remarks. The survey and earlier KEPLERIS work already examined some of these stars.
* **12/35** passed the [V-band test](validation.csv). A flexible comparison with one year withheld at a time improved in **24/35**. Ignoring orbital phase entirely, **30/35** showed a matching change in the faint tail with a positive lower resampling limit. These are overlapping checks. V and I share an observatory, and the tail calculation reuses I.
* Of 356 TESS target-sector products, 346 yielded fits. We excluded 26 with anomalously low estimated noise. **320** remained, containing **2,504,184 target-cadence measurements**. Eight of 27 evaluable endpoint contrasts agreed strongly in two reductions. Ten selected systems had enough additional sectors to measure separate slopes. [Seven agreed and three declined against an initially positive OGLE trend](trend.csv). A camera exposure-mode check weakened much of this evidence.
* No planet search was performed in this extension. No new planet, companion, precession mechanism or first report is claimed. These counts cannot be used to estimate population frequencies.

## Twenty target results for follow-up

Each entry below describes a measurement or a failed prediction. The list is ordered by scientific question. These are **not 20 discoveries**. Identifiers omit the OGLE and ECL parts. For example, LMC-01166 denotes OGLE-LMC-ECL-01166.

### 1 · LMC-01166 lost its deep eclipses

At a catalogue period of 3.2485053 days, this system produced [52/444 deep observations in OGLE-III](visibility.csv), then 50/448 early in OGLE-IV, 9/92 during the transition and **0/305** from HJD 2456871.91 through 2460456.46. “Deep” means below 95% of that survey phase's median I flux. The lowest late measurement was 97.63%. The early and late medians differed by under 0.5 percentage points. There were 13/106 early and 0/18 late V dips. The V regression failed, and TESS gives no clear detection at the old phase.

We fitted the early eclipses, planted them in the actual late measurements and randomized epoch and frequency within ±1% of the catalogue frequency. **All 100,000 trials** produced at least 13 deep measurements. At half width every trial still produced at least four. At quarter width [19 of 100,000](visibility_trials.csv) missed all dips. The test strongly disfavors simple sampling loss for the original shape. It does not exclude survey clipping, changes in the source of light, extreme narrowing, or arbitrary changes to the clock.

A declining then nearly flat model reduced held-out loss by 60.0% compared with one slope. Its bend remained within HJD 2457050–2457200 on deleting individual years. This is a model transition, not an exact last eclipse. Check original difference images for deep points rejected by photometric cuts. New time-series photometry should cover both predicted minima and adjacent phases.

### 2–11 · Ten intermediate TESS sector tests

[Endpoint measurements](endpoints.csv) use the early and late sectors. The slopes below use **125 other sectors**, excluding the endpoint data. Units are fitted eclipse signal in electrons per second per year. The common sign of both reductions survived every single-sector deletion within each row. The two reductions share pixels. A secular physical trend cannot be inferred from sign agreement alone.

| # | LMC | Extra sectors | Weighted slope | Aperture slope | What changes the interpretation |
|---|---|---:|---:|---:|---|
|2|29543|13|+1.108|+1.006|The weighted endpoint signal grew from 18.04 to 25.22 e⁻/s. Rank correlation in the extra sectors is 0.967. V prediction was weaker than the timing model.|
|3|06409|13|+0.411|+0.374|Both slopes stayed positive after exposure-mode adjustment. Only two late endpoint sectors survived. V prediction failed.|
|4|03096|13|−0.320|−0.231|The weighted signal fell from 7.39 to 4.69 e⁻/s. Both exposure-adjusted slopes remained negative. A Gaia variable lies within one TESS pixel.|
|5|30421|12|+0.772|+0.570|V held-out loss fell 72.9%, the largest improvement among the 35. Allowing exposure offsets erased the TESS slope.|
|6|18295|12|+0.564|+0.449|V passed the initial test but held-out loss rose 12.3%. Two other Gaia variables lie within 21 arcsec.|
|7|35747|12|+0.205|+0.183|The independent slope agrees with the I trend. The exposure-adjusted slope has uncertainty comparable to its size.|
|8|17863|14|+0.320|+0.140|The two apertures differ by over a factor of two. Exposure offsets remove the slope.|
|9|32192|12|−0.130|−0.110|A late decline resolves an apparent contradiction with the earlier rise. The OGLE bend is stable between HJD 2458250 and 2458400 under year deletion.|
|10|32605|14|−0.111|−0.132|The OGLE slope flattens and slightly reverses near HJD 2457650. A broken slope improves held-out loss 24.9%.|
|11|38075|10|−0.120|−0.130|OGLE rises then levels off near HJD 2457650. The TESS decline deserves a crowding check. This is already a [published contact-binary candidate](https://arxiv.org/abs/2410.16427).|

For **32192**, the paired OGLE slope changes from +3.55 to −2.50 percentage points of median flux per year, and the bend improves held-out loss by 17.8%. Its I-band phase-free test is inconclusive and V prediction fails. The bend was investigated after noticing the disagreement. The data do not yet establish a cycle.

Only **29543, 06409 and 03096** retained the same trend at roughly two descriptive error scales or more in both [exposure-adjusted fits](cadence.csv). This is a sensitivity analysis, not a multiple-testing-corrected detection rule. None of these three passed the strict V test. No system cleared every demanding check.

### 12–20 · Where the next observation matters

| # | System | Result and limitation |
|---|---|---|
|12|SMC-04349|The endpoint signal fell from 1.58 to 0.47 e⁻/s. A Gaia neighbour only 0.73 arcsec away makes source assignment particularly difficult.|
|13|LMC-19474|The V model reduced withheld loss by 64.7%. Older OGLE-III data yield primary and secondary amplitudes near 5.4% and 2.5%. Test for changes in dilution across surveys.|
|14|LMC-36004|V loss fell 56.9%. One night accounts for a large part of the score, and TESS endpoints do not settle the question.|
|15|LMC-29322|V loss fell 54.2%. The phase-free I contrast also grew. Verify under higher spatial resolution.|
|16|LMC-29983|V loss fell 47.9%. Nearby Gaia sources contribute about 106 times its G flux within 21 arcsec, making TESS difficult to interpret.|
|17|LMC-13161|V loss fell 43.1% for weakening eclipses. The fitted OGLE-III depths were both about 20%. Other sources dominate the TESS footprint.|
|18|LMC-08811|V loss fell 29.4%. The TESS reductions give weak positive endpoint contrasts below the two-reduction cut.|
|19|LMC-09542|V loss fell 20.2%. Rejection of several suspect cutouts leaves inadequate TESS coverage for the endpoint test.|
|20|LMC-02796|The phase-free I asymmetry shrank by about 10 percentage points. V prediction improved only 1.4% and the V score is sensitive to a single night.|

## What would establish a discovery?

Start with the [coordinates and old identifiers](targets.csv), [crowding audit](crowding.csv) and [literature results](prior.csv). Search coordinate-based ADS, SIMBAD, survey tables, theses and prior identifiers, especially for 01166 and 32192. Verify image-level attribution and photometric cuts with the OGLE team. For the three strongest TESS slopes, obtain resolved multi-band coverage at both eclipses and out of eclipse, then compare moving orbital planes, spots, evolving light ratios and blended sources with physical light-curve fits. A third body requires additional dynamical evidence. No person or agency was contacted.
