# Three fading returns on TIC 206556679

**TESS recorded a bright flash, followed by three broad crests roughly one stellar rotation apart. The third crest is 3.25 times stronger than a simple exponential extrapolation from the first two.** This unusual flare-like complex is our strongest lead in the new fast-cadence data. A rotating active region with evolving emission is plausible. Repeated heating or a sequence of related flares could also produce it. Priority and the physical mechanism remain open.

The [earlier two-minute screen](../coolstars/extension/search_pulses.csv) treated the first flash and the largest broad crest as two flags. Its four-hour running median absorbed much of the sustained brightening. Here we use the local pre-event level, examine new 20-second products and measure the modulation period outside the event.

![Three successive broad crests and departure from a single exponential forecast](crests.svg)

The top panel shows five-minute medians of corrected light (PDC) and aperture light (SAP). The two products share exposures. The vertical lines use a 148-minute center and the period measured outside the event. Each profile at bottom left is rescaled to its own range. The lower right compares the first Fourier harmonic of each crest with a forecast from A and B. The four markers at each crest are slightly displaced horizontally for readability.

[Selected events as CSV](events.csv) · [JSON](events.json) · [Draft for independent review](DRAFT.md)

## Identification and timing

The target is **TIC 206556679**, Gaia DR3 4910314961376339584 at RA 19.341024°, Dec −57.089068° (2016.0). [Gaia DR3](field.csv) gives G = 15.19, parallax 43.23 ± 0.04 mas and BP−RP = 3.73. The [TESS Input Catalog](../coolstars/cohort.csv) lists a temperature of 2,884 K and radius of 0.153 solar radii. The event was observed in **sector 104, camera 3, CCD 3**. BTJD is barycentric Julian date in TDB minus 2,457,000.

| Stage | Brightest 20 s sample, BTJD | Excess at that sample | Center of positive excess, minutes since flash |
|---|---:|---:|---:|
| Initial flash | 4183.990554 | +93.8% | 1.7 |
| A | 4184.097736 | +258.6% | 144.4 |
| B | 4184.369047 | +30.7% | 523.9 |
| C | 4184.613042 | +13.4% | 902.9 |

These are [local-reference measurements](crests.csv) from corrected light. The [sector 104 fast series](https://stpubdata.s3.amazonaws.com/tess/public/tid/s0104/0000/0002/0655/6679/tess2026137223500-s0104-0000000206556679-0306-a_fast-lc.fits) and [sector 105 fast series](https://stpubdata.s3.amazonaws.com/tess/public/tid/s0105/0000/0002/0655/6679/tess2026164183000-s0105-0000000206556679-0307-a_fast-lc.fits) are public SPOC light curves. The denominator is the median from −120 to −15 minutes. The windows cover −6 to +8, +15 to +330, +340 to +705 and +710 to +1,080 minutes. The centers weight sample times by positive excess. The peak samples in B and C include appreciable noise. Their sustained excess is better represented by the median levels, about +23% and +7% in 20-minute bins. A 310-minute data gap beginning near +1,203 minutes conceals the expected fourth crest. No disappearance at that time is inferred.

**The rotation test.** We masked −200 through +2,000 minutes and removed samples over 5% from their sector median before measuring the quiescent wave. Ten-minute bins, a 97-bin median baseline and outlier rejection precede a Lomb–Scargle scan from 0.4 to 12 cycles/day. A local three-harmonic fit gives **373.387 ± 0.019 minutes** from 20-second corrected light. The uncertainty deletes two-day blocks. [All 12 fits](rotation.csv), spanning separate and combined sectors 104 and 105, both cadences and both reductions, range from 373.33 to 373.48 minutes. Use about 373.4 minutes in practice. The data support a rotation-like photometric period. A binary or a harmonic could complicate that interpretation.

We compared the shape of A with B and C at exactly that spacing. Five-minute corrected light bins within ±125 minutes give correlations **0.890 and 0.809**. Allowing each later curve to slide up to 50 minutes improves the correlations to 0.964 and 0.913, with delays of 15 and 20 minutes. The same trend appears in [both cadences and reductions](morphology.csv). Changes of shape move the inferred center. The delays preclude a precise claim of phase locking or differential rotation.

## A testable departure from simple fading

For a source with identical viewing geometry on each rotation and an intrinsic light output that declines by the same fraction each cycle, the expected amplitude at C is B²/A. This prediction can be checked without knowing the initial brightness or the line of sight.

1. We split rotations into 24 phase bins and measured the first harmonic of their median fluxes. We subtracted the mean complex coefficient from 80 other complete rotations to allow for ordinary variability. All coefficients are available in the [cycle table](cycles.csv). A complete cycle here requires at least 25 fast or four two-minute observations in every bin.
2. In 20-second corrected light, the measured amplitudes relative to A are **1, 0.1004, 0.0327**. The simple forecast for C is **0.0101**. The two successive ratios imply effective fading times of **162 and 333 minutes**. A single fading timescale describes these data poorly. [Amplitudes](replicate.csv) · [Predictions](decay.csv)
3. The projected component along A in each later crest exceeds all 80 off-event comparisons. In 20,000 sensitivity trials we added three independently resampled off-event complex deviations to the three measured harmonics. The central 95% of C/forecast spans **2.69–4.11**. The exercise tests additive variability. It cannot reproduce changes in the emitting region or correct for selecting an interesting event. [Sensitivity](sensitivity.csv)
4. Measuring mean excess above adjacent troughs instead gives C/forecast of 3.06–3.46 over 36 combinations of cadence, reduction, baseline and window width. A whole-sector reference alone can make the net integral in C negative because the local reference level has shifted. Local relief and harmonic contrasts remain positive. [Trough contrasts](trough.csv)
5. A compact surface patch with Lambertian emission has a projected area proportional to the positive part of a cosine plus a constant. In a [descriptive fit](visibility.csv), including one shared phase and an exponential envelope reduced relative RMS error from 0.432 for simple monotonic fading to 0.157. Independent scale factors per crest gave 0.096, and allowing phase offsets gave 0.083. Each crest was weighted by its own scale. These fits use the same selected data and additional free parameters. The independent-scale fit reaches the upper bound on its internal decay time. We cannot infer latitude, inclination or a unique cooling law. [Model curves](models.csv)

### Does the light come from the target?

A plausible contaminant is ASASSN-V J011722.46−570448.0, [VSX 2230923](https://vsx.aavso.org/index.php?view=detail.top&oid=2230923), Gaia DR3 4910314995736077056. It lies roughly 33″ away, has G = 14.59, parallax 2.35 mas and a catalog period of 1.0006 days. Its Gaia parallax rules out a common distance with the target. A TESS pixel spans about 21″.

We multiplied aperture flux by the measured column and row centroids to recover first moments. For each window, the excess moment divided by the excess flux estimates the position of the additional light **inside the measured aperture**. We compared this position with proper-motion-corrected Gaia positions projected using the light-curve file's pixel coordinates. The 20-second phase and pointing model gives offsets of **0.092, 0.068 and 0.041 pixel** from the target in A, B and C, versus **1.71, 1.68 and 1.65 pixels** from the neighbor. These numbers are displacements, not astrometric precisions. In the depleted wings of a stellar image, aperture truncation can pull a neighbor's measured position inward.

All 48 combinations of stage, cadence, reference and pointing treatment favor the target across a [simple Gaussian aperture model](aperture.csv) with widths of 0.5–1.1 pixels. The 3.86 cycles/day wave also falls closer to the target in both sectors. In sector 105 a weaker peak near 0.94 cycles/day favors the neighbor. The measurements leave unresolved companions and profile errors open. [Spatial comparisons](origin.csv) · [Harmonic positions](moments.csv) · [Nine pulse windows](flare_moments.csv)

Among [19 same-detector controls](detector.csv), the largest simultaneous median increases were 4.53%, 2.65% and 1.38%, compared with 221%, 23.8% and 8.5% on the target. Median pointing offsets were below 0.01 pixel and the fractional change in the target's fitted background was below 1% in each window. The controls use the two-minute time series with reference −180 to −15 minutes and windows +90 to +170, +475 to +575 and +855 to +945 minutes. Direct target-pixel files were unavailable during this analysis. A full pixel-level extraction is a priority.

### Energy and interpretation

Over −6 to +1,080 minutes the integrated excess is **24,400 seconds of reference light** in 20-second corrected photometry with a local baseline. The largest time step is 60 seconds. Using [the previous response calibration](../energy/README.md) with a 9,000 K continuum gives **1.35 × 10³⁵ erg** isotropic equivalent. The stellar-radius scale gives 1.43 × 10³⁵ erg. Across 6,000–15,000 K, two cadences, three references and both methods, [calculated scales](energy.csv) range from 6.93 × 10³⁴ to 4.01 × 10³⁵ erg. One broad-band light curve cannot fix the spectrum, visible fraction of a rotating patch or total radiated energy. The reported integral includes any related bursts. It cannot assign all that energy to one eruption.

Rotational modulation of stellar flares has precedent, for example [Ilin et al. 2021, ADS author and title search](https://ui.adsabs.harvard.edu/search/q=author%3A%22Ilin%22%20year%3A2021%20title%3A%22flares%22). The contribution here is the measured sequence and its failure to follow a constant fraction per rotation. A long event revisiting the visible hemisphere, changing magnetic structures and successive episodes of heating are all viable. The first impulsive flash could be a separate flare. Target-specific literature and archive requests were interrupted by HTTP 503 errors, including OpenAlex, SIMBAD, ExoFOP and the full pixel downloads. No first-report claim follows from these gaps. [Successful catalog queries](context_sources.csv) · [Queries to repeat](context.py)

**Most discriminating next tests.** Fit both Gaia stars simultaneously in sector 104 pixels and measure the positions separately near each maximum and trough. Recheck the 373-minute period in other epochs. Monitor both stars separately through several rotations in red and blue bands during future large events. A fresh blue impulse on each broad rise would support reheating. A spectroscopic rotation measurement could constrain allowed surface geometries.

## How unusual is the sequence?

The [paired survey](../coolstars/extension/README.md) supplied 556 two-minute series on 278 nearby cool-star targets. We measured a one-hour mean every five valid samples. TIC 206556679 was **second in peak hour-averaged corrected excess**, behind TIC 197960398. [All maxima](hour.csv)

After noticing the three crests, we searched both sectors of stars with a previously estimated 0.12–1.0-day photometric period. For each prospective start we measured mean light in three successive windows one period apart. Each window is the shorter of 18% of a cycle and one hour. A median of neighboring same-phase rotations estimates the ordinary level. We require at least two measured comparison rotations before and two after. At each stage we took the smaller fractional excess across corrected and aperture light, kept sequences in descending order and ranked by the smallest of the first value, five times the second and fifteen times the third. The procedure tested 82,457 ordered locations in 210 series of 105 stars. It does not require every retained contrast to be positive.

TIC 206556679 ranked first with 0.810 versus 0.051 for the next series. The scoring ratios and thresholds were chosen **after seeing the event**. This comparison indicates scale and supports further scrutiny. It cannot measure a population frequency or give a calibrated probability. [Sector ranking](trains.csv) · [Algorithm](recurrence.py)

## What faster exposures reveal

We intersected 766 previous pulse flags with MIT's 20-second target lists in sectors 104, 105, 108 and 109. This yielded 284 flagged windows in **59 new SPOC products on 32 existing targets**, totaling 5,142,185 finite quality-zero measurements. These are targeted apertures and the flags can include stellar modulation, binary signals and overlapping sources. Fast and two-minute measurements share photons. [File URLs and hashes](receipts.csv) · [Counts](curves.csv)

![Two rapid sector 105 bursts measured in both cadences](impulses.svg)

On the same TIC 206556679 in **sector 105**, a separate burst reached **+186.4%** at BTJD 4222.441115 in 20-second light versus **+55.8%** in the best nearby two-minute point. The mean of the six corresponding 20-second points gives +55.1%. On TIC 67649023 the fast peak at 4222.104366 was **+107.8%** versus +40.7% at two minutes. Six fast exposures give +41.1%. Both pulses have several consecutive bright samples and a resolved decay. These values use a reference median from −60 to −10 minutes. Only one sampled bin exceeds half height in the first example and two in the second. This does not resolve the intrinsic peak width.

We also searched the entire fast sample with a 181-sample median, both signs, 10 robust noise units of height, 8 of prominence, and at least two adjacent bright points supported by both reductions. The noise scale comes from successive differences. With complete cadence for 30 samples on either side, 37 positive flags and no negative flags pass. Relaxing the continuity requirement outside the central seven points gives 137 positive flags and one negative. For an exploratory short-burst subset we additionally required at most three bins above half height in the contiguous peak, at least 5% increase, at least 20 noise units in both reductions and at least three elevated points near peak. Four events passed in complete windows and eleven with the relaxed requirement. The two added cases without a two-minute flag within six minutes are TIC 117880865 and TIC 160329609 (AP Col). Both show a two-minute increase. The latter falls just below 5% when measured with the alternative 60-minute reference. The short events remain screening results with incomplete source checks. [Selected windows](short.csv) · [Exposure comparison](dilution.csv) · [Measurements](rapid.csv)

### Search for quasi-periodic pulsations

[Howard and MacGregor](https://doi.org/10.3847/1538-4357/ac426e) studied short-timescale structure in TESS flares and [Joshi et al.](https://doi.org/10.1051/0004-6361/202554820) searched earlier sectors for stationary oscillations. Our search was sensitive to coherent sinusoids over fixed windows. Short trains with changing phase can escape it.

- We tested **380 two-minute windows** on 106 stars after cuts on brightness and coverage, and **283 fast windows** after requiring a usable peak and baseline and sufficient window coverage. Flag 674 on TIC 112603237 did not yield an eligible fast window. The slower search used 6–30-minute periods from +6 to +126 minutes. The fast analysis used 1–15 minutes from +2 to +62. Each search projected a linear trend and three smooth exponentials out of the sinusoidal templates. We estimated a nonnegative lag-one noise correlation from the trend residual and whitened both the data and templates, accounting for skipped samples. The score is minus the base-10 logarithm of a single-frequency partial-F tail with fixed covariance. It is a ranking statistic. [Two-minute results](slow_scan.csv) · [Fast results](fast_scan.csv)
- The highest fast score was at **13.85 minutes** in the TIC 124494465 brightening. Conditional on that window's fitted noise covariance, 64 of 20,000 simulated Gaussian noise series matched its maximum over 337 frequencies. The leading two-minute result on TIC 259845346, 6.99 minutes, had 243 of 20,000 over 97 frequencies. Neither survives a correction across the tested windows. A pre-event control matched each maximum. Removing the first 12 minutes of the fast fit changed its leading period to 10 minutes. [Conditional tests](stationary.csv) · [Shifted controls](controls.csv) · [Trimming](trimming.csv)
- We injected sinusoids into 64 shifted pre-event windows per cadence at four amplitudes, giving **512 injections at 128 different locations** plus 128 blanks. Requiring the leading period to agree within half an inverse window length in frequency and exceed the respective observed survey maximum in score, we recovered 63/64 fast and 44/64 slow injections at one robust noise unit of semiamplitude. At two units both recovered 64/64. The thresholds were retrospective and the injected constant waves are easier to find than short decaying trains. [Every trial](injections.csv)

**No secure stationary short-period pulsation emerged.** The long event on TIC 206556679 came to light while checking a discrepancy between peak and reference flux. Its timing and fading tests are separate from this short-period search.

## Reproduce

From the repository root, install the pinned dependencies and restore the [paired files](../coolstars/extension/README.md). The offline checks require only the committed tables. Supply the fast cache as the last argument to verify all 63 new download hashes. Without that argument, no downloads are needed.

```bash
python research/qpp/verify.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONPATH=src:research/coolstars
C=.cache/coolstars
S=.cache/qpp
D=research/qpp
python research/coolstars/extension/retrieve.py "$C"
python "$D/fast.py" "$S"
python "$D/series.py" "$C" "$S"
python "$D/scan.py" "$S"
python "$D/scan.py" "$S" --fast
python "$D/calibrate_scan.py" "$S"
python "$D/short.py" "$S"
python "$D/recurrence.py" "$C"
python "$D/blend.py" "$S"
python "$D/giant.py" "$C" "$S"
python "$D/fading.py" "$S"
python "$D/independent.py" "$C" "$S" .cache/energy
python "$D/figures.py"
python "$D/catalogue.py"
python "$D/verify.py" "$S"
```

Use dedicated caches. Keep the frozen Gaia field in place during replay. For a fresh field, literature and pixel retrieval attempt, run `python research/qpp/context.py .cache/qpp --pixel` separately and compare the resulting cache tables with the saved [source records](context_sources.csv). The new code checks the original MIT lists and fast-product digests. Archive revisions or temporary failures can interrupt regeneration. The submitted calculations used the original survey's observation cache and the two public calibration files linked in [the energy study](../energy/calibrations.csv). All analysis, code, figures and interpretations in this extension were generated by AI.
