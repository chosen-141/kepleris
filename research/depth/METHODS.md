# How to audit this search

[Results](README.md) · [Derived catalogue](evidence.csv) · [Survey hashes and URLs](../magellanic/sources.csv)

## Selection and timing

This is an exploratory, targeted reanalysis. The earlier study had already examined these archives for other effects. A frozen I selection precedes the V calculation in this release. The method, thresholds and follow-up choices are not preregistered. No catalogue-wide false discovery rate follows from these tests.

Use OGLE-III and IV HJD minus 2450000. Phase uses the IV epoch and period. Relative flux is 10 raised to −0.4 times the deviation from the median magnitude within a light curve. It has no absolute calibration between observing phases. Counts refer to binary identifiers, and some fields can share pixels. No access to unpublished measurements was needed.

1. Require ≥450 usable I measurements and adequate phase coverage. Compare the first and last 40% by count in two eclipse windows and a shared baseline. The rank is the smaller absolute standardized change, negative for opposed signs. For periods under 12 days also compare all pairs of count thirds with common phase support in 100 bins. Cells with counts n and m receive weight nm/(n+m). This guards against daily aliases. Search ranks are descriptive.
2. Refit matched score >2.3, first rank >3, Juryšek matches and OGLE transient flags. Use a baseline, sine and cosine terms at orbital frequency and twice that frequency, and two negative Gaussian profiles. Solve linearly conditional on centres and widths. Optimize nonlinear parameters and downweight outliers. Compare fixed profiles and fits with freely moving centres and widths in each third. The errors condition on the shape. See [every refit](refits.csv).
3. Require the strongest comparison to be first versus last, weaker eclipse score ≥5, absolute baseline change <0.016, second cosine change <0.012, widths 0.012–0.055 cycles, centre shifts <0.4 widths, absolute changes >0.018 and free/fixed changes within a factor 0.55–1.60. Baseline-normalized and unnormalized changes must agree in sign. Uneven cadence makes thirds unequal in time.
4. Cross-match [Juryšek et al. tables 2 and 3](https://arxiv.org/abs/1709.08087) by OGLE-III identifier using the survey crosswalk. [jur.txt](jur.txt) has 51 LMC and 21 SMC entries. Include the OGLE-IV transient flag. Other remarks exclude an object from the unflagged set. This screen misses other synonyms and unpublished analyses. [OpenAlex](prior.csv) searches of 59 current or old names yielded only six matching work rows. The topical queries in references.py and individual searches do not establish priority.

## Validation

The I amplitudes dd1 and dd2 are late minus early. For each target, multiply the corresponding signed profile sum by (t−7800)/4500. Fit its scale in V with an intercept, time drift, two harmonics, both static profiles and their first derivatives with constant and time-dependent coefficients. This is a direction test. A unit scale is not required because the passbands and time spans differ. Errors aggregate leverage-adjusted residuals by integer HJD. pNight uses 19,999 random sign reversals of grouped null scores, one-sided with an add-one correction. The noise model requires approximate night independence and symmetry. Its smallest possible p is 0.00005.

The [strict V indicator](validation.csv) requires z ≥3, pNight ≤0.05/47, positive fitted amplitude after dropping any year, positive amplitude with time-varying harmonics and quadratic baseline, and same-sign individual eclipse slopes. Scale, z and pNight are conditional on the I template. They cannot calibrate the full selection. For the 470 [comparison binaries](control.csv), three passed just the z and night thresholds. They are matched on field preference, brightness, depth, sample size and period, not certified constants. The 96,256 [simulations](simulation.csv) at observed V times tested only z >3. Of 24,064 trials each, 28 static and 29 shifting-centre cases crossed the cut, compared with 14,799 at unit injected scale and 19,347 at double scale. They reuse observed residuals and do not measure blind completeness.

[Year prediction](prediction.csv) compares a flexible clock with and without the fixed-direction amplitude trend. Training refits include first-order profile shifts varying quadratically in time and both changing harmonics. Squared errors are capped at 0.08². Gain is one minus total withheld loss ratio. I uses its own selected template and is optimistic. [Asymmetry](tails.csv) uses twice the median minus the 3rd and 97th percentiles before 6700 and from 9000. Use 2,000 independent exponential-weight resamples of 30-day blocks. Orient changes to the I sign. These intervals exclude selection uncertainty. [Breaks](breaks.csv) add a slope change with equal amplitude increments for both eclipses. Refit the 150-day grid inside each training fold. The full fit is marked −999. The 11 systems were selected after inspection.

## Space photometry

[MAST TESScut](https://mast.stsci.edu/tesscut/) supplied 7×7 pixel cutouts. Use quality zero, finite arrays, edge background subtraction and a frame-scatter veto. Approximate OGLE dates by TESS BTJD + 7000 − 0.0008 day. Residual heliocentric versus barycentric offsets preclude precision timing. Integrate over three sub-exposure points. Project out offsets and slopes every 0.6 day. Regress on two orbital harmonics, three exterior pixel modes and the combined eclipse template. Use a 0.77 pixel Gaussian weight at the target and a 1.65 pixel radius aperture. Report relative count-rate response with 0.6-day block errors. Neither reduction separates stars within a pixel. Changing PSF, pointing, scattered light and neighbouring variables are important uncertainties.

The original [screen](space_check.csv) selected nine targets for additional middle sectors. Four others were chosen after the quality audit. Do not use the initial screen for final inference. Of the first 291 fits, 24 with fitted error below 0.10 e⁻/s had central pixel medians below 1 on reacquisition. All 35 ordinary comparison products had medians above 119. [Replayed numerical fits](replay.csv) agree to 0.000001 despite different generated FITS hashes. The post hoc error veto excluded those 24 plus two extension fits. We do not know why those products have a different scale.

[Final endpoint tests](endpoints.csv) use the initial cutouts with ≥2 retained sectors each at sector ≤20 and ≥80. Combine the larger of scatter and propagated error on each group mean in quadrature. Require both signed standardized differences >3 and median peak distance <1.5 pixels. [Intermediate slopes](trend.csv) use disjoint additional sectors where available. The all-sector rows reuse the endpoints. [Cadence fits](cadence.csv) include three exposure-mode intercepts with one time slope and leverage-adjusted errors. Only three of the ten extra-sector slopes remained comparably persuasive. Exposure mode and year are correlated. None of these tests is a formal confirmation.

Gaia DR3 [cone searches](crowding.csv) use the nearest source and sum neighbour G flux relative to it within 2 and 21 arcsec. Queries are capped near 400 and can miss faint or unresolved sources. G is not the TESS passband. [Available Gaia epoch checks](epoch.csv) compare flux with the predicted eclipse shape across 1,000 phase offsets. Missing downloads are not non-detections. No Gaia measurement is used to claim changing depth.

## Reproduction

Use the repository environment and run from research/depth. Use fresh external cache directories with several GB free. Fetch survey data directly from the authors. Live sector listings can grow and timeouts may change the sample. Preserve the published tables before recomputing. Use mast.csv, middle_log.csv and extra_log.csv for the exact sectors and retrieval outcomes. Run verify.py on the released files to check the numerical invariants offline.

```sh
export OG=/tmp/ogle-depth CUT=/tmp/tess-depth OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$OG" "$CUT"
(cd ../magellanic && g++ -std=c++17 -O3 unpack.cpp -lz -o "$OG/unpack" && python sources.py)
for job in screen match model rank select_targets validate years challenge stress tails disappear breaks; do
  python "$job.py" || exit 1
done
python prior.py
python references.py
python neighbours.py
python gaia.py
python -c "from gaia import batch; batch()"
python epoch.py
python space.py
python reduce_space.py
python compare_space.py
python middle.py
CUT=/tmp/tess-pixel-check python pixel_check.py
CUT=/tmp/tess-replay python replay.py
python middle.py --extension
for job in clean trend cadence summary plot atlas verify; do
  python "$job.py" || exit 1
done
```

Credit the Optical Gravitational Lensing Experiment, [Głowacki et al.](https://arxiv.org/abs/2503.15596), Graczyk et al. (2011) and Pawlak et al. (2013). This work uses NASA TESS data obtained from MAST and data from ESA Gaia processed by DPAC. TESS funding is provided by NASA’s Science Mission Directorate. See [Gaia acknowledgements](https://www.cosmos.esa.int/web/gaia-users/credits). Raw survey photometry is excluded from this release.

### Scope of the release

The Gaia time-series service returned usable single-source photometry for only two targets. The G-band correlations with the eclipse template were 0.821 for the known comparison LMC-06464 and 0.989 for SMC-06018. At most these recover the known eclipses. Batch retries timed out. The Gaia neighbour catalogue covers all 47 targets. The 33 historical OGLE-III fits cover 19,467 I measurements. Timing overlap, colour and different sampling prevent a simple conversion of historical depths into rates.

The search used the cached survey archives from the previous KEPLERIS work and newly retrieved TESS products. No funds were spent. The initial three-target and planetary searches are described in the [earlier release](../../ARCHIVE.md). This extension provides no additional planet recoveries or planet candidates. The project did not have the original 102-target list.
