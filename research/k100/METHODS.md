# Methods and audit trail

This is exploratory, post-selection work. The previous [single-transit search](../longtransits/README.md) identified the times. Here the new short-cadence data and target pixels test those times. The formulation of the wing diagnostic followed inspection of the images. Control ranks and injection fractions cannot serve as pre-registered probabilities. Depth is measured in parts per million of the total aperture unless stated otherwise.

## What was acquired

[Inventory](inventory.csv) gives the identifier, row count, bytes, SHA-256 and the name of the corresponding URL table for each of 155 FITS files, totaling 799,083,713 bytes. The Kepler data come from the MAST [public archive](https://stpubdata.s3.amazonaws.com/kepler/public/manifest.txt.gz). We obtained 44 short-cadence light curves for Kepler-100 (1,842,510 rows), 60 long-cadence curves for the four comparison systems (246,474), 21 long-cadence pixel files (82,883), one short-cadence pixel file (42,480), 28 TESS FFI cutouts (194,679), and one Kepler calibration PRF. Some files share observations. One of the 60 long-cadence files was already in the earlier scratch cache, KIC 5005121 Q1, 1,639 rows. The incremental number of these curves is 59. The 140 field fits reuse the previous Kepler sample.

- [Main files](sources.csv) include Gaia DR3, ExoFOP and OpenAlex. [Additional](additional.csv), [other quarters](supplement.csv), [TESS and bibliography](beyond.csv), [PRF](prf.csv) and [previous input catalogs](../longtransits/sources.csv) preserve full URLs. TESS cutout checksums are for the FITS member extracted from MAST's ZIP. Two additional cutout requests, SIMBAD and [an expanded 74-star neighbor request](field.csv) did not return usable products. The latter encountered HTTP 503. The [successful field controls](field_test.csv) use files already available.
- Query results from [OpenAlex](literature.csv) overlap across terms. No search performed establishes priority. Gaia separations use the catalog coordinates and a tangent-plane approximation without epoch propagation. The simple eclipse ceilings in [neighbours.csv](neighbours.csv) use the quoted band, approximate equal aperture throughput and flux ratio 10 raised to −0.4 times the magnitude difference.
- The relevant primary comparison is [Hansen & Dittmann, AJ 172, 164](https://doi.org/10.3847/1538-3881/ae8c32), [paper](https://arxiv.org/abs/2608.23425), especially Tables 7 and 9. Period centers and half-ranges are in [published.csv](../longtransits/published.csv). The [NASA cumulative KOIs](https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+*+from+cumulative&format=csv) give planet epochs, periods and durations used for Kepler-100 controls and vetoes.

## Kepler-100

[edge.py](edge.py) uses linear ramps convolved analytically with the nominal short exposure of 0.02043365/30 days. A quadratic baseline and two independent half-depth crossing times and ramp lengths are fitted by least squares. We vary local half-window, SAP or PDCSAP, quality zero or also allowing the bit mask 8320 (128 and 8192), and ramp duration. We exclude points within one published duration of b, c or d. The fiducial fit uses SAP within 0.77 days of BKJD 389.3235. Moving-block resampling uses 30 consecutive available residuals, wrapped around their endpoints. It preserves only short correlations. The two photometry products are reductions of the same measurements.

The supplementary [edge screen](scmonths.csv) uses 58-cadence means on both sides with nine samples omitted next to each putative edge. Each mean requires 80% coverage. We maximize the minimum signed contrast over SAP, PDCSAP, ingress and egress, seeking a second edge 12–17 hours after the first. Of 1,842,510 records, 1,498,087 pass the mask and flux cuts. With both edges allowed to move ±0.021 days the event gives [169 ppm](scpair.csv), a level exceeded by ten of 44 monthly positive maxima and nine inverted maxima. [Local extrema](scpeaks.csv) include each month's strongest cases. [Edge injections](scinj.csv) are local tests with 16-minute ramps. Of 328 at 300 ppm, 282 reach 169 ppm. Missing coverage can give a sentinel score of −1,000,000. The screen alone gives weak support.

### Is the dimming spatially plausible?

[column.py](column.py) sums pixels with bit 2 in the aperture mask. The brightest median pixel defines the main column. Charge bleed is inferred from the image, the bright pixel’s response and the adjacent rows, without access to detector engineering telemetry. Let D be the fitted aperture loss, W the loss summed over all the other columns, and f their median share of the aperture. Report R = W − fD. For a stellar signal with stable image shape, R should be near zero. Our nominal event fit uses BKJD 389.319, width between ramp midpoints 0.591 d, ramp fraction 0.018 and three subsamples per integration. Regress a constant, linear and quadratic time terms and both pipeline position corrections out of the positive loss template, yielding u. The flux coefficient is −uᵀy/(uᵀu). The pixel sum uses a quarter-level scale. The local image version in [spatial.py](spatial.py) uses a median image within 0.91 days and a slightly different normalization. The two agree to within 1 ppm for the nominal long exposure.

The [column series](column_series.csv) and [control statistics](column_test.csv) use real transits at nominal KOI times and out-of-transit templates every third good long exposure. The 15,926 overlapping comparison placements exclude centers within 0.85 days of the candidate. Quarter code 99 pools controls. Thirteen have R as negative and five also have larger D. The severe Q4 step contributes several overlapping fits. Real planet controls use published durations as approximate template widths and a 0.60-day local half-window. They are timing placements, including weak events.

[spatial.py](spatial.py) additionally sums the core column into a virtual pixel (y = −1) and fits an empirical normalized image. For alternate source locations it uses the [module 18 output 1 response](https://archive.stsci.edu/missions/kepler/fpc/prf/kplr18.1_2011265_prf.fits), combining five calibration images by inverse squared distance. The calibration is approximate. The noise covariance uses comparison placements every 0.12 d, shrunk 20% toward its diagonal. The derivative-based offsets divide by a fitted flux that is sometimes nearly zero. Neither those offsets nor the alternative-template loss differences warrant astrometric confidence regions. The primary test is the direct flux sum. [Long-exposure image](map_pixels.csv) · [Short-exposure image](map_spix.csv)

[fingerprint.py](fingerprint.py) estimates steps with a linear trend and a jump, omitting ±0.005 days about each boundary. The earlier edge is found by a search between 384.6 and 385.31. Its date is approximate. [Step history](step_series.csv) · [Sharp changes](sharpest.csv). Raw-count amplitudes use their own median and include the detector offset. Their numerical scale differs from calibrated flux.

[benchmark.py](benchmark.py) uses the earlier step’s median wing share g to solve for the stellar component S = (W − gD)/(f − g), unconstrained in sign. The fit presumes a linear two-component mixture. A different defect could have a different wing share. Each injection modifies the extracted total and wing sums at fixed pointing. It uses an epoch shifted +0.004 days, ramp fraction 0.023 and a nominal 310 ppm loss. The three wing shares are f, g and zero. The model neither simulates the CCD nor adds new photon noise. Placements are 0.26 days apart outside ±1.35 days. For the step-like injections the central 95% of recovered S in Q4 spans roughly −102 to +124 ppm. This is a recovery diagnostic under that model. The [other target cutouts](other_pixels.csv) include KIC 8874090. Its disparity changes sign with detrending, which leaves the earlier caution intact.

## Aliases and follow-up

[survey.py](survey.py) derives periods from 100 to 1,300 days. At each nonzero integer cycle n a sample t prevents a fully hidden transit if |t − epoch − nP| is less than half the sum of contact duration and cadence duration. We subtract the union of these forbidden intervals. In [windows.csv](windows.csv), edge uses this criterion, contact ignores integration time and center covers an interval of 1.01 cadences. Q2/Q13 flux predictions supersede the screening depths in [aliases.csv](aliases.csv). Those fast fits use the reported duration as an approximate mid-ramp width and a linear trend. The period windows always use full contact durations. A measurement touching a transit need not detect it. The [different masks](first_windows.csv) show interval starts below 600 days only. Multiple-event tests include the second through fourth subharmonics of each observed separation.

[gaptest.py](gaptest.py) uses 32,768 scrambled Sobol samples in each of 18 setups. Uniform draws span epoch offsets ±0.04 days, periods 342.136 ± 0.004 days, ingress length 0.5–2.4 hours and quadratic depth taper 0.05–0.35. Contact durations are 7.5–13.5 h, 11.47 ± 0.13 h or 10.5 ± 0.13 h. The last interval tests sensitivity to the shorter duration mentioned in the text. The symmetric trapezoid with a depth taper uses five integration samples. These are simplified profile priors, without a full physical limb-darkening model.

Each segment has an independent polynomial baseline. For residualized template z and data y, define B = −zᵀy/σ² and Q = zᵀz/σ². We integrate a common signed depth with a broad flat prior. The log weight up to common constants is B²/(2Q) − log(Q)/2. Compare the summed weights with B and Q combined across both segments to those from Q13 alone. The latter comparison places no extra transit in Q2. The Gaussian white-noise scale σ comes from robust successive differences outside ±0.6 days but within 12 days. This neglects correlated trends, possible gap-edge offsets, transit timing variation, shape changes and selection. The likelihood ratio is conditional on those assumptions and gives no posterior odds for the orbital period.

TESS cutouts use the FITS WCS and quality zero, a median background from the faintest 22% of outer pixels, three radii, an eight-MAD-scale clip and local linear fits. BTJD = BKJD − 2167. Sectors with negligible net flux are skipped in local scoring. Only tabulated period centers are sampled in the nominal [alias file](tess_alias.csv), with accumulated half-range dr. The [empirical scatter](tess_control.csv) uses centers every 0.05 days and requires at least 83% of nominal template weight. The quoted single-fit errors assume white noise. No deblending was attempted.

## Replay

From this directory use Python 3.12 with the [same packages](../longtransits/requirements.txt). The offline verifier requires only NumPy and pandas and must run with assertions enabled. It verifies the [release hashes](release.csv), event, maps, controls, injection totals, cadence windows and counters. It does not refit the full archive.

```bash
python verify.py
```

For a full replay work in a separate copy. The acquisition scripts from this run are retained for provenance. Use the frozen successful URLs to avoid retrying failed sources. Restore the previous archive once to supply the KOIs and field controls.

```bash
export LT="$HOME/kepler-long-cache"
export C="$LT" K100="$HOME/k100-cache"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONPATH="$PWD:$PWD/../longtransits"
(cd ../longtransits && python restore.py)
python restore_k100.py
python verify.py --raw
python edge.py
python spatial.py
python column.py
python fingerprint.py
python benchmark.py
python survey.py
python gaptest.py
python controls.py
python figures.py
```

Dynamic metadata and cutout FITS headers can change. The restoration audit reports unavailable or modified inputs. Compare a rerun against the frozen outputs, allowing numerical variation in fitted parameters. Use `verify.py --record` only to prepare a separate new set of release hashes. A repeat cannot establish that the candidate is instrumental with certainty. Independent detector telemetry or a physically resolved repeat would provide a stronger test.
