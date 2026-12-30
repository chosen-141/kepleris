# Reproduction and measurements

Run commands below in this directory. Python 3.12 and the [pinned packages](../dynamics/requirements.txt) reproduce the environment. The repository contains the small derived data and public URLs. The large raw products are retrieved on demand.

```sh
python -m pip install -r ../dynamics/requirements.txt
python verify.py
export ORBITS=/path/to/dedicated/orbits-cache
export DYNAMICS=/path/to/dedicated/dynamics-cache
python replay.py --fetch
python verify.py
```

Set those paths to existing caches and remove `--fetch` to replay without network access. Use a separate ORBITS folder free of unrelated FITS files. All calculations run on one numerical thread. The replay downloads or checks 78 FITS products and uses one Gaia DR3 cone search. It regenerates the science tables and figures. The input catalog snapshots and query histories stay fixed. `python verify.py` recomputes grouped measurements and checks archive inventory, controls and figures offline using derived data. `python verify.py --raw` additionally expects the original complete cache including ancillary literature responses. Live catalog and metadata replies can change ordering, timestamps or content.

## Archive accounting

The [manifest](manifest.csv) contains unique filenames, spacecraft, target identifiers, cadence classes, quarter or sector q, row counts, source URLs, byte sizes and SHA-256 hashes. The [count summary](counts.json) separates 18 previously used Kepler long-cadence products from 60 additional raw files totaling 272,045,756 bytes. New light curves comprise 14 Kepler long-cadence files, 13 Kepler short-cadence files and 15 TESS SPOC two-minute files. The other 18 are Kepler long-cadence target pixel files. The 897,521 new light-curve samples include 815,756 retained. Pixel-file rows are additional representations of the Kepler exposures, and short and long photon streams overlap. Adding them would overstate the independent exposure count.

| Star | Kepler LC | Kepler SC | TESS two minute | Target pixels |
|---|---:|---:|---:|---:|
| KIC 11013201 | 18 | 7 | 12 | 18 |
| KIC 10482160 | 14 | 6 | 3 | 0 |

The original queries and checksums are in [sources](sources.csv), [TESS listings](tess.csv), [target pixels](pixel_sources.csv), [context](context.csv), [ancillary queries](literature.csv) and [earlier archive references](prior.csv). Files with zero bytes were unavailable. [collect.py](collect.py), [tess.py](tess.py), [pixels.py](pixels.py), [context.py](context.py) and [literature.py](literature.py) record the discovery requests. They can update query ledgers, so use the frozen list in [replay.py](replay.py) for the photometric analysis. [inventory.py](inventory.py) collates the ledgers, parent-study source tables and original raw products into the manifest, [catalog extract](catalog.csv), [paper metadata](papers.csv) and [host ephemerides](literature_periods.csv). It requires the parent archive. OpenAlex keyword hits can include unrelated titles, which are retained to show the query results.

## Reduction and statistical assumptions

Times are BJD on the mission time standard minus 2454833 days, with 2167 days added to TESS BTJD. The Kepler exposures are modeled as 29.4244 minutes or one thirtieth of that for short cadence, and TESS as two minutes. Flux and depths are in parts per million relative to the per-file median. Positive depth means less light. [products.csv](products.csv) distinguishes total rows, finite zero-quality-flag rows with positive quoted errors, and retained rows after clipping. Its photon_ppm field is the median pipeline flux uncertainty, which can differ from the empirical scatter used for weights.

[profile_fit.py](profile_fit.py) starts from PDCSAP_FLUX for the main fit. A separate reduction starts from SAP_FLUX. Median bins of width 0.12 days, then a 13-bin median filter, model the slow background on KIC 11013201. The main fit masks 0.19 days on either side of both predicted midpoints. Within segments of about 14 days, 24 frequencies approximated from Myers et al. Table 3 enter as sine and cosine pairs. Linear amplitude changes are allowed for the first twelve. The aperture variant uses about 22 days, fourteen frequencies and six drifts. Three least-squares iterations reject six robust standard deviations. The final flux cut is the larger of six scatter estimates and 1,000 ppm. The second star uses no pulsation fit, 0.07-day bins, a nine-bin filter and a 0.09-day transit mask.

An event uses up to 0.48 days per side at KOI-972 and 0.25 days at KOI-1170. A window needs at least 65% nominal coverage, adequate samples on both sides, and coverage through at least 63% of the expected first-to-last contact interval. Additional near-transit coverage is required at KOI-972. The other transit is masked. A linear baseline is projected out of the data and the analytic exposure-averaged trapezoid in every window. The [folded points](folded.csv) average residuals first by event in 20-minute bins. The line removal pushes the plotted baseline slightly above zero and the bottom of each dip toward zero. The template undergoes the identical projection in the depth calculation.

For event i define y as the projected flux divided by the file's empirical scatter, and z as the similarly weighted negative unit template. Write gᵢ = zᵀy and hᵢ = zᵀz. Then

    depth = sum(gᵢ) / sum(hᵢ)
    SE = sqrt[J/(J−1) × sumⱼ (Gⱼ − depth × Hⱼ)²] / sum(Hⱼ)

Capital G and H denote sums within each of J independent groups. The [event table](events.csv) stores gᵢ/hᵢ and white_se = 1/√hᵢ. The group formula permits within-group dependence. There are only three short-cadence quarters at KOI-972 and two at Kepler-1739, so their group errors are fragile.

[holdout.py](holdout.py) measures the main depth and an exploratory timing fit within ±48 minutes. [tests.py](tests.py) omits the candidate from the background and pulsation masks for the blind processing variant. It repeats the entire reduction after injecting the candidate shape at the same phase. The DR25 comparison uses 7.82187328 days, epoch 123.49907, duration 3.8417 hours and assumed ingress fraction 0.025. [independent.py](independent.py) instead fits the original corrected TESS data after masking the outer transit, using a local polynomial, twelve sinusoid pairs and the event template simultaneously. No candidate-specific background gap is created. It uses equal point weights and windows of ±0.55 days for a line and ±0.65 days for a quadratic. Results are in [local_1](local_1.csv) and [local_2](local_2.csv). The injection columns there check linear normalization only.

The one-sided sign test enumerates all sector-wise sign changes of G, holding H fixed. [years.py](years.py) combines sectors by the year in the filename before sign reversal. For the sector phase randomizations draw independently from 137 uniformly spaced offsets between 0.84 and P−0.84 days, or 243 for the [local variants](local_shams.csv). Compare sum G / √sum H with 100,000 draws, including the unshifted case in the numerator and denominator. Seed 972 is fixed. These tests condition on the target, ephemeris, processing, available samples and chosen statistic. The same observations enter repeated checks.

## Stellar and spatial tests

[leakage.py](leakage.py) masks both trains and searches cleaned residuals by weighted Lomb–Scargle periodogram from 0.1 cycles/day to 24.45 for long cadence or 80 otherwise, with five samples per resolution element. In addition to the beat frequency, 24 peaks separated by more than two inverse baselines are jointly fitted in sine and cosine. The main result uses residual amplitudes. The raw variant uses three earlier measured intrinsic frequencies and their leading difference frequency in uncorrected-for-pulsation PDCSAP data. For each line, multiply the two-component response of the linear depth estimator by the fitted coefficient vector. The product of their norms bounds the absolute leakage if that line's phase varies but its amplitude stays fixed. Summing these bounds allows phases to vary independently. The bound excludes unmodeled frequencies and nonlinear effects of preprocessing.

[columns.py](columns.py) measures total missing flux and its horizontal moment about the median image centroid. It uses calibrated target pixels, mission quality flags, finite pointing corrections and either the pipeline aperture or the entire collected stamp. Cubic trends, attitude corrections and pulsations are fit outside the two train masks. Each remaining event gives one [depth and first moment](column_events.csv). The ratio of summed moments to summed depths is the missing-light centroid in columns. [locate.py](locate.py) resamples quarters within each spacecraft season 50,000 times, keeping the two train measurements paired. The trimmed variant clips the two event statistics at 4.5 robust standard deviations within train and season. The [orientation](pixel_coverage.csv) comes from the inverse celestial WCS in pixels per arcsecond. To assess clipping, Gaussian profiles of standard deviations 0.5, 0.8 and 1.1 pixels are integrated over collected pixels at the Gaia positions in each quarter. Geometric response summaries are unweighted quarter means. The depth_ceiling field assumes a complete eclipse in the Gaia G band.

## Shapes and times

[shape.py](shape.py) compares a general trapezoid with a spherical circular-orbit model. The latter uses exact projected circle overlap, local quadratic limb darkening in the small-planet approximation and numerical exposure integration. Semimajor axis follows from Kepler's law ignoring planet mass. The two coefficient pairs are (0.3715, 0.2369) and (0.5996, 0.0762). Free parameters are planet-to-star radius ratio, impact parameter and a common time offset within ±45 minutes. The model omits oblateness, gravity darkening and contamination. [profiles.csv](profiles.csv) gives model depths before local line removal. [plane.py](plane.py) fixes the inner impact parameter using equal cosines of inclination, then refits radius ratio and timing. The quarter scatter of model differences is the standard deviation of the quarter contributions multiplied by the square root of the number of quarters. It gives a dependence diagnostic, with no likelihood-ratio calibration.

[crossfit.py](crossfit.py) drops one quarter of events from both Kepler long-cadence trains, refits the outer transit, and derives the shared-plane impact parameter from that fit. Both inner shapes are refit on the remaining quarters and scored on the omitted quarter with only its local baselines projected out. These shape checks condition on the previously estimated ephemeris and preprocessing. The omitted quarters are internal controls. Only the TESS observations give independent mission data.

[timing.py](timing.py) builds event cross-products every minute and uses local quadratic interpolation to fit epoch and period, allowing separate mission depths. It tests wider shifts up to about 108 minutes in TESS using several starting points. TESS-only t0_bkjd stores the equivalent shift at the frozen period. Errors use the leave-one-quarter-or-sector jackknife. Kepler-1739 b is tested at fixed candidate periods by fitting two sinusoid terms alongside a shift and trend, with phase measured from day 850. The slope field gives minutes per 650 days. The reported gains use white-noise weighting and the optimizer is local. Neither gain nor a large amplitude proves a dynamical origin.
