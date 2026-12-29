# Resolving the 0.51323-day eclipses near KIC 2569880

**A faint star about 1.5 arcseconds northeast of the bright Gaia counterpart is the strongly favored eclipse source.** In the [previous investigation](../stamps/README.md), the Kepler pixels predicted that position, but ground-survey tests gave inconclusive evidence. Individual Hubble images now resolve a star there at two epochs. Follow-up photometry from a third telescope shows the faint component dimming at the phases predicted by Kepler. No comparable modulation is apparent in the bright component.

This is evidence for a **source reassignment**. [Sanjayan et al. (2023)](https://arxiv.org/abs/2303.07422) already reported the period. We have not established priority for identifying the faint source. This is an AI-generated analysis of public data for independent review.

![Hubble images, the variable light measured by CFHT, the four-filter orbital fold and spatial tests](evidence.svg)

**A and B** show Hubble ACS/WFC F814W measurements on an inverse hyperbolic sine intensity scale. East is left. The turquoise circle is centered on the Kepler prediction. The much brighter star below and to the right is Gaia DR3 2051294629893394176. **C** shows the strength of the predicted eclipse waveform in CFHT pixels after subtraction of the brighter profile, with a white cross at its center. The circle marks the prediction relative to the Gaia position. Its 0.32″ radius is a visual guide.

**D** shows individual ground measurements. Each line takes its timing and shape from Kepler with only the height and amplitude fitted per passband. **E** moves the test position around a circle at the predicted separation. **F** compares artificial constant and eclipsing neighbors on the same 44 field stars. The dashed line marks the actual target's inferred signal for comparison with the horizontal axis. The two control axes share the same noise.

## Three separate observations

| Instrument | What it measured | Limitation |
|---|---|---|
| Kepler Q1–4 and Q13 pixels, plus IRIS | Both alternating losses displaced northeast over 1,316 usable windows. [Prior prediction](../stamps/direct.csv) and [clock](../stamps/frequencies.csv) | A pixel spans about 4″. IRIS shares exposures. |
| Hubble ACS, programs 13297 and 17077 | An object in three usable images within 0.048–0.057″ of the predicted position. [Astrometry](hst.csv) | The useful visits fall outside the predicted minima. Hubble establishes the star's presence. |
| CFHT MegaPrime | On 64 g, r, i and z images the faint-to-bright ratio follows the Kepler prediction with r = 0.910 after subtracting passband means. [Photometry](curves.csv) | Seven nights, four with near-minimum observations. Camera conditions and orbital phase can be correlated. |

### Where to point

At MJD 59837.3352, the F814W position is **RA 290.217600°, Dec +37.857685°** in a local Gaia frame. In 2013 it was 290.217609°, +37.857698°. The apparent separation from the proper-motion-corrected bright star was 1.488″ in 2013 and 1.514″ in 2022. The Kepler prediction was 290.217617°, +37.857684°. Its uncertainties are larger than the quoted coordinate precision.

We retrieved individual charge-transfer-corrected Hubble images for four exposures despite an earlier empty Hubble Source Catalog cone. One F475W exposure misses the position at the chip gap. We centroided stars in each usable science extension, matched to Gaia DR3 propagated with proper motion and fitted a local linear correction. There were 60, 76 and 113 calibration stars. Median residuals of retained stars were 0.002–0.004″. Repeated detection at different telescope orientations, epochs and filters strongly disfavors a cosmic ray or a feature of the brighter star's diffraction pattern.

In four-pixel-radius apertures the source gave 57.4 and 55.2 electrons/s in F814W and 40.1 in F606W. The 2022 small-aperture AB magnitudes are approximately 21.58 and 22.48 respectively, before correction for aperture loss, extinction or neighbor light. Each aperture contains one to three flagged outer pixels, none within two pixels of the center. The [centroid sensitivity tests](centroids.csv) vary width, masking and local reference choice. A motion estimate from the two F814W epochs is roughly (−2.8, −5.2) milliarcseconds/year east and north versus (−3.33, −8.34) for the Gaia star. Masking moves the north estimate toward −6. Only [three suitable shared calibration stars](gaia_motion.csv) remain. [Local pairs](local_motion.csv) can include false matches. Neither physical association nor cluster membership is established. Do not use the brighter star's parallax to infer the fainter star's luminosity.

## The eclipse test

We [specified the position, period, expected sign and window](PROTOCOL.md) before fitting the new images. We subsequently added a full-waveform fit and image quality tests. The analysis is retrospective on one previously selected target. The original prediction is based on the second harmonic of a 0.5132317-day cycle. At time t in BKJD the orbital phase is the fractional part of (t − 850) × 1.94843773363 − 0.00368369752949 / 2. The two predicted minima are near phases 0.25 and 0.75. We barycentered CFHT mid-exposure times at Mauna Kea. The Kepler [template](template.csv) uses the median folded IRIS signal after normalizing separate 35-day pieces by their second-harmonic amplitude, then smoothing on a circular grid.

The [exposure list](exposures.csv) includes 290 planned CFHT cutouts, 275 received. The [192 exclusions](skipped.csv) include older mosaic images with field registration failures. We found large coordinate discrepancies in sampled older cutouts. We required at least nine plate matches, an in-field bright source and five or more reference stars with adequate peak counts, isolation and saturation margin. The [83 accepted frames](cfht.csv) use an empirical profile from aligned reference stars. We fitted the brighter and fainter positions together with derivatives of the primary profile and a background plane. We subtracted the median response at the same displacement on comparison stars. The field-star scatter is an image diagnostic, not a full error model.

| Band | Exposures | Near minimum | Mean ratio inside | Mean ratio outside | Change |
|---|---:|---:|---:|---:|---:|
| g | 23 | 5 | 0.91% | 1.30% | −30% |
| r | 26 | 7 | 1.40% | 1.97% | −29% |
| i | 5 | 1 | 1.75% | 2.19% | −20% |
| z | 10 | 4 | 1.89% | 2.96% | −36% |

Here the fixed window extends 0.06 cycles on either side of the minimum in **doubled** phase. These [window averages](amplitudes.csv) include ingress and egress and miss some central times. Fitting all griz frames with one fractional eclipse shape and separate reference levels gives an estimated maximum loss of **46.9%** of the faint component, with a 2.6 percentage point delete-one-night error scale. A mirrored aperture measurement gives 52.8% with a 3.9 point scale. [Comparison](common.csv). These model estimates assume that the brighter star is stable and the profile scales across filters. Differences between methods matter. The data do not measure individual masses or radii.

The 19 ultraviolet measurements are retained. None falls within the fixed minimum window. Their ratios are noisy and can be negative after background subtraction. The unweighted full-template correlation falls to 0.263 with both ultraviolet filters included. The griz subset and the diagnostic cuts were chosen after inspection. The simple harmonic and window comparisons for all and restricted samples are in [fixed.csv](fixed.csv).

## Tests that could have overturned the result

- **Remove the forced position.** We searched a ±2.5″ square with 0.05″ sampling over residual pixels, using only the timing template and the bright center. The [maximum](sky.csv) lies 0.95″ east and 1.10″ north in griz and with all 83 frames. Removing nightly filter means gives 0.95″ east and 1.15″ north in griz. The 48-position [angular comparison](angles.csv) peaks at the predicted angle. This tests localization on the same measurements.
- **Monitor the reference star.** The brighter source's normalized flux has correlation −0.046 with the predicted loss after applying the dimming sign convention. The fainter component alone gives +0.913. The correlation for the ratio remains 0.781 after removing nightly means per band and 0.727 after also accounting for image width, plate residuals, comparison scatter, peak, noise and fit residuals. [Sensitivity tests](robust.csv)
- **Change the times.** Four of 4,000 common shifts including the nominal alignment matched or exceeded its griz correlation. Independently shifting whole nights gave 0 of 100,000 in griz, 1 in 100,000 in g and r, and 1,108 in 100,000 including ultraviolet. These [conditional controls](permutation.csv) assume exchangeability of observing phases. A conservative sign reversal of the seven [within-night slopes weighted by information](nights.csv) gave 5 of 128 at least as large. Just four nights dominate the information. Do not treat any one ratio as a calibrated discovery probability.
- **Inject false neighbors.** At 2,334 usable reference-star and exposure combinations we measured the original cutout, one with a fixed neighbor at 2% of the primary, and one with the neighbor dimming by up to 1% of the primary. They share the same background. Of [44 stars](controls.csv) with adequate coverage, none of the constant injections reached the observed 1.056 percentage point amplitude. The largest reached 0.875. The median recovered varying amplitude was 0.968. The tests reuse empirical profiles and omit additional shot noise. They cannot model every systematic.
- **Use a separate wide-field survey.** In the public ZTF r series 727201200026944 we retained 1,171 of 1,214 measurements across 657 nights using zero catalog flags and a ±0.15 mag cut. After removing annual block means, the [fixed window](ztf.csv) gives 6.0 ± 2.2 millimagnitudes of dimming with night-grouped errors. The full template gives 6.9 ± 3.0 millimagnitudes, but [463 of 4,000 common shifts](ztf_scan.csv) correlate at least as well. The source is unresolved in these data. Only weak supporting evidence follows. [Binned values](ztf_fold.csv)

### Can the earlier images predict later ones?

A retrospective [time split](historical.csv) gives r = 0.916 over 40 griz frames from five nights before Kepler and 0.907 on 24 frames from two later nights. Keeping Kepler’s shape and phase fixed, we estimated one slope and intercept per filter from the earlier images only. Both later filters (g and r) had adequate training coverage. Compared to predicting their earlier per-filter means, squared error fell by 75.5% on those 24 frames. It fell by 56.4% for the mirror-aperture extraction and increased by 8.4% on the bright star. This is a test of amplitude transfer across CFHT epochs. The Kepler waveform was derived from its entire mission.

Leaving one night out in turn reduces squared error by 91.4% for the profile ratios over 54 predictions on six nights. Training required four points and a template range of at least 0.1 for the filter. These requirements exclude sparse combinations, including all ultraviolet measurements. [Aggregate scores](forecast.csv) · [Matched predictions and errors](predictions.csv) · [Unsent review draft](DRAFT.md)

## What remains open

The observations support assigning the published eclipses to the Hubble-resolved neighbor. They cannot distinguish a single close pair at that location from a more complex unresolved blend. Earlier Sloan and Pan-STARRS timing limitations stand. A third-party reduction of the Hubble and MegaPrime frames would test calibration choices. New subarcsecond red imaging through both minima and adjacent maxima could measure the true depths. Refresh the ephemeris before scheduling. The Hubble positional precision does not confer the same precision on the Kepler clock.

The [earlier literature search](../stamps/priority/README.md) did not locate a published reassignment. Six [additional OpenAlex searches](searches.csv) recovered the 2023 report by KIC and Gaia identifier and flagged earlier [ACS parallel-field catalogs](https://doi.org/10.1093/mnras/sty177) as relevant. A prior star catalog entry is possible even if no eclipse was reported. New cross-archive and literature requests were intermittently unavailable, so this update establishes evidence for the association without claiming a first identification.

## Reproduction and credits

From a clean checkout with the repository requirements installed, use a dedicated directory for raw data and intermediate arrays. The [download index](inputs.csv), [CFHT identifiers](exposures.csv) and [retrieval script](inputs.py) record the exact URLs or construct them from CADC identifiers. CADC cutouts can have changing header timestamps. The verifier checks both file and decoded image digests. Changing live catalogs may require inspection. The numerical checks below the replay can also run separately without network access.

```bash
cd research/resolve
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export RESOLVE=cache
python replay.py
python temporal.py
python -m pytest -q test_resolve.py
```

This analysis uses [MAST Hubble](https://archive.stsci.edu/missions-and-data/hst) ACS imaging from programs [13297](https://www.stsci.edu/hst-program-info/program/?program=13297) and [17077](https://www.stsci.edu/hst-program-info/program/?program=17077), [CFHT](https://www.cfht.hawaii.edu/) MegaPrime/MegaCam products served by the [Canadian Astronomy Data Centre](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/), [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3), [Kepler IRIS](https://archive.stsci.edu/hlsp/iris) and the [ZTF public archive](https://irsa.ipac.caltech.edu/Missions/ztf.html) at IPAC. The team thanks the surveys and data centers for their public observations. No direct contact has been made.

For the optional illustrated manuscript, install ReportLab and DejaVu fonts on Linux and run `python manuscript.py` after replay. Set `PAPER` to choose a PDF output path. To rebuild the interactive data, run `python atlas.py`.
