# Observing brief · OGLE-LMC-ECL-08817

**Review recommendation** · Request an independent re-reduction and check the December 2026 window before interpreting the three events as one orbit. This is a candidate for technical review. No companion or planetary interpretation is established. No one has been contacted.

| Field | Value |
|---|---|
| OGLE position, J2000 | 05h 09m 39.76s, −68° 54′ 29.5″ (77.415667°, −68.908194°) |
| OGLE field | LMC510.10.91, formerly LMC110.8.33 and LMC_SC11_331582 |
| Other identifiers | TIC 40344898, MACHO 79.4779.32, Gaia DR3 4661263169558499840 |
| Known system | OGLE eclipsing binary, catalogue period 5.9606016 days, I = 14.741 |
| Source context | [Gaia hot-star model](gaia_models.csv) gives B, about 29,700 K and log g ≈ 4.03. Multiplicity, metallicity and blending limit interpretation. [SIMBAD photometry](optical.csv) gives B−V ≈ −0.065. |
| Evidence | [Identifiers](identifiers.csv) · [Eight SIMBAD references](bibliography.csv) · [Neighbour positions](neighbours.csv) · [OGLE bins](event_bins.csv) · [TESS differences](kernelseries.csv) |

## Observed times

Times below are HJD or approximate HJD. TESS is converted from BTJD with an approximate offset. Half-depth on the way down is directly comparable across the gaps. There is no measured mid-eclipse time for either TESS event.

| Measurement | Half-depth time | Evidence |
|---|---:|---|
| September 2018 | 2458365.9994 | TESS 2, before a 1.48-day gap |
| June 2021 | 2459373.2884 | TESS 39, before a 1.02-day gap |
| March 2024 | 2460380.5210 | OGLE-IV, fitted in magnitudes |
| March extrapolation from TESS | 2460380.5773 | +0.0564 day, about 81 minutes late |

The spacing estimate is the second TESS time minus the first. The TESS events were picked using OGLE. The apparent timing match is partly selected. The reference TESS half-depth estimates use separate ramps in the five-day pre-gap fits. [Other reductions](variations.csv) shift the March difference by hours.

## Two reasons to resist a fixed eclipse interpretation

- **Timing history.** The extrapolated center for November 2004 is HJD 2453330.6253 with the OGLE shape offset. A normal measurement at 2453330.6891 contradicts a deep core under every baseline and aperture variant tested. If this is one evolving system, changing eclipse geometry or timing could matter. Those hypotheses have not been fitted. [Historical coverage](history.csv)
- **Shape.** In an independent comparison in relative flux, the fitted March ingress lasts 0.325 day, versus 0.833 and 0.798 day in the two TESS series with the five-day weighted neighbour correction. A shared duration of 0.762 day worsens the weighted residual sum from 194.7 to 225.0, mostly in OGLE. Nonuniform errors, correlations, selection and incomplete coverage preclude a formal significance claim. [Duration comparison](sharedshape.csv)

A constant-speed opaque disk no larger than a uniform background star gives RMS residual 0.00591 in relative flux over 56 OGLE measurements. Allowing extra constant light does not help. A linear limb-darkening coefficient of 0.5 increases the residual to 0.00680. A larger occulting disk covering a source that contributes about 7.5% of the light gives 0.00370, close to the descriptive trapezoid at 0.00347. **The larger model hits the upper radius-ratio bound of 30.** That parameter is unconstrained. This comparison indicates that a sharp edge fits better within the tested assumptions. It cannot identify a star, disk, blend or planet. [Fits](shapes.csv) · [Optimization repeats](shape_trials.csv)

## A falsifiable check

Use the two TESS times alone after date selection. The proposed half-depth times follow HJD ≈ 2459373.2884 + 1007.28897 × E, with E = 0 in June 2021. Center dates add the 1.071-day offset from the OGLE shape. Use generous margins because the shapes disagree.

| Test interval | Approximate center | Proposed action |
|---|---|---|
| 11–17 December 2026 | HJD 2461388.94, 14 December | Check independent archives, including any unreleased OGLE and ground-based images. The available target series do not cover this test. |
| 13–19 September 2029 | HJD 2462396.23, 16 September | Obtain multicolour time series, with comparison nights outside the window. |
| 17–23 June 2032 | HJD 2463403.52, 20 June | Longer-term check if the earlier tests support continued monitoring. |

These are conditional search windows, not promised eclipses. A clean null with appropriate precision in the predicted core would further damage the stable-repeat model. A positive result should be localized in difference images before combining epochs. [Time extrapolations](edges.csv)

1. Obtain the original OGLE images, reference frames, seeing and flag history on all five nights around March 2024 and at the 2004 test point. Verify a stationary negative difference source with respect to the target and nearby stars.
2. Check the TESS full-frame images and spacecraft attitude and background records on both sides of the gaps. Fit the calibrated TESS pixel response function and a Gaia-informed scene model. Reprocess without learning corrections from the candidate dates.
3. In the conditional windows, aim for 10–20 minute cadence and precision better than 0.01 mag with at least two filters. Use independent sites or survey streams. Obtain out-of-event reference coverage and keep non-detections.
4. If associated with the binary, use multi-epoch spectroscopy to measure the ordinary orbit and look for extra components. The long spacing is close to 169 times the catalogue period (1,007.342 days). Near-integer proximity after a wide search is weak evidence.
5. Resolve priority with coordinate and alias searches in ADS, the OGLE tables and remarks, MACHO, TESS and triple catalogues. The references include prior classifications. SIMBAD bibliography is incomplete by construction. No indexed article search can establish that a signal is unpublished.
