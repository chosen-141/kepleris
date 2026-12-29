# Locating eclipses in the NGC 6791 field

> **Subsequent result.** [Hubble and CFHT observations](../resolve/README.md) now strongly favor the faint source near KIC 2569880. The original account below records the evidence available before those observations were analyzed.

**The best unresolved case is the 0.51323-day binary attributed to KIC 2569880.** In five observing quarters, light disappears about 1.5 arcseconds northeast of the associated Gaia star. Images from two ground surveys contain faint light near that position. A blended eclipsing source is a credible explanation. We have yet to resolve that source in eclipse.

Three other Kepler signals favor stars identified in an earlier ground survey over the Gaia counterparts listed in a subsequent Kepler study. A fourth has conflicting evidence. These results concern **which star varies**. The variability was already published.

[Five cases as CSV](candidates.csv) · [JSON](candidates.json) · [76 directions](shortlist.csv) · [Data and reproduction](RUN.md) · [Interactive analysis](https://chosen-141.github.io/kepleris/#cluster)

![Five stellar fields with variable-light positions compared to Gaia and independently reduced IRIS phase curves](directions.svg)

[Additional search in 240 variable stars and the identification of KOI-4909.01](TRANSIT.md)

## Question and prior evidence

A Kepler pixel spans about 4 arcseconds. An eclipse that is easy to detect may come from a neighbor inside the same pixel. This matters for estimating radii, membership and the frequency of binaries in star clusters.

We searched adjacent Kepler target-pixel files covering two cluster fields without using a list of known periods to identify peaks. [Sanjayan et al. 2023, Tables 1–8](https://arxiv.org/abs/2303.07422) already reported variability near **all 46** selected NGC 6791 positions. We matched 265 of 269 parsed table entries to our Gaia extract. The four pulsator comparisons have no tabulated period in that source. They are positional associations. We did not establish the novelty of any pulsation mode. [The NGC 6819 audit](literature6819/README.md) found published counterparts for all 30 directions, including 28 under stricter position and frequency cuts. Counts refer to directions, which can contain several stars.

We concentrated on four disagreements with the Gaia identifiers in the 2023 tables and a fifth case with a large displacement. The selection was exploratory. The second-quarter data for one tile and several diagnostic plots were available during development. We used Q4 and Q13 as later checks after identifying the five directions in Q1–3. The four-year IRIS fits use overlapping Kepler observations. Only the additional telescopes supply independent photons.

## Which star varies?

Each distance is the median of per-quarter separations from the variable light at the Q1 frequency. Periods come from the two-cycle component in the independent IRIS reduction. The displayed Gaia IDs identify **candidate** hosts. The [source table](priority/hosts.csv) includes both stars where available.

| Kepler entry | Fold period (d) | To published star | To alternative | Preferred interpretation |
|---|---:|---:|---:|---|
| 2570289 · V522 Lyr | 0.27902783 | 0.669″ | 0.096″ | Kepler favors 2051293530375014784. Historical positions conflict. |
| 2435971 · V691 Lyr | 0.27182809 | 2.406″ | 0.085″ | Strongest correction. Gaia 2051291228279112448 also varies at the predicted frequency. |
| 2438148 · 09831_9 | 0.29468387 | 1.922″ | 0.117″ | The light follows the faint source 2051105720049095168. |
| 2437760 · 07483_9 | 0.43712941 | 1.523″ | 0.071″ | Gaia 2051105273372213248 is favored. The waveform evolves. |
| 2569880 | 0.51323169 | 1.375″ | — | Unresolved offset from Gaia 2051294629893394176. |

All 17 later-quarter tests of these five signals had larger fixed-frequency amplitudes than any of 100,000 random block sign reversals at each of two block sizes. This tests recurrence conditional on the frequency and on block symmetry. It does not test the identity of the source, establish a discovery probability or calibrate the original all-pixel search. Locations at the fixed Q1 frequencies and those from a simultaneous four-harmonic fit are recorded separately.

- **V691 Lyr.** In 46 clean Gaia G measurements of the alternative source, a blind frequency search peaks at 7.357620 cycles/day. The Kepler prediction is 7.357602. Brightness follows the predicted phase in both time halves. The 2007 position is within 0.35″ of this star. The Gaia variability label alone does not determine the binary type.
- **09831_9.** The 2023 entry places the 7.07-hour wave on a proposed cluster red giant with G = 16.61. The alternative source is G = 20.61, about 40 times fainter. For scale, a circular binary of total mass two solar masses and this period would have a separation of about 2.35 solar radii. A large evolved star would have difficulty fitting. That illustrative mass is not measured. Hubble resolves the pair. The earlier ground position and period independently support the fainter star. Do not transfer the giant's membership or inferred radius to this binary.
- **07483_9.** The ground position supports the G = 20.58 star over the G = 18.06 candidate. The IRIS signal at twice the trial frequency is phase-coherent over four years, with 0.023 cycle scatter in 36-day fits. The fundamental has 0.103 cycle scatter. The variable peak shape and changing phase leave rotation, spots and binarity open.
- **V522 Lyr.** The Gaia separation is only about 0.7″. The brighter star has a high astrometric fit residual and the fainter one lacks proper motion. Historic coordinates favor the bright star. Four Hubble measurements of the fainter component vary in the predicted direction, but the two measured fluxes partially cancel. Aperture cross-talk could mimic that pattern. Keep both identifiers in play.

[Independent ground, Hubble and Gaia checks](priority/README.md) · [Quarter measurements](validation.csv) · [Separate harmonics](harmonics.csv) · [Period estimates and conditional errors](frequencies.csv) · [Phase by interval](phases.csv)

## The unresolved eclipse source

**Search position near RA 290.217617°, Dec +37.857685°**, derived from the median Kepler difference positions. The digits are useful for reproducing the pointing. Real positional errors are several tenths of an arcsecond. Treat the sky position as a search region.

![Two eclipse depths measured northeast of KIC 2569880 and imaging residuals at the predicted position](offset.svg)

### Two ways to locate the missing light

1. Fitting a sine and cosine to each pixel at the original frequency puts the center 1.29–1.66″ from the bright star. Q1, Q2, Q3, Q4 and Q13 use channels 29, 1, 53, 81 and 29. The median separation of the quarterly centers and the distance to the median sky position differ slightly. The fourth harmonic also falls away from the catalog star in each quarter.
2. Direct subtraction of nearby out-of-eclipse samples from the original pipeline pixel flux gives a second check without the Fourier detrending. Across **1,316 usable windows**, deeper and shallower losses land northeast of the star separately in every quarter. The combined quarterly offsets span 1.24–1.78″. The deeper loss is 6.76–8.00 electrons per second in the core versus 5.44–5.89 for the shallower event. Alternation supports the published binary period over the half-period alias. The different depths and crowded aperture make a planetary interpretation inappropriate.

We fitted a single spot to the changing light. The mean image is severely blended. A one-star fit to that mean image is unusable and the reported displacement is relative to an independently calibrated Gaia position. The comparison does not assume all the constant flux belongs to KIC 2569880.

[Alternating eclipse differences](direct.csv) · [Surrounding pixels](wings.csv) · [No close KOI, threshold crossing or TOI](planets.csv) · [Gaia positions](gaia.csv)

### Could the instrument create this displacement?

Five-fold tests of the detector-to-sky mapping gave median radial errors of 0.11–0.14″ and 95th percentiles of 0.56–0.65″. The stars used to fit the mapping are generally brighter and less crowded than the target.

We performed **5,376 image-level injections**. We combined measured stellar profiles, at their original subpixel phases, with the actual Fourier noise images near the eclipse frequency. A single quarter can mislead. In Q1, 21 of 2,008 trials reached the observed radial offset. In Q2, 8 of 520 did. In a resampling calculation that drew one error vector per detector channel, no draw among 100,000 reached the observed four-channel median-vector length of about 1.51″. This model assumes independent channel errors and reuses a finite set of noise realizations. It can miss a common sky blend. Of just **12** calibrators present in all four channels, the largest corresponding displacement was 1.07″. Q13 was excluded from that calculation because it repeats channel 29.

This is an exploratory, selected target. The small common control sample, imperfect stellar profiles and a shared reference catalog rule out a reliable survey-wide false-alarm rate. [Calibration](plate.csv) · [Injection results](injection.csv) · [Common control vectors](common.csv)

### Independent imaging

We tested the Kepler displacement in Sloan Digital Sky Survey frames from 8 June 2005 and in Pan-STARRS images. These are photometric checks on a possible faint neighbor. A residual can also arise from the shape of the brighter star's image, other stars or registration errors.

- **Sloan.** After fitting two light profiles, the second component in the i band was 2.48% of the primary with a local analytic profile and 2.76% with the survey's spatially varying profile. The latter model gives 3.38% in z. The r result changes from +1.74% to −0.27%, so the data do not support a precise color or temperature. The combined red-band score ranks seventh among 350 fields including the target. [Local fit](sdss.csv) · [Survey model](forced.csv) · [Field comparisons](forced_controls.csv)
- **Pan-STARRS.** All five stacks give positive residuals at the predicted displacement. When the direction was allowed to vary at fixed radius, the median response across filters peaked at the predicted angle on a 3° grid. At that fixed direction the target ranked second of 50 using the median standardized response. Six of the 49 comparison stars produced at least as large a response at *some* angle using the shared-scale scan. With radius also free, fitted maxima lie 0.18–0.58″ from the prediction. This supports extra light nearby while leaving chance blends and model errors plausible. [Stacks](ps_stack.csv) · [Positions](free.csv) · [Comparison stars](crossfit.csv) · [Angles](circle.csv)
- **Eclipse test.** We fetched 125 individual Pan-STARRS images. Only 63 met the image and reference requirements, and 56 survived fit-quality cuts. Six fell near predicted minima, five in i. Their median residual was smaller than at other times, but 655 of 1,520 shifted windows with the same count did at least as well after correcting for passband. The data cannot identify which star eclipses. The stacks share photons with these visits. [Visit fits](epochs.csv) · [Timing controls](placebo.csv)
- **Catalogs.** The Gaia, Pan-STARRS and Hubble searches did not yield a secure separate catalog source at that displacement. Hubble coverage is incomplete. The null catalog results supply no evidence of novelty.

**Decisive observation.** Obtain matched, high-resolution images at both minima and at adjacent bright phases in the same red filter. Aim for better than 0.6″ seeing and sufficient depth for a source several magnitudes fainter than the G = 17.87 star. Register on neighboring stars. Ask whether the negative difference peak falls northeast of the named star in both eclipses. Update the ephemeris first, since years of accumulated timing drift matter.

## What is new enough to report?

The defensible contribution is a set of proposed source corrections with quantitative checks and a specific unresolved displacement. Three recover earlier ground positions. The question for follow-up is whether later Kepler identifications should be revised. We did not establish priority for a previously unknown binary, a new planet or a new physical mechanism. The original periods were published. The source assignments and error models need independent review.

[Methods and failure log](RUN.md) · [Report draft](DRAFT.md) · [NGC 6819 prior work](literature6819/README.md)
