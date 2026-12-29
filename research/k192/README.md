# Can Kepler-192’s faint transit-like signals be located?

**The 33.33925-day signal is still unverified.** We find no obvious cataloged source with the same clock and sky position. There is a very specific, unresolved alternative. A much fainter star 1.83″ away could imitate the dip with a modest eclipse. The Kepler pixels distinguish the known deeper planets b and c, but do not settle the source of this signal.

Kepler-192 is KIC 9146018, KOI-584 and TIC 158626833 at RA 287.91791°, Dec +45.592869°. The [original analysis](../newplanets/README.md) labels the three trial patterns A, B and C. Capital letters identify search results. Lowercase letters refer to [cataloged planets](known.csv). B has a fitted epoch BKJD 128.990 ± 0.023, period 33.33925 ± 0.00073 d, duration 5.91 ± 0.57 h and depth 92 ± 15 parts per million (ppm). These are local errors after selection.

![Projected losses and the predicted timing response to an extra planet](location.svg)

**Panel A.** At the zero line the deficit follows the main star. At each diamond it follows the neighboring star. Two approximate interpolation methods show the sensitivity to assumptions about how a point of light spreads across pixels. Error bars use the scatter of off-event controls under the main-star assumption. **Panel B** shows simulations. Dotted lines mark the typical reported error of an individual transit time.

## What could mimic B?

- [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=158626833) records a companion at position angle 137 ± 1° east of north with separation 1.83 ± 0.05″ and LP600 contrast 4.10 ± 0.12 mag. See the [Robo-AO measurement](https://doi.org/10.3847/0004-6256/152/1/18) as compiled by Furlan et al. Treating that contrast as a Kepler contrast gives a flux ratio of 0.0229. A loss of about **0.41%** on the companion could therefore explain B. This ignores color and differential aperture losses. No physical association is assumed.
- The [clock audit](totals.csv) compared 34,032 DR25 events, 9,564 cumulative Kepler objects of interest, 2,876 Kirk binary catalog entries, 6,488 NASA planetary records and 8,183 TESS objects of interest. No period within 0.2% of B appears within one degree. Allowing nine ratios between 1/4 and 4 with a recorded epoch, the best [coincidence](clock_matches.csv) has only 12 of 43 predicted centers inside a half-duration tolerance. It is Kepler-477 b, 3.24° away. These counts refer to predicted times between BKJD 131 and 1592 without coverage weighting. The TOI table is used for periods only. Searches can miss uncataloged binaries and instrumental signals.
- On the bright star, ignoring limb darkening and blending, the square root of the B depth gives a radius ratio 0.00961. For two [illustrative stellar models](conditional.csv) it gives 0.98–1.06 Earth radii and a central circular duration of 5.66–5.89 hours. Compatibility is weak evidence. The [literature searches](papers.csv) cover selected OpenAlex queries, including the 33.34-day keyword, with no established priority. The companion and known planets were already reported.

## Independent constraints from pixels and timing

We used [13 Kepler pixel quarters](projection.csv), Q1–12 and 17, obtained from MAST. The remaining quarters were unavailable in the frozen sample. We transformed the separation through each aperture WCS. After requiring zero flags and finite aperture values, we masked ±0.85 durations around other clocks. A linear baseline on either side, 0.75–1.75 durations away, predicts the flux over the central duration. We required ≥45% nominal coverage in the core and three flank samples on each side. The [differences](differences.csv) use equal event weights.

The contrast estimator has unit response to a shifted median stellar profile and zero to the original, normalizing each over the aperture. The minimum variance weights use off-event pixel differences with an 18% diagonal shrinkage. The star is undersampled, the template contains blended light and a shifted template is approximate. Off-event windows themselves overlap. The [controls](location.csv) use 5,000 resampled averages per signal and kernel, reusing the same random draws for both kernels. Adding the model depth on either component changes the contrast by zero or exactly the injected depth, so the code implements these injections analytically. The midpoint classifier assumes a known depth. Selection on summed flux can favor noise that looks like the brighter star.

For B the 19 surviving windows average 93 ppm lost in the aperture. The cubic estimator puts −36 ± 82 ppm toward the companion, compared with 0 or 93 ppm expected. Linear interpolation gives −62 ± 115 ppm. Even the more favorable cubic model classifies only 75% of injected primary and 70% of injected secondary losses correctly. The much deeper b and c reject the neighbor in all 5,000 cubic control draws for each. A changes sign when dropping one quarter. C disfavors a neighbor in this model but its negative projection, multiple comparisons and weak detection preclude a secure assignment.

**Would a perturbation be visible?** We integrated a Newtonian, circular, coplanar edge-on system from BKJD 100 to 1640 using DOP853. Initial star mass is 0.947 solar, with assumed masses 1, 8, 7 Earth masses for d, b, c. Radial phase was set by the tabulated periods and epochs. We record positive transverse crossings. For each extra-body hypothesis, we subtract the baseline three-planet solution, then fit away the linear ephemeris over the actual [Holczer sampling](../newplanets/observed192.csv). A tighter solver check changes the detrended baseline by less than 0.001 min.

A one-Earth-mass B induces only **0.37 minutes RMS** in c and 0.005 minutes in b, against median timing errors of 10 and 8 minutes. Even a ten-Earth-mass trial gives an ideal quadrature signal-to-noise ratio of 2.39 in c. These [scenarios](timing.csv) do not constrain mass in an eccentric or resonant model. In a naive system of one-Earth-mass bodies A and C are only 0.012 [mutual Hill radii](spacing.csv) apart. Treating those periods as ordinary, separate neighboring circular orbits is implausible. No long-term stability or co-orbital inference follows.

Useful next tests are independent, high-precision observations during B windows with fresh timing estimates, and a calibrated source model incorporating the measured separation and colors. The [short-cadence comparison](../newplanets/summary_cadence192.csv) does not independently establish B.

## Reproduce

From this folder with the repository dependencies installed, use a fresh cache. Archived queries can change over time. Inspect warnings before interpreting changed inputs.

```bash
export K192=cache OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python restore.py survey
python audit.py survey
python locate.py
python perturb.py
python chart.py
python verify.py
```

Run only the last command for the offline checks. The optional `fetch.py` and `snapshot.py` refresh the acquisition manifest in a separate working copy. The [source list](sources.csv) records raw hashes, including the archive responses summarized here.
