# Which source dims every 3.3064 days near KIC 2437884?

**The primary signal is consistent with Gaia DR3 2051293427302195584.** A smaller dip near half phase strengthens the case for eclipses involving a luminous companion. Its position is less certain. The data leave open an unresolved blend near the target and do not establish a planet.

![Primary and secondary sky projections and empirical secondary profile](signal.svg)

The two maps show mean projected losses in unfiltered Kepler pipeline pixels. Each map has its own scale, normalized by its maximum. Pale colors indicate larger losses. White rings mark Gaia sources, the black cross is the target, and the red diamond is the best position. The profile measures flux loss in units of the primary image. The raw and trend-corrected series use the same exposures.

## Pixel measurements

We extracted a 7 × 7 pixel image around the target in Kepler superstamp 100000931 for quarters 1, 2, 3, 4 and 13. These measurements use the same Kepler observations as the IRIS search with a separate extraction. We used its refined period 3.306417 d and epoch 132.405 BKJD. Each window compares the mean within ±0.025 d with a line interpolated between the mean times and images on each shoulder, 0.08–0.16 d before and after. All three groups require two or more samples. Pixel differences are positive for dimming.

| Phase | Eligible windows | Positive target projections | Mean target projection | Best offset east, north |
|---|---:|---:|---:|---:|
| Primary 0 | 93 | 93 | 4.648 ± 0.147 | −0.125″, +0.250″ |
| Half phase 0.5 | 90 | 62 | 0.579 ± 0.149 | −0.750″, +1.125″ |
| Control 0.25 | 96 | 50 | −0.033 ± 0.148 | Unconstrained |
| Control 0.75 | 97 | 47 | 0.041 ± 0.146 | Unconstrained |

[Joint results](joint.csv) are in projected electrons per second. The projection uses a Gaussian core of fixed width measured from each quarter's plate calibrators. We remove a constant sky and normalize the template to unit Euclidean length. Therefore the projection differs from an aperture sum. Raw radius-1.5-pixel aperture sums give quarter means of 9.36–10.40 electrons per second for the primary. The raw inputs are pipeline FLUX with the [direct extraction](../direct.py) quality mask, retaining corrected cosmic-ray flags. The second analysis uses the [detrended residual cubes](../extract.py). We limit each pixel to four robust standard deviations either side of its per-stack median before projecting. Quoted errors are standard errors across windows.

**Position.** We fit the [parent plate model](../astrometry.py) from its cached calibrators. The joint map maximizes the mean projection across window images for a common sky position using steps of 0.125″ within ±5″ per axis. In 1,000 within-quarter event resamples the 95th percentile displacement from the peak is 0.28″ for the primary and 3.26″ for half phase. The bootstrap holds clipping, PSF widths and plates fixed. [Calibration errors](../plate.csv) alone have 95th percentiles 0.56–0.65″. Per-quarter free Gaussian fits to the primary lie 0.24–0.86″ from the target. Correcting temporal trends shifts the joint primary peak to (0.000″, +0.125″).

**Neighbours.** [All 13 other Gaia sources](neighbors.csv) within 12″ and brighter than G = 21 give weaker primary projections. The nearest, Gaia DR3 2051293427295781760 at 3.43″ north, gives a primary projection lower by 2.345 ± 0.157. At half phase the difference falls to 0.072 ± 0.182. The secondary cannot be confidently assigned between these sources. Coordinates use the parent Gaia field propagated to approximately 2009.5.

**Secondary.** We also projected each quarter's flux onto that quarter's observed primary difference image, removing its spatial mean and scaling by its squared norm. At exactly half phase the mean relative depth is **0.139 ± 0.028** in raw pixels and 0.130 ± 0.026 after detrending. Every quarter contributes a positive mean. Of the [160 trial phases](profile.csv), 122 lie more than 0.20 d from both conjunctions. The largest raw mean among those is 0.084. Nearby trials overlap and are correlated. The exploratory peak near half phase is at 0.50625 with relative depth 0.175 ± 0.030. Its raw spatial peak is (−0.375″, +1.000″) with a bootstrap radius of 2.93″. Neither the apparent timing shift nor these conditional errors establish eccentricity.

## Reproduction

From `research/stamps`, use the prepared field cache, including the original compressed target-pixel files, calibration samples and the Gaia cone. Scratch arrays stay under the cache.

```bash
export OPENBLAS_NUM_THREADS=1
mkdir -p cache/transit_pixel
python transit_pixel/locate.py cache/transit_pixel
python transit_pixel/joint.py cache/transit_pixel
python transit_pixel/profile.py cache/transit_pixel
python transit_pixel/figure.py cache/transit_pixel
python transit_pixel/check.py
```

The paired raw and residual CSVs contain per-window **aperture** sums, clipped mean difference images, and free Gaussian quarter fits. Low-amplitude controls also return fit coordinates because the optimizer always finds a maximum. Their coordinates have no source interpretation. The final offline check verifies counts, flux summaries and paired spatial scores.
