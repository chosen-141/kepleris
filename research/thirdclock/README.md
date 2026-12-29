# Is the Gaia period for the KOI-3673 field reliable?

**Gaia DR3 2129761101110003200 most likely caught a primary eclipse of the known 6.14281 d Kepler binary.** Its single deep observation was 18 minutes from the Kepler prediction after 432 cycles. That same observation carries 98% of the squared primary template in Gaia's published 0.84954 d fit. The catalog period deserves rechecking. We cannot establish a second binary, rule out an unresolved blend or measure a period from one eclipse.

![Gaia observations near the two Kepler eclipse predictions and the available Kepler light curve at Gaia's shorter period](test.svg)

## Connecting the identifications

Two apertures, KIC 11455484 (KOI-3673) and KIC 11455491 (KOI-178), have primary and secondary [Kepler DR25 threshold crossings](tces.csv) at approximately the same period. The primary occurs at BKJD 135.161 + 6.14281 times integer cycle number in the deeper aperture. Its depth is 88,610 ppm, compared with just 111.2 ppm in the neighboring aperture. The secondary depth ratio is also about 795 to one. The [independent positional comparison](../echoes/matches.csv) places the mean primary difference-image position 0.140 arcsec from the Gaia source. The two primary positions agree to 0.090 arcsec. Their errors can share systematics.

The Kepler eclipsing binary catalog already lists KIC 11455484 at 6.142750 ± 0.000043 d. Gaia DR3 gives frequency 1.177102768 cycles per day and the International Variable Star Index lists Gaia DR3 2129761101110003200 at 0.84954 d (OID 7446332). These two latter entries do not provide independent timing baselines. The period discrepancy motivated this retrospective test.

## What Gaia actually measured

Of 40 [Gaia epoch](inputs.csv) rows, 39 have G measurements, 36 pass the Gaia variability flag, and 35 also have zero noisy flag. We converted JD(TCB) = TimeG + 2,455,197.5 to JD(TDB) with Astropy and subtracted 2,454,833 for comparison with Kepler. No recentering was allowed. See [all 35 visits](epochs.csv) and [flux measurements](bands.csv).

* The faintest G measurement, TimeG 2424.367624, becomes **BKJD 2788.867400**, +17.97 minutes relative to the 432nd predicted primary after the reference epoch. It is the only clean visit within the 6.252-hour primary window. G fell 16.43% relative to the median of the other visits. Red photometer flux fell 20.80% relative to its accepted baseline. The blue measurement was flagged. The red and G channels support a real dimming at the same visit.
* The next observation 4.23 hours later had G = 17.244, back near baseline. Only one other clean visit is in either predicted window. It falls near the edge of the secondary eclipse, at +2.27 hours, and does not show a large loss.
* For a uniformly random relative phase, a single point has a 4.24% chance of falling in the published primary window. A point this close or closer to center occupies 0.406% of the cycle. The latter tolerance was chosen after observing the residual.

We also shifted the Kepler primary template through [50,000 evenly spaced phases](phase.csv). For a Gaussian width of one quarter of the full catalog duration, 196 shifts matched or exceeded the observed dot product with centered G magnitudes. Removing the faintest visit changes that to **31,241 of 50,000**. Widths from 18% to 50% tell the same qualitative story. These tests condition on the chosen field and statistic. They do not account for inspecting multiple stars, and neighboring shifts overlap.

### The short period depends on a single visit

The [published Gaia model](other.csv) contains two Gaussians. At the published primary phase and width, just one of 35 visits samples more than 10% of peak response. This observation supplies **98.0% of the sum of squared primary weights**. In an unweighted intercept-plus-primary fit its leverage is 0.981. The catalog's formal primary depth is 0.30446 mag with a reported error of **52,279,632 mag**. Such an uncertainty indicates an unreliable depth constraint. It does not quantify the probability that the period is wrong.

No single visit can determine the interval between successive deep events. The shallower points do align to some extent with the wings of the selected Gaia model. The [fixed-shape fit](influence.csv) without the deepest point still gives 0.233 ± 0.095 mag at maximum, extrapolated from points with at most 6.95% of peak response. These are in-sample measurements after the Gaia period, width and phase were selected. A corresponding Kepler template is itself 99.97% dependent on this visit by the squared-weight measure. Its stronger basis is the prior Kepler time series.

## Testing the Gaia model on Kepler

One additional Kepler light curve was retrieved, Q17 of the **weakly contaminated neighboring aperture** KIC 11455491. Of 1,556 rows, 1,244 are quality zero with finite time and flux in both products. Four usable [primary event windows](events.csv) give positive corrected depths of 119, 28, 15 and 39 ppm using local straight-line baselines. The four secondary windows are inconsistent in sign. This short quarter alone is weak evidence for the known binary.

After removing one full catalog duration on either side of every known eclipse center, 1,039 samples remain. We converted Kepler times to TCB, folded at the Gaia period, averaged the published primary shape over 17 substeps per exposure and fitted its depth. A centered 1.5 d running median removes slow variations. The nominal phase gives **−39.8 ppm**, with an off-phase scatter of 34.2 ppm. Negative depth denotes brightening. Across 512 trial phases the deepest corrected fit is 70.1 ppm. A ±0.05 cycle neighborhood, comparable to the propagated formal frequency error of 0.048 cycle, reaches only 14.4 ppm. All six [flux and detrending choices](rapid.csv) give a negative fitted depth at the nominal phase. See the [folded measurements](fold.csv).

We multiplied the measured corrected flux by synthetic Gaussian depressions before detrending. At each input depth we tried 64 evenly spaced phases and selected the deepest of 256 fits at the known Gaia period. We counted matches within 0.02 cycle of the injected phase.

| Peak aperture loss | Matches out of 64 |
|---:|---:|
| 0 ppm | 3 |
| 50 ppm | 25 |
| 100 ppm | 56 |
| 150 ppm | 64 |
| 200 ppm | 64 |

The [injection results](injections.csv) disfavor a strong persistent signal of the published shape in this aperture. The test cannot translate a Gaia magnitude depth directly into a Kepler aperture depth. Contamination, the point spread function, changing aperture losses, eclipse shape and passband all matter. The same noisy time series underlies every injection. The zero-depth row compares one noise peak to 64 hypothetical phases. The test measures sensitivity at a fixed period.

## Reproducibility and limitations

[Archive receipts](inputs.csv) and [additional catalog requests](other.csv) give exact URLs and SHA-256 hashes. Data sources include [MAST](https://archive.stsci.edu/missions-and-data/kepler), [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [Kirk et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/151/68), [Gaia DR3](https://gea.esac.esa.int/archive/) and [VSX](https://www.aavso.org/vsx/index.php?view=detail.top&oid=7446332). Archive failures left 25 requested Kepler products unavailable, including all eight for the deeper aperture. No ZTF light curve was obtained. The failed rows represent missing data. The narrow literature query is insufficient to establish priority.

Run `python verify.py` for offline arithmetic and consistency checks. For a replay from this directory with the repository dependencies, use a fresh cache. FITS hashes must match. Dynamic catalog responses may change, including timestamps in VizieR headers.

```bash
cache=$(mktemp -d)
python fetch.py "$cache"
python other.py "$cache" --published
python check.py "$cache"
python inject.py "$cache"
python figure.py
python verify.py
```

The strongest discriminant would be a second deep eclipse measured directly on the Gaia source at a time when the two predictions differ. Until then the 6.14281 d identification is favored and the short catalog period is unverified.
