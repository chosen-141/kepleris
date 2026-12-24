# How energetic was the 8.70-fold brightening?

**A roughly 10³⁶ erg optical-to-bolometric estimate is plausible for the sector 105 pulse on TIC 197960398 under a hot-continuum model.** What TESS actually measured is a +770.48% rise at BTJD 4222.6970175 and a large integrated excess. The energy depends strongly on the assumed spectrum and source geometry. The same four stars appear in the [pilot](../coolstars/README.md) and [complete survey](../coolstars/extension/README.md) taken together.

## From extra counts to energy

Equivalent duration is the area under the fractional excess curve, in seconds. A 9,211 s equivalent duration means as many extra counts as the reference star produces in approximately 2 hours 34 minutes. The flare can produce these counts in a shorter time. This integral covers only −10 to +60 minutes relative to peak, with a reference median from −60 to −12 minutes.

| TIC | Peak BTJD | Excess (s) | Vega scale (erg) | Radius scale (erg) |
|---|---:|---:|---:|---:|
| 197960398 | 4222.697017 | 9,211 | 1.17 × 10³⁶ | 9.81 × 10³⁵ |
| 124494465 | 4323.884983 | 3,134 | 1.89 × 10³⁵ | 1.94 × 10³⁵ |
| 129740457 | 4188.987356 | 2,920 | 8.60 × 10³⁴ | 8.52 × 10³⁴ |
| 129764950 | 4185.957977 | 610 | 1.02 × 10³⁴ | 9.67 × 10³³ |

These are **isotropic-equivalent** energies for a 9,000 K blackbody excess. The two estimates share measurements and assumptions. They are conditional scales. A face-on Lambertian surface patch would radiate one quarter of that isotropic equivalent. Viewing angle, occultation, extinction, blending and a spectrum changing through the event could all matter.

Define W(F) as the integral of spectral flux F times wavelength and the [HEASARC TESS response](https://heasarc.gsfc.nasa.gov/docs/tess/data/tess-response-function-v2.0.csv). Constants common to both integrals cancel. Adopt [CALSPEC Vega](https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits) at zero TESS magnitude, use d in cm from the inverse [TIC parallax](../coolstars/cohort.csv), and let S(T) be π times Planck radiance per Å. Multiply the equivalent duration by these factors.

1. For the Vega estimate use 4πd² × W(Vega) × 10^(−0.4 Tmag). For the second estimate use 4πR² × W(S(T_eff)) with the catalog radius and temperature. Cool stars have molecular bands that this model misses.
2. Convert the excess to bolometric units by multiplying by σT⁴ / W(S(T)), where T describes the assumed flare continuum and σ is the Stefan–Boltzmann constant.

[All 432 models](scales.csv) also vary temperature from 6,000 to 15,000 K, reference starts, integration endpoints and the response weighting, including energy weighting with [SVO](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=TESS/TESS.Red). For TIC 197960398, ending at +60 minutes gives **5.7 × 10³⁵ to 3.11 × 10³⁶ erg** across both scales. This range is a sensitivity check. No model probabilities were assigned. Count weighting is our reference choice.

The [Gaia DR3 field](gaia_sources.csv) contains a close brightness and position match, 6503059740071544064, with G = 12.77 and parallax 24.79 mas. The catalog positions differ by 1.90″ without epoch correction. Its astrometric fit has RUWE 2.415, a warning that single-star parameters may be unreliable. TESS pixels are about 21″ wide. The [difference image](../coolstars/extension/differences.csv) favors the target vicinity but cannot isolate a close companion. The largest sampling gap through +120 minutes is four minutes. Obtain resolved imaging and simultaneous blue and red high-cadence measurements of future events to constrain blending and temperature. Event priority remains unknown.

## Reproduction

Run from the repository root with NumPy 2, SciPy, Astropy, pandas and requests. The [calibration log](calibrations.csv) records the source files and checksums. The earlier survey tables provide the photometric inputs.

```bash
cd research/energy
python calibrate.py ../../.cache/energy
python gaia.py ../../.cache/energy
```
