# Nearby cool stars in TESS sectors 104 and 105

**Two striking brightenings and a field with changing contributions from unresolved sources merit follow-up.** No new planet, new class of object or previously unreported event is established. TOI-244 b, a known planet, was recovered in a sensitivity test after the first search selected a spurious period.

![Two event light curves, the changing ratio between two overlapping apertures, and the sensitivity of the TOI-244 b search to quality filtering](observations.svg)

## What was actually searched

The [TIC](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html) query selected **18,439 distinct catalogue entries** with temperature 2,400–4,000 K, radius 0.07–0.65 solar radii, parallax 20–1,000 mas and TESS magnitude 5–14. These are catalogue estimates. The cuts favour nearby cool dwarfs, with no independent stellar classification. Pairing the public two-minute target lists gave [278 eligible stars](cohort.csv), 185 in both sectors 104 and 105 and 93 in both 108 and 109.

We analysed the **first 63 distinct TIC entries in both sectors 104 and 105**, 126 SPOC light curves and 1,941,740 finite, quality-zero observations. Sector 104 provided 988,777 measurements for the search and sector 105 provided 952,963 for validation. The archive returned HTTP 503 partway through retrieval. When access returned we prioritised all 63 second-sector checks and nine target-pixel files. The [status record](availability.json) documents the incomplete selection. This TIC-ordered sample cannot give an unbiased occurrence rate.

The [internal rules](PROTOCOL.md) were written before inspecting the target light curves. The original [search table](search.csv) and [pulse list](search_pulses.csv) retain weak and rejected detections. We froze search results before examining the [second sector](check.csv). Later diagnostics, including changes to masking, were exploratory. No score includes a full look-elsewhere correction.

## Two intense positive events

| Two-minute light curve | TIC 129740457 | TIC 129764950 |
|---|---:|---:|
| RA, Dec in degrees | 35.23467, −37.43741 | 35.57622, −36.86433 |
| 2MASS | J02205631−3726146 | J02221828−3651516 |
| Peak BTJD | 4188.987356 | 4185.957977 |
| Corrected increase | +302.57% | +138.94% |
| Aperture increase | +294.33% | +138.22% |
| Equivalent duration through +60 minutes | 2,920 s | 610 s |
| SPOC estimated target light fraction | 0.981 | 0.995 |
| Centroid shift (column, row) in pixels | +0.041, +0.094 | +0.036, +0.117 |

Peaks are **increases** over a pre-event median from −60 to −12 minutes. The first corrected flux reached about 4.03 times its reference. For [alternative baseline starts](amplitudes.csv) at −40 and −90 minutes, the corrected increases range from 302.2 to 303.3% and 138.8 to 139.0%. The automated running-median residuals are smaller. Equivalent duration integrates fractional excess starting ten minutes before the peak. Extending the upper bound to +120 minutes gives 3,186 and 679 seconds, respectively. These measures depend on the baseline and the sampled decay. We did not extrapolate flare energies.

Both pulses rise and then fade across multiple cadences. No samples within ten minutes of either peak were flagged. The respective aperture increases of 2,928 and 900 electrons/s exceed the corresponding median-reference background changes of 16 and 5 electrons/s. All [14 other sampled stars](concurrent.csv) on camera 4, CCD 3 showed absolute median changes below 1% around each event. The pointing corrections changed by less than 0.008 pixel per coordinate at peak. The larger centroid shifts motivated the difference imaging below. A stellar flare is plausible. SAP and PDCSAP share the same exposures.

The [VSX cone](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=35.2346682%20-37.4374098&-c.rs=45) associates the first star with a BY variable, OID 1543383. That classification does not identify this particular event. The [second star](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=35.5762239%20-36.8643301&-c.rs=45) is also a BY variable, OID 1543384, with a reported period of 0.226 days. See the [72-arcsecond TIC fields](neighbours.csv). Local contamination and unresolved companions remain possible.

## Three pulses in two overlapping apertures

TIC 117874958 and 117874959 have respective catalogue parallaxes of 24.92 and 24.85 mas and similar proper motions. Their separation is about 19.8 arcseconds. Four pixels belong to both masks, which have ten and twelve pixels. TIC 117875991 is also close to the first star. VSX lists the second as a rotational variable, [ASASSN-V J003935.80−381658.6](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-c=9.8991643%20-38.2829317&-c.rs=45), OID 740644.

Absolute SAP excess in the first aperture divided by that in the second was **1.485, 0.465 and 0.438** at BTJD 4188.49005, 4190.05544 and 4201.82439. We used common clean exposures from four minutes before to ten minutes after each peak and subtracted the median at −60 to −12 minutes. One of the first eight exposures was excluded in the joint mask. The [ratio change](overlap.csv) persists for two alternate baselines. We also added paired flux differences measured in 95–113 comparison windows within four days of each event. The resulting central 95% ranges were 1.25–1.78, 0.41–0.51 and 0.40–0.48. These describe sensitivity to empirical background fluctuations. They do not account for every systematic error.

The [flux-weighted first moments](first_moments.csv) provide another view of this shift. In the second aperture the estimated column of the excess changes from 255.28 to 254.81 and 254.79. We divided the change in mean flux times centroid by the change in mean flux. An aperture clips the light distribution, so these coordinates are biased relative to true positions. These paired measurements represent three coincident peaks.

## Which source brightened?

![Pixel differences for two large events and three coincidences in the shared field](maps.svg)

We matched cadence numbers and checked that aperture sums reproduced SAP flux. For each pixel we fitted a constant and two pointing coordinates between −60 and −12 minutes, then subtracted their prediction from the mean observed image between −4 and +10 minutes. This uses clean samples and the light curve's POS_CORR columns. We propagated TIC coordinates from J2000 to 2026.4 using linear proper motions where available and projected them with the stamp WCS. Coordinates and [signed difference centroids](pixel_checks.csv) use zero-based pixels. We repeated this with three reference windows starting at −40, −60 and −90 minutes and squares 3, 5 and 7 pixels wide about the nearest pixel to the target.

* For the two large brightenings the closest TIC entries were the targets in all nine settings. With a 5 × 5 square and a −60 minute start the offsets were **0.135 and 0.213 pixel**, versus 0.742 and 2.077 pixels for the runners-up.
* In the shared field, both cutouts favoured **117874958 for the first peak and 117874959 for the next two** under all nine settings. Central offsets in the first stamp were 0.234, 0.228 and 0.212 pixel. In sector 105 another coincident peak at BTJD 4207.69009 favoured 117874959 again, at 0.100 and 0.079 pixel in the two stamps. They share detector pixels. These offsets are descriptive distances, without a calibrated astrometric error model or a fit of the instrument response.
* The [later pulse search](check_pulses.csv) produced 34 flags in 17 apertures versus 46 in 18 earlier. Its two largest corrected residuals were +332% for TIC 7129303 and +424% for TIC 62301042, relative to the running median on a sector-normalised scale. Their aperture residuals were +135% and +183%. The first is centred within 0.1594 pixel of TIC 7129303 for the central settings. For the second, three settings favour TIC 62301042 and six favour TIC 1924049067, close to TIC 62301052. The target supplies only 44% of the estimated aperture light, so its corrected amplitude can be misleading. No unique source assignment is justified there.

These checks do not establish the novelty of any event. Pulse counts include duplicate detections when apertures overlap. The code also excludes edge peaks and imposes a 72-sample minimum peak separation.

## Period searches and a known planet

The initial search used 10-minute bins of 0.6-day median residuals and BLS on 4,600 frequencies from periods 0.65–12 days. Nine peaks passed all screening cuts. Eight were within 1% of a rapid modulation period or its second or third multiple, with broad dips. We rejected these as planet leads. In [fixed-ephemeris tests](joined.csv), seven peaks passed the sector 105 dip thresholds, all among those eight. None of the ten ranked wave templates passed both correlation cuts for fine structure. For the remaining star, **TIC 118327550**, the 8.99470-day peak failed [individual-window tests](toi_windows.csv). The first window had 13 nearby flagged samples, the second showed little deficit, and the third overlapped a predicted transit of known TOI-244 b.

The [NASA TOI table](https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select%20*%20from%20toi%20where%20tid%3D118327550&format=csv) lists 244.01 as CP at 7.397216 days, with epoch BTJD 1357.364688. Excluding 30, 60 or 120 samples on either side of quality bits 4096 or 32768 produced a corrected-light peak at **7.39519 days** for all three detrending windows. With 60 samples and a 0.6-day median, the epoch is 4183.11497 versus 4183.10120 predicted. The nominal BLS signal-to-noise ratio is 8.29. The aperture search agrees for a 0.3-day median, but often favours another phase at 7.34364 days. The [24 sensitivity runs](toi_grid.csv) were designed after noticing the failure, so the recovery is not blind.

In [sector 105](toi_check.csv), both reductions gave their strongest guarded peak at 7.39519 days. Corrected and aperture depths at the catalogue ephemeris were 850 and 1,015 ppm, compared with 16 and −163 ppm at the original 8.99470-day prediction. Only two events were covered in each test, below the required three. The corrected peak signal-to-noise ratio of 5.81 was also modest.

After masking the known planet and removing three harmonics of strong rapid modulation, [three further box peaks](residuals.csv) survived the same numerical screening criteria. Their periods are close to multiples of a second broad wave. The secondary periods for TIC 62301042, 122504264 and 129764950 were approximately 0.37309, 0.51694 and 0.21820 days. None provides compelling evidence for a planet.

**A useful follow-up target is TIC 129764950.** It shows periods near 0.22563 and 0.21820 days as well as the large pulse. The [joint Fourier fits](waves.csv) yield corrected semi-amplitudes of 10,382 and 3,558 ppm. The second wave appears in both time halves and in aperture light. The sampling window has amplitude 0.194 at their frequency separation, so sidebands from changing modulation and sampling effects remain credible. Blended spinning stars are also possible. The 0.995 crowding estimate cannot exclude a companion. In [sector 105](repeat.csv) the same periods yield amplitudes of 10,583 and 4,203 ppm. After removing the fixed primary, a new scan returned a secondary at **0.218001 days** in both reductions, versus 0.218197 days originally. The two other residual periods also returned within 0.2% of their sector 104 values. Repetition alone does not establish a physical origin or novelty.

For TIC 129764950, we also [fitted each pixel](phasors.csv) with both fixed periods and their first two overtones together with a constant, a time trend and two pointing terms. Clipping used the aggregate aperture residual. Each pixel's complex fundamental was projected onto the phase of the summed aperture, giving signed weights for a centroid. Amplitudes in the table are in electrons per second and angles in radians, using cosine plus *i* times the sine coefficient.

In 5 × 5 squares the two centroids were **0.021 pixel apart in sector 104 and 0.054 pixel apart in sector 105**. Across full-sector fits in 3 × 3 and 5 × 5 squares the absolute offsets from the catalogue position were 0.09–0.22 pixel. A well-separated contaminant would be difficult to reconcile with this pattern. The pixels still cannot distinguish an unresolved pair from two spot patterns or changing modulation on one star. Independent high-resolution imaging and spectroscopy could test multiplicity.

## Reproduce the measured subset

Run from the repository root in the installed environment. The catalogue and neighbours are already frozen. The following commands check the [file hashes](receipts.csv), rebuild the 63-star products in a fresh output directory and keep the original tables intact.

```sh
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1
D=research/coolstars
C=.cache/coolstars
O=.cache/coolstars/replay
python "$D/acquire.py" "$C" search --limit 63
python "$D/screen.py" "$C" search --output "$O"
python "$D/diagnostics.py" "$C" --output "$O"
python "$D/residuals.py" "$C" --output "$O"
python "$D/waves.py" "$C" --output "$O"
python "$D/acquire.py" "$C" check --limit 63
python "$D/screen.py" "$C" check --output "$O"
python "$D/repeat.py" "$C" --output "$O"
python "$D/pixels.py" "$C" --output "$O"
python "$D/phasors.py" "$C" --output "$O"
python "$D/plot.py" "$C" --output "$O"
```

The SPOC files may have a CHECKSUM card without DATASUM. The acquisition code checks the full padded light-curve HDU using FITS one’s-complement arithmetic. To refresh live catalogue queries separately use `python "$D/acquire.py" "$C" select --output "$O"` and `python "$D/catalog.py" "$C" --output "$O"`. The [shared plan](cohort.csv) remains the source for observation filenames.

## Extend the survey to the remaining stars

```sh
python "$D/acquire.py" "$C" search
python "$D/screen.py" "$C" search --output "$O"
python "$D/acquire.py" "$C" check
python "$D/screen.py" "$C" check --output "$O"
```

The screen skips targets already saved and writes holdout comparisons to `joined.csv` when second-sector files exist. The detailed follow-up scripts describe the original 63-star subset. Keep wave periods and dip epochs fixed during that check. Measurements from unavailable sectors have not been imputed. Review new failures before interpreting the resulting subset.
