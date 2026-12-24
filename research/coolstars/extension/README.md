# Complete paired-sector search of 278 nearby cool-star targets

**Two measurements stand out.** The relative depths of two minima in TIC 206327797 change order across an eight-year baseline under the best-fitting period. In sector 105, TIC 197960398 reached 8.70 times its reference flux. Both objects had prior reports of variability. We could not establish whether others have reported these specific events. We found no compelling evidence for a new planet.

![Four sectors illustrating the shift in relative minimum depth and two large positive pulses](events.svg)

## What changed since the pilot

We finished the [planned cohort](../cohort.csv) by adding 215 TIC entries, 430 SPOC light curves and 6,202,476 finite quality-zero observations. The tables here **include** the [63-target pilot](../README.md). The pilot's incomplete retrieval record describes the earlier snapshot. We retained its search and check rows unchanged. For the added entries we completed all primary searches before examining the second-sector light curves. The [original protocol](../PROTOCOL.md) governed those screens. The subsequent guarded search, pulse selection, spatial tests and seven-sector period analysis are exploratory.

| Paired study | Primary | Holdout |
|---|---:|---:|
| Sectors | 104, 108 | 105, 109 |
| Light curves | 278 | 278 |
| Clean points | 4,094,380 | 4,049,836 |
| Positive pulse flags | 415 | 351 |
| Apertures with flags | 117 | 104 |

The [full screening table](joined.csv) contains all 185 pairs in 104–105 and 93 pairs in 108–109. Of 98 first-sector dip flags, **79 passed the fixed-ephemeris check**. Six of the ten highest-ranked fine-structure templates in the combined cohort passed both correlation cuts. They belong to TIC 139984208, 206544316, 281498280, 410421717, 189017508 and 279536940. Overlapping apertures and multiple flares from one star make [primary](search_pulses.csv) and [holdout](check_pulses.csv) counts unsuitable as independent event totals. The target lists favour stars selected for short cadence. Counts cannot measure population rates.

## Two large positive events

We followed two unusually strong holdout pulses whose target fractions exceeded 99%. Times are BTJD, or BJD TDB minus 2,457,000. Each citation links to the actual SPOC data and prior classification. TESS products are available through [MAST](https://doi.org/10.17909/t9-nmc8-f686).

| Measurement | TIC 197960398 | TIC 124494465 |
|---|---:|---:|
| Sector | [105 curve](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2026164183000-s0105-0000000197960398-0307-s_lc.fits) · [pixels](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2026164183000-s0105-0000000197960398-0307-s_tp.fits) | [109 curve](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2026277215959-s0109-0000000124494465-0311-s_lc.fits) · [pixels](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2026277215959-s0109-0000000124494465-0311-s_tp.fits) |
| Variable-star record | [ASAS J231318−4933.3, ROT](https://vsx.aavso.org/index.php?view=detail.top&oid=281932) | [GSC 06505−01660, UV](https://vsx.aavso.org/index.php?view=detail.top&oid=144463) |
| Peak BTJD | 4222.6970175 | 4323.8849827 |
| Corrected increase | +770.48% | +332.06% |
| Aperture increase | +765.68% | +326.02% |
| Equivalent duration through +60 min | 9,211 s | 3,134 s |
| Difference centroid offset | 0.101 pixel | 0.115 pixel |
| Next closest TIC entry | 2.706 pixels | 0.494 pixel |
| Positive aperture pixels | 12/12 | 14/14 |

These [measurements](flares.csv) use a median from −60 through −12 minutes. Starting instead at −40 or −90 minutes gives increases in corrected light of 760.33–771.64% and 331.74–332.47%. The running-median detection statistics are lower. We integrated fractional excess from −10 minutes using trapezoids. The maximum clean-sample spacing through +120 minutes was four and twelve minutes respectively. Integrals depend on interpolation and on the [observed decay](pulses.csv). Neither peak had a flagged exposure within ten minutes.

The [difference images](differences.csv) use the pilot's pointing regression and signed centroids. Both targets were closest in all nine combinations of reference start and aperture width. The table shows the 5 × 5, −60 minute result. We used [TIC fields](fields.csv) within 108 arcseconds. Simultaneous three-cadence median changes were at most 3.21% and 0.91% among [six and four comparison apertures](controls.csv) on the respective detectors. These large, fast-rising brightenings are consistent with stellar flares. The tests cannot exclude unresolved neighbours. The two flux reductions use the same exposures. VSX classifications establish prior variability but do not date these particular events.

## TIC 206327797 and the double wave

[Pass et al. (2022), sections 2.2 and 2.4.5](https://arxiv.org/abs/2206.15318) already reported the 0.112 and 0.224 day components in sectors 1 and 29, associated them with TIC 206327797 over TIC 206327795 and discussed possible multiplicity. The [TESS Eclipsing Binary catalogue](https://tessebs.villanova.edu/206327797) returned an unlisted signal with no period in this snapshot. This does not establish novelty.

Our first box search selected 0.67156 days, approximately three repetitions of a double wave. We [combined seven sectors](profiles.csv) at a common reference of BTJD 4179.71850043. Within each of 83 two-day blocks containing at least 500 good points we fitted a trend and six Fourier harmonics after a running median spanning four nominal cycles. We searched frequency offsets of ±0.012 cycles/day about the dominant second harmonic. Coherence is the magnitude of the mean unit complex phase after correcting each block for a trial frequency offset. The best [alias](aliases.csv) corresponds to a double-wave period of **0.223864155 days** with coherence 0.99894. The next local maximum scored 0.880. Digits specify the fold and do not express statistical precision.

The [six-harmonic sector fits](clocks.csv) give the following minimum levels in parts per million of corrected light relative to the fitted trend. The two windows span ±0.125 cycle around phases zero and one half.

| Sector | Near 0 | Near 0.5 |
|---|---:|---:|
| 1 | −35,032 | −43,102 |
| 29 | −35,415 | −46,523 |
| 95 | −45,518 | −33,229 |
| 96 | −47,418 | −33,051 |
| 104 | −48,714 | −32,941 |
| 105 | −50,348 | −33,416 |
| 106 | −49,145 | −33,112 |

The ordering changes between sectors 29 and 95. Aperture photometry has the same ordering. This is conditional on the cycle count across long gaps. The second harmonic alone cannot label individual minima uniquely. Evolving active regions and modulated light from a close binary are possible. A radial-velocity time series spanning the 5.37-hour cycle would test binarity.

In sectors [104](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2026137223500-s0104-0000000206327797-0306-s_tp.fits) and [105](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2026164183000-s0105-0000000206327797-0307-s_tp.fits) we fitted each pixel with six harmonics, a trend, pointing and two-day offsets. Projecting the second harmonic onto its summed aperture phase gave [signed 5 × 5 centroids](spatial.csv) 0.222 and 0.125 pixel from TIC 206327797 versus 1.604 and 1.269 pixels from [the brighter neighbour](sources.csv). Its aperture also shows the wave at reduced amplitude. This supports the earlier source attribution.

## Transit and false-positive audit

Of the 79 repeat flags, 77 lie within 1% of one half, one, two, three or four times the strongest rapid-modulation period. A real transit can dominate a periodogram as well. In particular, TOI-134.01 satisfies this relation. The two exceptions were TOI-1078.01 at twice the planetary period and [TIC 32759110](https://tessebs.villanova.edu/32759110) at half the known binary period. [TIC 281498280](https://tessebs.villanova.edu/281498280) is another known eclipsing binary. Its deep repeated dips also pass the fine-structure threshold.

A second [exploratory search](guard.csv) masked 60 samples around quality bits 4096 and 32768, removed a 0.45-day running median and three harmonics when the primary Lomb–Scargle power reached 0.15, then limited residuals to −9 to +5 robust scales. We scanned 6,000 frequencies over 0.39–10 days with durations 0.5–2.17 hours on 10-minute means. Applying the same signal-to-noise, contrast, coverage and two-product thresholds yielded **51 screens and 19 repeats**. We examined [out-of-box modulation](guard_repeats.csv) by masking ±0.65 duration, fitting three harmonics at the strongest remaining 0.4–10 cycles/day peak in each sector and remeasuring the deficit. This test can erase real transits when modulation and transit periods are commensurate.

* Four repeats match confirmed entries TOI-134.01, 455.01, 1078.01 and 1201.01 within 0.1%. See the [six NASA TOI matches](toi.csv), [catalogue ephemeris tests](toi_fixed.csv) and [archive source](https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select%20*%20from%20toi&format=csv). TOI-244.01 and candidate 6716.01 did not pass both gates.
* Two repeats correspond to the eclipsing binaries above. The 0.448-day peak in TIC 206327797 is twice its double-wave period. Short dips in TIC 206544316 and TIC 425933644 coincide with their complex rotational modulation, previously studied by [Zhan et al.](https://doi.org/10.3847/1538-4357/ab158c) and [Günther et al.](https://doi.org/10.3847/1538-3881/ac503c).
* The ten other repeats all hit the widest trial duration. Several lose most of their amplitude under the harmonic check. TIC 140478472 and 232064182 retain substantial deficits but the first lies close to half the original modulation period and the second at the modulation period. Those cases warrant more detailed modelling. We do not promote any as new planets.

## Observation ledger and replay

[Hashes](receipts.csv) cover 556 paired light curves, eight additional light curves and four target-pixel files. The additional curves are sectors 1, 29, 95, 96 and 106 of TIC 206327797 and 104–106 of TIC 206327795. Their 121,045 points bring the total to 8,265,261 across 564 light curves. Both pulse measurements reuse paired light curves. The four stamps are additional to the pilot's nine.

Comparisons against the earlier research and results CSV files also found no reused hashes for those four pixel files. The [overlap check](counts.json) found zero shared light-curve hashes or TIC labels with the [earlier 1,744-curve analysis](../../full/ledger.csv). Together these analyses contain 2,308 distinct light curves and 844 catalogue ID labels, subject to cross-mission aliases. The 126 pilot curves are already included. Do not add them again.

From the repository root, use the installed environment and an empty output directory. The scripts reuse the pilot's frozen target list, the six matched TOI entries and the TIC cone extracts in this directory. Those positions and stellar parameters came from the [TESS Input Catalog](https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html). All photometry comes from MAST. The ledger script reads the earlier team's source tables without modifying them.

```sh
export PYTHONPATH=src:research/coolstars OPENBLAS_NUM_THREADS=1
D=research/coolstars/extension
C=.cache/coolstars
O=.cache/coolstars/complete
python "$D/retrieve.py" "$C"
python "$D/../screen.py" "$C" search --output "$O"
python "$D/../screen.py" "$C" check --output "$O"
for script in guard checks clock flares
do
    python "$D/$script.py" "$C" --output "$O"
done
python "$D/figures.py" --output "$O"
python "$D/counts.py" --output "$O"
```
