# KEPLERIS · Answer and evidence guide

**Open after recording your predictions in the [observing book](workbook.md).** Graph readings will vary. Give credit for an honest prediction that missed and a good explanation of how to improve it. These answers describe the supplied intervals. They do not establish the physical nature or novelty of any object.

## Warm-up

+3,500 ppm is +0.35%. For a small opaque object fully inside the outline of a uniformly bright star, the fractional area covered is approximately (planet radius ÷ star radius)². The square root of 0.01 is 0.1, so the radius ratio would be about one tenth. A grazing crossing, the star’s dimmer edge or light from another star can change the observed depth. An orbital period alone does not give the planet’s radius.

## Hidden samples

### A · TIC 469882717

The brightness varies smoothly over much of each cycle. The tops differ in height. A train of brief dips across an otherwise level line would look quite different.

* One defensible reading places local high points at hours 2.499, 7.833 and 13.166. Two spacings span 10.667 hours. Their average is **5.33 hours**.
* Three low points at 4.483, 10.166 and 15.166 give about **5.34 hours**. Broad bottoms, other variations, scatter and 20-minute bins limit what can be measured. These decimals describe sample times, not the precision of a stellar clock.
* Extrapolating the high points gives 13.166 + 5.333 ≈ 18.50 hours. The highest bin in the [extra interval](exercises/A-check.csv) falls at 17.833 hours, about **40 minutes early**. A tolerance of 30 minutes would fail, while an hour would pass. Use the tolerance you actually wrote. The curve remains high around 18.5 hours.
* This supports a roughly repeated wave but does not establish one exact period or its cause. Compare later sectors, examine the whole frequency spectrum and check whether nearby stars have similar waves. The extra interval is a teaching holdout from the same observation. It is not an independent new observation or a blind test of the automated pipeline.

### B · TIC 38508792 and C · TIC 92631388

| Measurement from the provided CSVs | B | C |
|---|---:|---:|
| Highest corrected point | +2,351 ppm | +6,300 ppm |
| Time of highest point | 0.95344 h | 1.62945 h |
| Longest run above +2,000 ppm | 1 point | 35 points |
| Longest run above +4,000 ppm | None | 22 points |
| Early corrected median | −137 ppm | −1,806 ppm |
| Middle corrected median | +197 ppm | +5,484 ppm |
| Middle minus early, corrected | +334 ppm | +7,290 ppm |
| Middle minus early, aperture | +318 ppm | +7,493 ppm |

C has a broad rise and fall. Its +4,000 ppm run extends from hour 1.26280 to 1.96278. That is 0.69998 hours, or **42 minutes** between centres. There are 21 spaces between 22 points. The exposures themselves cover about 44 minutes. This rule measures time above a threshold, not the duration of an entire astrophysical event.

B shows scattered points with no comparably sustained rise in these four hours. A single large point would be weak evidence. Changing the threshold after seeing C makes it easy to overstate how well the rule works. Test it on untouched observations before using it in a search.

Both data products agree on the direction in each example. C would be a good target for more study because its change persists through many exposures. Both reductions share the same photons. A bright neighbour, camera response, changing background or changing starlight could affect both. B is a simultaneous comparison from a different target, not a guaranteed nearby detector control. Inspect nearby targets on the same camera, the pixels and the rest of C’s sector before naming a cause. The excerpts alone do not justify calling C a flare.

## Investigating the project

### Brightening near BTJD 1341.90

In [the table](focus/comparison.csv) TIC 231090784 changes by +8.49839% in corrected light. The largest absolute comparison value is +0.12413% for TIC 231121076. The ratio is about **68.5**. This is a size comparison, not a statistical significance. The target’s background fell by 0.46066%. A spatially uniform flash is a poor explanation.

The extra light lies about 0.053 pixels from the target position and 0.390 pixels from the listed neighbour. This favours the target’s location. It cannot separate stars whose images overlap at this resolution. The brightest clean two-minute sample in the [extract](../docs/focus.json) is +10.45471% at 1341.8992406, about 1.09 minutes before 1341.90. A peak is one measurement. The comparison table uses the median of 11 clean measurements in a window and a different, local reference.

[Günther et al. (2020), table 1](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FAJ%2F159%2F60%2Ftable1&TIC=231090784) already list a flare with two peaks. Subtracting 2,457,000 from the listed times gives BTJD 1341.894444 and 1341.900259. Fitted peak times need not coincide with sampled times. This is a recovery of a known event.

### Two clocks

TIC 144048277 has peak periods near 1 ÷ 0.092 = **10.87 days** and 1 ÷ 0.1802 = **5.55 days** in the two requested sectors. The frequency ratio is 1.96. Two bright or dark regions can produce two features per rotation. A changing pattern and the short observing windows also matter. Test later sectors for both frequencies and check whether the predicted times stay aligned.

For TIC 369715879 the rearranged spectra matched or exceeded the real maximum in **936 of 999** trials, about 93.7%. A steady shared pulse has little support from this test. This fraction is conditional on the rearrangement method. It is neither the probability that the star is constant nor proof that no weaker pulse exists.

### Injection practice

| Injected depth | Global | Median | Ensemble |
|---:|---:|---:|---:|
| 250 ppm | 1/5 | 0/5 | 1/5 |
| 500 ppm | 2/5 | 2/5 | 2/5 |
| 1,000 ppm | 4/5 | 4/5 | 4/5 |
| 2,000 ppm | 4/5 | 4/5 | 4/5 |

These counts use only trials 0–19. One extra success changes a group’s rate by 20 percentage points. The stars, periods, durations and phases also influence recovery. Avoid declaring a winning algorithm from five tests per depth.

A useful experiment would repeat the same periods, start times and durations on the same stars at several depths between 500 and 1,000 ppm. Test every algorithm on exactly those observations. Reserve other stars to check the result. On a second set, add no dips and run the full search anyway. Before you start, define an alarm using a fixed threshold and a minimum number of observed events. Real backgrounds may already contain signals, so investigate alarms before counting them as false. Trying many settings makes some look good by chance.

## Reproduce the extracts

The examples use public TESS SPOC sector 1 light curves. Download the three FITS files from MAST with their original names into a directory named `cache`.

| Sample | Archive product | Hour zero in BTJD |
|---|---|---:|
| A | [tess2018206045859-s0001-0000000469882717-0120-s_lc.fits](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2018206045859-s0001-0000000469882717-0120-s_lc.fits) | 1329 |
| B | [tess2018206045859-s0001-0000000038508792-0120-s_lc.fits](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2018206045859-s0001-0000000038508792-0120-s_lc.fits) | 1343 |
| C | [tess2018206045859-s0001-0000000092631388-0120-s_lc.fits](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2018206045859-s0001-0000000092631388-0120-s_lc.fits) | 1343 |

After installing the project, run from its root.

```sh
python -m kepleris.visualization.workbook .cache/data --output regenerated
```

The script keeps finite SAP and PDCSAP flux with quality flag zero and centres each series on its own median. For A the reference uses only the first 16 hours, then 20-minute medians are calculated. For B and C all four hours supply the reference for each target. Tables round to whole ppm. The plots use the values before rounding. Examples were selected after inspection for teaching. Their selection cannot measure survey accuracy.

The AI assistant selected the observations, wrote the code, calculated the guide values and drafted both documents. A reader’s dated notes, predictions, independent analyses and revisions should be credited separately.
