# Kepler residual search near orbital commensurabilities

**No compelling additional planet emerged.** Among 204 eligible dimming predictions, one ranked in the best 1% of its later phase controls. Two of 209 brightening controls did as well. Searching many periods makes these individual ranks poor evidence of discovery. This extension uses 60 previously examined multi-planet hosts. Its chronological split differs from the earlier study's interleaved quarters. The later data were withheld from this period selection, but earlier project analyses used them.

## Three peaks under scrutiny

* Kepler-164 (KIC 10460984) had the best later phase rank among eligible dimmings at 10.117695 days. The 7.85-hour box gave 27.6 ppm in 54 early events and 26.2 ppm in 40 late events. Its early raw aperture contrast was just 1.3 ppm. Halving the duration gave −5.7 ppm early. Changing the detrending window from 1.5 to 0.9 days moved the late phase rank from 0.0036 to 0.0358. This broad feature lacks a robust transit core.
* Kepler-326 (KIC 9471268) had the highest eligible late dimming statistic at 3.646065 days. The early contrast was 6.7 ppm and the late contrast 125.5 ppm. A shorter baseline reduced the latter to about 24 ppm. Roughly 11% of the later phase controls matched or exceeded the original statistic.
* Kepler-341 (KIC 7747425) produced a 56.424409-day peak close to a 4:3 ratio with planet e. All eleven usable training windows and five of six later windows had a positive dimming contrast. The mean fell from 165 to 78 ppm, with 78 ppm also measured in late raw aperture data. Its later phase rank of 0.037 weakened to 0.059 with wider masking. Two later windows had almost no dip or the opposite sign. The apparent sign agreement is selected from a large search and remains inconclusive. [Later event measurements](events.csv) include this case.

## Sampling and controls

The [previous survey](../newplanets/README.md) supplied full Kepler curves, [cumulative KOIs and threshold crossing events](../newplanets/catalogs.csv), and [source](../newplanets/products0.csv) [hashes](../newplanets/products1.csv). Mask every listed KOI by 1.2 full catalogue durations on either side, with a minimum half-width of 0.08 day. Subtract 1.5-day rolling medians within each quarter, clip to five robust scatter units and center the residuals. There were **3,020,984 retained cadences**, 2,005,821 earlier than BKJD 1090 and 1,015,163 later. BKJD is BJD TDB minus 2454833. Quarter preprocessing can use points from both sides of the boundary.

The C++ kernel examined **377,625 host-period trials**. Use anchors from 3 to 70 days at 2:1, 3:2, 4:3 and 5:4 ratios in either direction, excluding anchors within 1% of a listed period. Sample 285 offsets within ±0.497% per anchor. Fold two-cadence bins and test boxes of three, five and eight bins. The coarse grid uses a rounded start and a whole number of bins per orbit, so it can omit a boundary bin. [Seeds](seeds.csv) retain the four highest separated early scores per sign, fixing period, phase and width before the later test. These are screening scores rather than calibrated probabilities.

[Native-cadence tests](checks.csv) use the mean central loss minus the average of two equal-width neighboring windows, reversing sign for brightening controls. Depth and raw aperture columns are ppm. For a set of event contrasts the statistic is their sum divided by the square root of the sum of squares. Require eight usable early events, four late and positive early sign-oriented means in both raw and corrected data. For late phase ranks include the measured phase and up to 511 displaced phases at least two widths away with at least 70% of the original coverage and three events. Smaller fractions indicate a stronger contrast. Control phases overlap and the criterion is exploratory. The training phase column is always one where measured because no comparison phases were fitted there.

[Filter sensitivity and TCE overlaps](stress.csv) examine the six largest eligible late statistics per sign. [Duration, parity and single-event omissions](shapes.csv) examine three cases. A narrower window can change which events have adequate coverage. These tests cannot rule out stellar variability, time-dependent contamination or interactions that shift true transits outside the trial windows. There was no new pixel localization or claim of novelty.

## Replay

With Python, NumPy and pandas run `python verify.py` here for the frozen counts. For a live replay follow the earlier survey's restore and analyze steps to recreate its 60 numbered NPZ files, using the corresponding catalogue versions. Set NEWPLANETS to that cache and run the following in this directory.

```sh
g++ -O3 -ffast-math -shared -fPIC fold.cpp -o fold.so
python search.py
python follow.py
python stress.py
python inspect_peaks.py
python verify.py
```

The project owner requested the research. AI agents performed the computational analysis.
