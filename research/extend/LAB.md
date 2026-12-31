# When does an eclipse arrive?

**Independent observing workbook · KEPLERIS**

Use these data before you read the key. The observations are real. The computer has already analysed them. Your interpretation, sketches, predictions and tests can be your own contribution. Type in the empty cells in the offline edition. Print or save your notes before closing the page.

## 1 · Read the light

When one star passes in front of another, some light disappears. In a single orbit we can sometimes see two eclipses. Phase tells us how far we are through an orbit. A phase difference of 0.5 is half an orbit. Folding means lining up many orbits at the same starting point. The dots below are medians of small groups of measurements. Each panel has a different vertical scale. A larger magnitude means a fainter object, so dips point down.

![Two unlabelled OGLE observations](practice.svg)

[Download the plotted numbers](practice.csv). Find the deepest dip and search for another one. Estimate their separation and depths. Write down whether you think a small dark object could explain each curve. What might happen if a program chose half the real period?

| Sample | Your phase and depth estimates | Classification and one doubt |
|---|---|---|
| A | | |
| B | | |

The fraction of light lost is 1 − 10 raised to the power −0.4 times the magnitude change. For a 0.10 magnitude drop, a calculator gives 1 − 10^(−0.04) ≈ 0.088, about 9%. Try it for the deeper dip in each panel. What happens if another star contributes constant light?

## 2 · Write a prediction before looking

Open [18 earlier seasons](blind.csv). The first column is a day number. Add 2,450,000 to recover the heliocentric Julian date. The second shows a timing shift expressed as a fraction of an orbit. A positive shift means late. The third estimates local uncertainty. Plot day horizontally and timing shift vertically, then draw two predictions. Try extending the most recent slope. Try a turning curve if you see a previous peak. If an orbit took 12 hours, a shift of 0.02 cycles would be 0.24 hours, or 14.4 minutes.

| Future day | Straight forecast | Turning forecast | How far off could you be? |
|---|---|---|---|
| 8628 | | | |
| 8911 | | | |
| 9825 | | | |
| 10127 | | | |
| 10495 | | | |

Record which prediction you favour before opening the key. For each forecast, subtract the measured shift and ignore the minus sign. Average these five absolute errors. Which method made the smaller mistake?

## 3 · Try to prove yourself wrong

Two stars are separated by 1.31 arcseconds on the sky. An aperture mixes their light. When a second period is included, the error in unseen observations falls from 0.0567 to 0.0290 magnitudes. Compute the fraction of error removed. Does this establish that the two stars orbit each other? Plan an observation that could tell which star produces each signal.

| Decision | Your entry |
|---|---|
| Observation and date | |
| Evidence I measured myself | |
| Interpretation I am testing | |
| Best competing explanation | |
| What I will hold back for testing | |
| Result that would change my mind | |
| What the computer supplied | |
| What I did, including failed attempts | |

Save this page before opening the separate answer file. Keep your original prediction even if it misses.
