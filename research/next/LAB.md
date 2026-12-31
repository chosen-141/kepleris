# Measure an eclipse without knowing its name

**Independent KEPLERIS workbook** · 30–45 minutes · pencil and calculator

Write down each answer before opening the key. These are real, unlabelled OGLE-III observations reserved for this exercise. Neither field is one of the 46 targeted TESS records. The computer has binned the data. You are responsible for your own classification, measurements and reasoning.

## 1. Read an unfamiliar light curve

Imagine that a telescope cannot separate the two stars in a binary. You measure their combined light. As one passes in front of the other the total light drops. A smaller star, a grazing eclipse or extra light from a nearby star can all make a dip shallow.

**Orbital phase** is a fraction of one orbit. Phase 0 and phase 1 refer to the same place. Repeated orbits can be folded on top of each other to see their common shape. A plotted point here is the median brightness change in a narrow phase bin. A larger magnitude means less light. These axes have been reversed so fainter light appears lower.

![Two anonymous OGLE fields](exercise.svg)

* Mark the two dips in each field. Is the dip cut by the edge of the plot a new event at each edge?
* Which field spends more of its time near one brightness? Which field changes more continuously? Draw a possible orbit for each. Give two other explanations for a sloping baseline.
* Estimate the greatest change in magnitudes from each graph. To estimate the fraction of light lost, calculate 1 − 10^(−0.4 × magnitude change). For 0.1 magnitudes this is about 0.088 or 8.8%.
* Design an observation that could distinguish a faint star next door from a real dip in the brighter star. State what each hypothesis predicts.

## 2. Make a prediction before looking

A different binary takes **1.6273819 days** to complete an orbit. A telescope measured an eclipse gap of 0.50107 cycles near day 9375. An earlier model predicted 0.50185.

1. Multiply the orbital period by 24 to find its length in hours. Multiply that result by 0.50107. Does the second eclipse arrive before or after half an orbit?
2. The fractional gap is decreasing by about 0.0000185 per day locally. Predict the gap at day 10786 by extending that rate. Convert your result to hours. Seal your prediction before opening the answer key.
3. Draw a second prediction in which both eclipses move later by the same amount. Does that change the interval between them?
4. Imagine the next observation agrees with you. Why might you still be wrong about the cause? List one measurement another telescope could make.

## 3. Check a claim independently

Use the [observational table](bgap.csv) only after writing your prediction. Find rows with sector 91. Each row uses a different way of extracting the same images. Compare the smallest and largest gap to your prediction. Repeat for sector 92. Explain why four rows from a single sector do not count as four independent telescopes.

A second test is available in the [continuation notebook](../../notebooks/retest.ipynb). Rank predictions by the error they make on measurements that were hidden from each fit. Before computing, decide whether being close for a single star is enough for a general conclusion.

## Research journal

| What to record | Your entry |
|---|---|
| Date, name and files used | |
| What I measured myself | |
| Prediction written in advance | |
| Result with units and uncertainty | |
| Which assumption could fail | |
| How I tried to disprove my idea | |
| What I would measure next | |
| What software or AI supplied | |

Keep your entries separate from the machine-generated results. Record changes of mind with the reason and the original prediction.
