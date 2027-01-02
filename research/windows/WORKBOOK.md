# When does a dip count as an eclipse?

A short investigation for Ritvik. Save your answers before opening the key. These are real measurements, selected by AI for practice. You can make the classifications and design the next test independently.

## 1 · Classify a masked sample

Make a copy of [12 unlabeled examples](unlabelled.csv). Each row is a different star. The five columns after noise give five consecutive nightly brightness changes in millimagnitudes. Positive numbers mean dimmer. Each value summarizes several exposures.

1. Plot each row as five points, joined only to guide your eye. Circle a single deep night, a two-night feature and a row with no clear change.
2. Divide each nightly change by the noise value for that row. A change of 60 with noise 12 gives a ratio of 5. Count how many ratios exceed 4 for each star. This is a screening rule. Correlated observations and genuine variability mean the ratio is not a probability.
3. Require all three middle nights to exceed 4. Write down how many survive. Explain what that rule would miss. If four nights are cloudy, how many stars can you confidently classify as constant?
4. Choose a rule for detecting gradual fading before looking at another table. Record the cutoffs, what would change your mind and what you would count as a false alarm.

## 2 · Check the clock yourself

An eclipse is a drop in received light when one body covers another. Other stars inside the same camera pixel also contribute light. A decrease can be real even if the catalogued target did not change.

Use [the separate timing fits](ingress.csv). Choose type loss and span 5. One day equals 1,440 minutes.

- Subtract the sector 2 half-depth time from the sector 39 time. Add this interval to sector 39. Compare with the March measurement 10380.5210. How many minutes apart are they?
- Subtract six such intervals from the sector 39 time. Add 1.071 days to approximate the center. Compare to 3330.6891. Does the [historical brightness](history.csv) agree with a dip lasting at least 0.75 day on each side?
- Repeat with type aperture and span 3. Which conclusions change?
- Use the [recovery table](recovery.csv) to compare the chance of finding a 2.36-day signal with the chance of finding a 1.18-day signal of the same depth. Explain why the numbers differ.

## 3 · Design a test

Choose two different sites and a schedule for the September 2029 window. Write down your minimum number of in-event and comparison nights, your time interval between exposures, and a way to test whether a nearby star is dimming instead. Specify in advance which outcome would weaken a repeated eclipse explanation. If the date was selected using an earlier observation, explain why it matters to use new data.

## Research journal

| Date and author | Data file and rows | Prediction written before inspection | Computation or sketch | What happened | What might fool me | Next check |
|---|---|---|---|---|---|---|
| | | | | | | |

Label your own measurements separately from AI-provided values. The 12 stars were selected for practice after the survey search and cannot estimate how common eclipses are. [Open the answers after recording your work](ANSWERS.md).
