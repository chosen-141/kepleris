# KEPLERIS · A student observing book

**What would convince you that a change in starlight is real?**

You have three excerpts from NASA’s TESS telescope. Each comes from a different target. Their names are hidden here so you can decide what you see before looking up what others think. Keep the answer key, source code, full catalogue and website closed during the blind round. You can print this page or copy the journal tables into a notebook.

**Equipment** • A pencil, ruler and calculator will do. Open the linked CSV files in a spreadsheet for more precise readings. Work in three short sessions. Save your original notes even if you later change your mind.

## 1 · Read the sky as a graph

TESS measures how much light reaches selected groups of camera pixels. Such a group is called an **aperture**. More than one star can shine into it. Each point in a light curve records the brightness at one time or the middle value of several measurements. The interval between measurements is the **cadence**. A sector is a stretch of time when TESS watched a particular area of sky.

| What might happen | A clue to look for | Another possibility |
|---|---|---|
| A planet crosses a star, called a transit | A short dip that returns at regular intervals | An eclipse between two stars |
| A dark spot rotates into view | A smooth wave that changes shape | A star expanding and contracting |
| A star flares | A quick rise followed by a slower fade | A flash from a different source in the aperture |
| The camera shifts slightly | Several targets change at the same time | An unrelated coincidence |

A **baseline** is a brightness chosen as a reference. A useful choice is the median, the middle number after sorting. For an even number of measurements, average the two middle ones. Here the graphs use parts per million (ppm).

> Change in ppm = (measured brightness ÷ reference brightness − 1) × 1,000,000
>
> Change in percent = ppm ÷ 10,000

A purely mathematical example gives 99,900 counts compared with 100,000. The change is −1,000 ppm, or −0.1%. A negative value means dimmer than the reference. Zero does not mean the star has gone dark.

**Warm-up.** If the change is +3,500 ppm, what is the percentage? If a planet blocks 1% of a uniformly bright star, roughly what fraction of the star’s radius is the planet’s radius? Use the fact that a circle’s area grows with the square of its radius. Give a reason this rule can fail for a real telescope.

## 2 · Classify three hidden observations

Before counting points, write a rule for what will persuade you. For example, how many consecutive samples would you need to see above a chosen brightness? Would you change the rule if the time between samples changed? Record any later changes to your rule.

The graphs show corrected brightness. The CSV files also include the less processed aperture measurement. Both come from the same camera exposures. A value in the `cadences` column tells you how many exposures contributed to each point. All retained exposures have a TESS quality flag of zero. That cannot rule out every camera problem.

### Observation A

![Sample A, elapsed hours and brightness](exercises/A.svg)

[Open the measurements for A](exercises/A.csv) · Each point is a median over 20 minutes. Hour zero is a chosen starting time.

1. Mark the tops and bottoms of any repeated pattern. Is the star usually flat between dips? Does each cycle have the same height?
2. Estimate the spacing between peaks. For three peaks, subtract the first peak’s time from the third and divide by **two**. Repeat using low points. Explain any difference.
3. **Seal a prediction.** Choose a time for the next high point and a tolerance in minutes. Write both down. Could a similar high point appear by chance?
4. After recording your prediction, open [eight more hours](exercises/A-check.svg) or [the extra measurements](exercises/A-check.csv). Calculate the time error. Do not adjust the prediction. Record what the check supports and what it leaves undecided.

### Observation B

![Sample B, elapsed hours and brightness](exercises/B.svg)

[Open the measurements for B](exercises/B.csv) · Each point represents one two-minute exposure.

### Observation C

![Sample C, elapsed hours and brightness](exercises/C.svg)

[Open the measurements for C](exercises/C.csv) · Same time interval, cadence and vertical scale as B. Each target has its own median reference.

1. Describe B and C in words before naming a cause. Which has the highest point? Which has the longest group of points above +2,000 ppm?
2. Test a fixed rule on both. Count consecutive corrected points **strictly above +4,000 ppm**. Find the longest run. Report the elapsed time between the first and last centres of that run. If no points qualify, write “none”. Why would multiplying the number of points by two minutes give a different answer?
3. Find the median of the corrected points from hour 0 up to hour 0.5, then from 1.25 up to 1.75. Subtract the first median from the second. Repeat for aperture brightness. Do the two products agree on the direction?
4. If both stars showed exactly the same change, what might the telescope have done? If only one changed, could the camera still be responsible? Name one further observation that would help.
5. Choose one target for a follow-up. Describe its strongest alternative explanation and one result that would make you change your mind.

| Sample | Shape and measured size | Time or spacing | First explanation | Strongest alternative | Next check |
|---|---|---|---|---|---|
| A | | | | | |
| B | | | | | |
| C | | | | | |

**Stop here until your initial classifications are written down.** These excerpts were deliberately chosen to teach comparison. Three examples cannot tell us how common an event is among all stars.

## 3 · Check the project’s claims yourself

### Is the brightening in the sky or the instrument?

In [the comparison table](focus/comparison.csv), find TIC 231090784. A TIC number identifies a target in the TESS Input Catalog. The columns show median changes during a short window near BTJD 1341.90 against a local reference. BTJD counts days using a correction for the motion of the telescope relative to the Solar System’s centre of mass. One day is 1,440 minutes.

* Compare the corrected percentage with the largest **absolute** corrected change among the other stars. Divide the two magnitudes. Do the background and target brighten together?
* In [the pixel measurements](focus/summary.json), find sector 1 for this target. In `distance_px`, the first distance is to the target position and the second to a nearby star. Which is closer to the centre of the extra light? Could two unresolved stars still be there?
* In [the clean samples](../docs/focus.json), each pair gives BTJD and percent change relative to a sector median. Find the highest sample and convert its time difference from 1341.90 to minutes. Explain why this peak is different from the window median. Before calling the event new, look for the same object **and date** in a published flare list.

### Can a clock be trusted?

Open [the sector measurements](focus/sectors.csv). For TIC 144048277 compare the corrected peak frequency (`pdc_peak_per_day`) in sectors 1 and 103. A frequency of two cycles per day corresponds to a period of half a day. Calculate both periods as 1 ÷ frequency. Could the two frequencies be near a multiple of each other? What might a longer observation settle?

For TIC 369715879 find `subdwarf_null` in the [summary](focus/summary.json). Researchers shifted patterns in the frequency data and searched again for the strongest combined peak. Divide `exceeds` by `draws`. If many rearrangements equal or beat the real peak, how would you describe the evidence for a steady pulse?

### Can our search miss a planet?

Open [the injection experiments](../results/injections.csv). Researchers added artificial dips to real observations and tried to recover the period. A 1 in an `_ok` column means the strongest recovered period was within 1% of the injected period. These artificial dips are **practice tests only**.

1. Use trials 0–19. Count successes in `global_ok`, `median_ok` and `ensemble_ok` separately for each depth. Keep the denominator in your notes.
2. Decide which depths you would test next and why. How can you compare algorithms fairly when some stars are noisier than others?
3. Design a control with no added dip. Write down your rule for an alarm **before** testing. What could go wrong if you tried many rules and reported only the best one?

## Journal page · copy once per investigation

| Record | Your own notes |
|---|---|
| Date, data file, row range, units | |
| Question and prediction before opening extra data | |
| Comparison target or control and reason | |
| Fixed rule, time window, tolerance | |
| Sketch and measurements with working | |
| What changed when I altered one setting? | |
| Evidence against my preferred explanation | |
| What I could not check | |
| Current conclusion and next test | |
| What I did independently, tools used, help received | |

Write a four-sentence observing note. State what you measured, how you checked it, what else could explain it and what you would observe next. Keep your conclusions separate from the computer’s classifications. When finished, compare your reasoning with [the separate answer guide](answers.md).
