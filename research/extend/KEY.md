# Answers and checks

## 1 · Two kinds of eclipse

**A is OGLE-BLG-ECL-194769.** There are 1,368 usable OGLE-III measurements. The catalogue period is 4.2876572 days. The two dips at phases 0.171 and 0.672 are about 0.425 and 0.430 magnitudes deep. A 0.43 magnitude decrease removes about 33% of the light. An automatic search might report roughly 2.144 days because the two eclipses look almost identical. With light alone the doubled period may remain ambiguous.

**B is OGLE-BLG-ECL-268742.** The 1,028 measurements fold at 3.0169 days. The large dip near 0.17 reaches about 1.03 magnitudes below the median, roughly 61% light loss. There is a shallow feature near 0.68, about 0.06 magnitudes below the median. Measuring against the neighbouring baseline changes these numbers. The eclipses suggest very different surface brightnesses or geometries. The deep dip makes an ordinary small planet a poor explanation. Unrelated light dilutes a dip. Neither graph tells us the masses.

## 2 · The unseen observations

The source was OGLE-BLG-ECL-132814. [Open the five held-back shifts](reveal.csv) after recording your forecast. In order they are +0.02292, +0.03417, +0.04166, +0.02856 and +0.01256 cycles. The shift rose and then fell. A straight line rising indefinitely misses the last two points. A turning model can miss the height or the timing of the peak.

The computer's [separate test](checks.csv) uses root mean square error, which gives extra weight to large mistakes. A line fitted to all 18 early seasons scored 0.0350 cycles. A fitted wave plus a line scored 0.0212. Your method may win or lose on mean absolute error. Never erase the first result. This example was selected with knowledge of the data.

## 3 · Overlapping starlight

The reduction is (0.0567 − 0.0290) / 0.0567 ≈ 49%. A mixed aperture could contain two unrelated eclipsing binaries. Image the field with a telescope that separates the two positions during each predicted dip, then repeat outside eclipse for comparison. Similar distances and motions would help test a physical relationship. They cannot alone prove binding.

[Computer preparation](exercise.py) used OGLE data, shifted the displayed phase by 0.17, subtracted the median magnitude and binned in 160 phase intervals. The project owner supplied the research goal. AI performed the calculations. Add only the work you actually did to your own record.
