# Independent workbook answers

## Reading the two fields

**A is OGLE-GD-ECL-000002.** There are 1,848 usable I observations. The period is 1.0710766 days. The wrapped dip near zero and the deeper dip near 0.50 are consistent with two eclipses. The flat portions suggest the projected stars are separated through much of the orbit. A depth of 0.531 mag corresponds to about 39% loss of light.

**B is OGLE-GD-ECL-000003.** There are 1,960 usable I observations. The period is 5.5717095 days. The brightest parts of the curve are near phases 0.27 and 0.72. The broad changes can include tidal distortion, heating, spots or a variable neighbour. A binned range of 0.264 mag means about 22% loss. These are approximate folded ranges, not radii. The shallow or deep event can be assigned phase zero depending on the catalogue and epoch.

A high-resolution observation in and out of eclipse can isolate which point of light fades. If the neighbour fades, the brighter star can remain unchanged. Even if the brighter component fades, an unresolved pair inside the same image can remain. There is no unique physical classification from these graphs alone.

## Predicting the gap

The system is OGLE-BLG-ECL-116892. One orbit is 39.0572 hours. A gap of 0.50107 gives 19.5704 hours, about 2.5 minutes beyond halfway. The extrapolation gives 0.50107 − 1411 × 0.0000185 = 0.4749665 or about 18.55 hours. A common shift of both minima cancels when subtracting their times.

The four sector 91 estimates run from 0.474997 to 0.475223. Sector 92 yields about 0.47385–0.47407. Your simple prediction is very close. The example uses a rate selected from the existing data. It tests your arithmetic and the behavior of a short extrapolation. It cannot show that the spacing keeps dropping linearly forever.

A genuine long-term test would choose a model and timestamp before a new observing season, time both eclipses with another instrument and report the result even if it disagrees. Four reductions of one TESS sector share images, sampling and many noise sources.

[Graph generator](practice.py) · [Survey data manifest](inputs.csv) · [Independent timing rows](bgap.csv)
