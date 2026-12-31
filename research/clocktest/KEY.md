# Eclipse lab answer guide

## The two hidden observations

Both are OGLE-LMC-ECL-20642. Example A uses TESS sector 35 with 2,690 retained measurements. B uses sector 11 with 821. Both show two broad dips separated by roughly half an orbit. In A the deeper minimum is near 0. In B it appears a little later, around phase 0.02. The shallower eclipse provides a useful check. A cautious answer of “hard to tell from the graph” is reasonable because the points represent wide bins.

If only one eclipse moved, check the shape of that eclipse and the orientation of an elliptical orbit. A changing light path should delay the two eclipses together on long timescales. Starspots could distort the measured minimum. Nearby stars can add their own dips.

## Arithmetic

One orbit lasts 1,935.637 minutes. A shift of 0.0187 corresponds to about 36.2 minutes, and 0.00444 corresponds to about 8.59 minutes. Each bin covers about 38.7 minutes. The smaller shift is especially hard to see. The research fit uses individual measurements throughout each dip. A good template can locate the shift more precisely than the spacing of points in this display. The supplied fractions approximate model differences on those dates, not direct measurements from the plot.

## Scores

A gives 0.642272 − 0.642631 = −0.000359. The quadratic clock has a tiny advantage. The cycle loses under both rules. B gives 0.662867 − 0.629439 = +0.033428. The cycle wins under both. These two examples were selected to illustrate the difference. Do not use their win fraction to estimate success in the whole survey.

To check, open [the measurements](second_tess.csv), select the target and aperture 0, then look at sectors 35 and 11. The three scores are in line, quad and cycle. A useful extension is to compare the other three reductions. They use the same telescope images.

## A fair velocity test

Obtain several spectra near opposite sides of the orbit at each widely separated date. Measure both stars when possible. Fit the rapid orbital motion before comparing the common motion. Use the same wavelength calibration. A rise of +2 ± 3 km/s would challenge this specific model. A rise of +39 ± 4 km/s would support it. Neither value on its own identifies a third body. Those two values are hypothetical. No such spectra were obtained in this study.

A good lab record distinguishes your prediction, your arithmetic, the measurements made by the telescope, and the computer analysis provided here. Disagreement is useful if you record how it happened.
