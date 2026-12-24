# Test defined before inspecting TESS flux

The [Kepler residual screen](../full/checks.csv) selected KIC 6196457. For an independent TESS test, hold these central values fixed.

- Period 21.40465589 d, epoch BKJD 138.2738059 (BTJD −2028.7261941), duration 3.9232608 hours and reference depth 27.57372468 ppm.
- Primary observations are all available two-minute TESS SPOC light curves for TIC 121943724. Take quality-zero finite time, PDCSAP and SAP. Exclude known KOIs b, c and d within 1.05 full durations of their linear predicted centres from the cumulative table. Test each published KOI as a positive control masking only the other known KOIs.
- Estimate a local line from the two shoulders at 0.8–1.8 full durations from each predicted centre and subtract the mean inside half a duration. Require at least 45% nominal interior coverage and 25% per shoulder. Average window depths equally, using unfiltered PDCSAP as primary and SAP for comparison.
- Compare the fixed mean to equal-coverage random phase shifts preserving the period and actual cadence gaps. Use a lower-tail probability for flux (upper tail for positive depth). Report uncertainty and sensitivity via test-depth injections. A low p value alone is insufficient for a candidate claim. Require multiple consistent signals, controls, alias and contaminant checks before promotion.
- Any alternate epoch, search for timing shifts, alternate photometry, or filtering uses exploratory evidence. Neither the original Kepler photometry nor overlapping TESS reductions can provide additional independent validation.
