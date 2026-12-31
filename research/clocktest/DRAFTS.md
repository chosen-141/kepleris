# Drafts for review

**Unsent.** Before any submission, verify the raw observations and literature, identify the human reviewer and follow the receiving community’s policies on AI assistance. The requested work did not include contacting anyone.

## For an eclipsing-binary specialist

**Subject — A spectroscopic test for OGLE-LMC-ECL-20642**

Could you help check whether this timing solution is already known and whether spectra exist for this system? The target is Gaia DR3 4657654817218732672, MACHO 81.9126.80, at 05h 36m 56.06s, −69° 33′ 08.6″. It has G ≈ 16.3 and an inner period of 1.3441924 days.

An AI analysis for KEPLERIS found a 2,101-day variation with a timing semiamplitude near 1,965 seconds. Both halves shift together in OGLE photometry. The OGLE model predicts MACHO red and blue and Gaia G better than linear and quadratic ephemerides. It also wins in 23 of 26 additional TESS sectors after the model and test were recorded. Those sectors share observing years. The Gaia RP result is weaker and the earliest data show small phase offsets.

If the variation arises from orbital light travel time, the systemic velocity of the eclipsing pair should increase by roughly 40 km/s from January 2027 to January 2030. Do existing spectra sample useful phases? In particular, could line blending or changes in the light curve imitate the timing behaviour? The analysis has not had independent review and makes no priority claim.

[Evidence and methods](https://github.com/chosen-141/kepleris/blob/main/PREDICTIONS.md) · [Positions](centers.csv) · [Illustrative quadratures](windows.csv)

## For the authors of the 2024 timing tables

**Subject — Possible half-cycle formatting issue for OGLE-BLG-ECL-314826**

While reconstructing the ephemeris in [Hong et al. 2024](https://doi.org/10.3847/1538-3881/ad10aa), an AI analysis for KEPLERIS found two electronic entries at HJD 2452453.8304 and 2453184.9741. The labels read −5690 and −4775. Applying −5690.5 and −4775.5 to those entries reduces the RMS of the reconstructed model times over 39 rows from 4,741 to 2.26 seconds. Is this consistent with the internal cycle labels or is there another convention we should use? This check concerns the electronic representation. It leaves the observed times unchanged.

[Audit rows](cycle_audit.csv) · [Independent check of eclipse identity](label_test.csv)

## For Planet Hunters TESS discussion

**Subject — Can a nearby source explain an unusual TESS sector?**

This is a known eclipsing binary, OGLE-LMC-ECL-05057, at RA 75.217542°, Dec −68.205750°. I would welcome an independent pixel check of TESS sector 66. The period is about 1.04216 days. An AI reduction found a displaced maximum for one half of the phased light curve, although the full curve usually peaks near the catalogue position. Could another variable or a residual image defect explain this?

Please check each eclipse separately with neighbouring pixels and with another sector. This is a question for a discussion area that accepts known binaries. There is no planet claim. The [image fits](centers.csv) and [extraction details](README.md) are available for comparison.

## For a spectroscopist working on the Small Magellanic Cloud

**Subject — Can existing spectra test the timing cycle of OGLE-SMC-ECL-03437?**

Could you advise whether spectra or a previous timing solution are available for Gaia DR3 4689067276019771392, at RA 14.125333°, Dec −72.048833°? This known eclipsing binary has a 0.699-day orbit and G ≈ 16.54.

An AI analysis for KEPLERIS found a roughly 596-day timing modulation in OGLE data. The fixed cycle improved predictions over steady and quadratic timing in eight usable TESS sectors covering four observing years. The second and fourth harmonics in TESS both show timing shifts close to the predicted amplitude. The Gaia catalogue period comparison is inconclusive.

If light travel time causes the shifts, the pair’s systemic velocity should increase by roughly 65–76 km/s between mid-January and mid-October 2027 across the models examined. The dates were selected for a large predicted difference. Could observations of both stars across the inner orbit test this? Any guidance on earlier identifications, spectra or sources of timing bias would be appreciated. This analysis awaits independent review.

[Results and tests](https://github.com/chosen-141/kepleris/blob/main/REVIEW.md) · [Illustrative dates](quick_windows.csv)
