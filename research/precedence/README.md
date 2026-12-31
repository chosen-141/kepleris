# Literature and Gaia checks for two eclipse clocks

Both stars have known short-period eclipses. The precise precedence of the longer timing patterns remains open. The most informative additional result is a **consistency check on the apparent inner period** for LMC-20642.

## What Gaia measured

The [Gaia DR3 archive](https://gea.esac.esa.int/archive/) reports a two-Gaussian eclipse solution for each of the two close matches. Both are independently classified ECL by the Gaia variability classifier. Their source records report no RVS data, and the five tested tables for two-body orbital solutions, astrometric acceleration, nonlinear spectroscopic solutions, variability-induced motion and variability epoch radial velocities returned no data rows. This provides no independent radial-velocity confirmation or exclusion of an outer orbit. See the [queries](requests.csv) and [additional DR3 results](detail.csv). The summary column is a preview limited to 1,500 characters. The headers plus values used for the Gaussian shapes fit inside that limit.

| OGLE field | Gaia DR3 | Gaia binary period (days) | Formal error (s) | Gaia minus line (s) | Gaia minus timing cycle (s) |
|---|---|---:|---:|---:|---:|
| LMC-20642 | 4657654817218732672 | 1.344137365 | 1.39 | −4.60 | +0.19 |
| SMC-03437 | 4689067276019771392 | 0.699038518 | 0.25 | +0.57 | +0.64 |

The final columns use equal observation weights. A changing light arrival time alters the apparent orbital frequency. Project each [OGLE-only timing fit](../clocktest/cloud_models.csv) in cycles onto a line at the [accepted Gaia G dates](../clocktest/mc_requests.csv). Subtract its slope from the catalogue frequency and invert. This is an approximation to the period which a constant-frequency fit would measure. It does not rerun Gaia’s period search. We used 40 G visits for LMC and 44 for SMC.

For LMC, weighting by the squared gradient of the Gaia light curve gives +0.10 s, or −0.02 s with additional squared flux-to-error weights. The observed agreement is much finer than the Gaia formal precision. In a [phase sensitivity test](orientations.csv) **1,108 of 3,600** evenly spaced outer phases match within one formal error with equal weights. The period alone only weakly constrains the outer phase. For SMC, the cycle residual spans +0.37 to +0.70 s. This test does not select the proposed 596-day clock.

The [full table](periods.csv) includes a negative result. Adding just the timing curvature left over after the linear projection to the already fitted Gaia waveform increases the unweighted LMC RMS from 0.0105 to 0.0110 mag, and SMC from 0.0112 to 0.0139 mag. We did not refit the shape or allow the depths to change. The same Gaia observations underlie the [earlier transfer tests](../clocktest/external.csv). These comparisons are correlated. The formal errors omit uncertainty in the timing models and survey systematics. Neither the apparent period nor waveform residuals establish a third body.

## Scope of the priority check

* [OGLE aliases](../magellanic/sources.csv) for SMC-03437 include OGLE-SMC-ECL-3437, SMC108.6.35219 and SMC719.26.616. For LMC-20642 they include LMC176.5.42365, LMC516.27.75 and MACHO 81.9126.80. We searched 14 terms including Gaia IDs, period strings and coordinate strings. The latter are search probes only. All 14 arXiv metadata queries and nine successful OpenAlex searches returned zero results. Five OpenAlex requests remained rate-limited [on retry](retried.csv). SIMBAD, Sesame and VizieR requests were unsuccessful. HTTP failures do not constitute negative evidence.
* We [screened 29 cached documents](papers.csv), including PDF text and source versions of some papers, representing 24 distinct arXiv identifiers or journal URLs. Checks used alias patterns, truncated short orbital periods and coordinates in both decimal and sexagesimal forms. No match in identifiers, periods or paired coordinates was found. One RA-only match in [Zasche et al. 2020](https://arxiv.org/abs/2008.08362) is **LMC-20648**, MACHO 81.9127.131, approximately 258 arcseconds north. This is a different system.
* Search coverage is limited. Catalogue tables omitted from the paper text, unrelated aliases, rounding, PDF conversion and formula markup can defeat literal matching. Before any priority claim, search ADS and current supplementary catalogues by position, source ID, inner period and possible outer period.

## Replay

Run inside research/precedence. X must point to the existing clocktest cache, P to the priority paper texts and V to the next paper texts. Use Python, requests and NumPy. Use a fresh copy for live requests. Service outcomes can change. The numerical checks can run from the frozen detail table and the two cached Gaia epoch files.

```sh
export OPENBLAS_NUM_THREADS=1
python look.py
python retry.py
python detail.py
python scan.py
python compare.py
python verify.py
```
