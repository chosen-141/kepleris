# How well do the eclipse models predict earlier observations?

We tested the [previously fitted OGLE-III/IV models](../next/disks.csv) against 1990s observations from the original MACHO Project and OGLE-II archives. This is retrospective. The earlier measurements were absent from our geometric fits. They were available to prior researchers, including [Hong et al. (2016)](https://arxiv.org/abs/1604.02200), who list the OGLE-II ID for SMC-02454. These observations establish no discovery priority.

![Historical comparisons with geometric models](historical.svg)

## LMC-07352 spans more than two proposed cycles

The earliest accepted MACHO blue observation and the last TESS mean time span 32.75 years. The 15.24-year OGLE-only apsidal model predicts a gap within 0.001 cycles of each independently fitted MACHO band average. Eclipse centres were fitted anew at the catalogue period, without forcing the OGLE shape, depth or phase. The fixed model also tracks the direction of change on either side of HJD 2450000. Both colours often sample the same nights. They are correlated.

| MACHO data | Points | Measured gap | OGLE model |
|---|---:|---:|---:|
| Red, all | 192 | 0.46867 ± 0.00208 | 0.46943 |
| Red, earlier | 59 | 0.4776 ± 0.0024 | 0.4814 |
| Red, later | 133 | 0.4637 ± 0.0018 | 0.4649 |
| Blue, all | 417 | 0.47070 ± 0.00236 | 0.47046 |
| Blue, earlier | 121 | 0.4821 ± 0.0073 | 0.4819 |
| Blue, later | 296 | 0.4655 ± 0.0024 | 0.4664 |

The brightness correlations are 0.920 red and 0.839 blue, allowing no time shift. The earlier 14.81-year fit scores 0.922 and 0.836. Thus this agreement supports a roughly 15-year clock but cannot by itself select either period to hundredths of a year.

## SMC-02454 exposes a limitation

In 307 OGLE-II difference photometry measurements the fitted gap is 0.50979 ± 0.00226 cycles. The 43.13-year solution predicts 0.51883, much closer than 0.41569 for the 95-year constrained refit. However, **the revised prediction misses by about 22 minutes**. A common phase adjustment of +0.01734 cycles to the input phase reduces relative-flux RMS from 0.03389 to 0.02500. The standard I reduction of many of the same exposures gives 0.50827 ± 0.00233. The catalogue reports 0.51. A longer baseline supports changing eclipse geometry while leaving a discrepancy to investigate. The test compares two simplified refits. It does not reproduce Hong et al.'s complete model.

## LMC-14013 remains difficult

The MACHO red correlation is 0.521 for the 51.28-year refit and 0.290 for the 40.1-year constrained fit. Blue correlations are weak at 0.172 and 0.105. The original local gap fit starts at phase 0.5 and limits secondary phase to 0.34–0.66. Its second dip is weak or at a boundary. These local gaps are unreliable. The published apsidal motion is described by [Zasche et al. (2020)](https://arxiv.org/abs/2008.08362).

A [post hoc wider fit](wide.csv) with four starting pairs and secondary phase 0.22–0.78 finds **0.68872 ± 0.00552 cycles** in red, compared with 0.68039 for the free fit and 0.62131 for the constrained fit. The exponent-three estimate is 0.69100. The blue secondary remains unreliable. The wider search also recovers the narrow-window Gaussian results in the other two fields. This follow-up used the model predictions to diagnose the failed fit, so the red measurement merits an independent check.

## What was actually tested

* [Match distances](matches.csv) use the nearest four positions per selected field within the field search, without proper-motion correction. MACHO 23.4150.200 is the OGLE-III alias for LMC-07352 at 0.78 arcsec. MACHO 3.6849.373 is 0.80 arcsec from LMC-14013, with the nearest alternative 2.43 arcsec away. The red waveform supports association but blending remains possible. Nearest entries to SMC-04686 and SMC-05247 in field 206 lie 196 and 507 arcsec away. Neither has an OGLE-II ID in the OGLE-III/IV tables. No persuasive early association was made for those two systems.
* The [OGLE-II catalogue](https://www.astrouw.edu.pl/ogle/ogle2/var_stars/smc/ecl/) of Wyrzykowski et al. (2004), Acta Astronomica 54, 1 identifies SMC SC6 100378 as entry 743, OGLE005228.46-731846.7. The 1.718020-day period and coordinates agree with SMC-02454. The nearest MACHO entry is 1.95 arcsec away. Only 12 blue points and no red points passed cuts there. We reject this association as evidence.
* [Counts](counts.csv) total 2,626 usable band measurements including overlapping reductions and the 12 rejected-association points. For MACHO, available means passing the archive cut flag. We use instrumental magnitudes, quoted uncertainty between 0 and 0.15 mag, and deviations under 0.6 mag from the median. We convert MJD per the archive schema to approximate HJD UTC with a geocentric light-time correction. OGLE times are HJD. All tabulated times subtract 2450000.
* [Predictions](predictions.csv) fit an offset and nonnegative scale to each model in relative flux with inverse variance weights and a 0.025 mag floor. The phase-corrected fit is a secondary check. [Yearly scatter](blocks.csv) uses the same global scale. [Gap fits](gaps.csv) use two Gaussian profiles or exponent three, soft-L1 loss and linearized 10-day cluster errors. These omit model and long-term systematic uncertainty. Part 0 means all, 1 before day zero and 2 afterwards. The predictions average instantaneous model separations over actual sampling. Finite windows can bias a fitted gap relative to that average.
* [Rotation controls](rotations.csv) shift model phases independently in 90-day blocks on a 1,024-step grid for 999 trials per test. No trial matched the LMC-07352 correlations. This conditional test concerns coherence at a fixed period. It excludes candidate selection and does not estimate the false-alarm rate of a blind search.

## Replay

Run from this directory with the populated [Magellanic OGLE cache](../magellanic/README.md) and dependencies from [the primary study](../next/README.md). A network connection is required for the first step. Check [hashes](history_sources.csv). For the large MACHO photometry tiles the hashes cover only extracted lines with the exact listed identifiers.

```sh
export H=/tmp/kepleris-history OG=/tmp/kepleris-clouds
export V="$H" A="$H" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONPATH="$PWD/../next:$PWD/../accelerations:$PWD/../magellanic:$PWD/../../src"
python archive_fetch.py
python positions.py
python backtest.py
python gaps.py
python wide.py
python graph.py
python verify.py
```

The [MACHO archive](https://macho.nci.org.au/) requests this acknowledgement.

> This paper utilizes public domain data obtained by the MACHO Project, jointly funded by the US Department of Energy through the University of California, Lawrence Livermore National Laboratory under contract No. W-7405-Eng-48, by the National Science Foundation through the Center for Particle Astrophysics of the University of California under cooperative agreement AST-8809616, and by the Mount Stromlo and Siding Spring Observatory, part of the Australian National University.
