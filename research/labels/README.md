# An independent arithmetic check of 1,536 eclipse timings

Only **two entries in one of the 32 systems** show a half-cycle discrepancy. The two candidate changes below make the timing columns agree much better, though a small discrepancy remains. This is an internal check on [Hong et al. 2024](https://doi.org/10.3847/1538-3881/ad10aa), not a new observation or an official correction.

| Table 4 file line | HJD − 2450000 | Printed cycle | Inferred cycle | Linear mismatch before → after, seconds | Quadratic mismatch before → after, seconds |
|---|---:|---:|---:|---:|---:|
| 240 | 2453.8304 | −5690 | −5690.5 | −34511.37 → +5.59 | −34510.21 → +10.40 |
| 241 | 3184.9741 | −4775 | −4775.5 | −34514.83 → +2.13 | −34513.59 → +6.43 |

Both lines belong to **OGLE-BLG-ECL-314826**. We used the dates minus each of the first two observed-minus-calculated columns to recover the two calculated times. The third residual column in Table 5 uses a different physical model and was not needed to check the tags. We used neither published coefficients nor photometry. For each star the median pairwise slope of the linear clock and the median intercept screen out rows more than 0.02 cycles away. Excluding the tested point and screened outliers, we independently fit a line and a quadratic to the remaining calculated times, then test shifts of zero or ±0.5 cycle. The table reports signed discrepancies at the withheld points. [All systems](summary.csv) · [Rows preferring another label or exceeding 20 seconds](flags.csv). These residuals measure internal arithmetic, not observational timing precision.

[Table 4](https://content.cld.iop.org/journals/1538-3881/167/1/18/revision2/ajad10aat4_mrt.txt) has 274 entries and specifies an integer I5 cycle field at bytes 29–33. It cannot encode either proposed value. Both printed values match truncation toward zero, although this does not establish the actual mechanism. Rounding ties to even would send −4775.5 to −4776. [Table 5](https://content.cld.iop.org/journals/1538-3881/167/1/18/revision2/ajad10aat5_mrt.txt) specifies F8.1, yet all 1,262 cycle fields have fractional digit zero. Fixed-column and whitespace parsing agree throughout. [The revision 1 copy](alternate.csv) of Table 4 has the same SHA-256 as revision 2. These copies are not independent evidence of the original intended tags.

## Can rounding alone explain the residual mismatch?

[Minimax fit](precision.csv) uses linear programming for each system. We allowed half a printed step of rounding for HJD (4.32 seconds) and each residual (0.432 seconds). Table 5 prints all 1,262 O−C1 values with a trailing zero, so we allow 4.32 seconds for this column there. We then minimize the common multiplier of those tolerances required for an unrounded date to agree with both clocks. This is equivalent to requiring pairwise intersection of the three date intervals, including the one implied by each calculated time plus its printed residual.

For the other 31 systems the multiplier stays below one. For BLG-314826 it drops from **3425.34 to 1.506** after both inferred changes. [All eight alternative pairs](branches.csv) require factors above 3251. Omitting both rows gives 0.801. A blank shift in that table means an omitted row. Thus the proposed labels are strongly preferred under the clock assumptions. They do not give an exact reconstruction at the stated rounding precision. The original unrounded epochs and cycle convention should be checked with the authors. See the [photometric tests](../clocktest/README.md) for independent evidence.

## Replay

Run these commands here with Python, NumPy, SciPy and Requests. An existing W cache may contain the files final4 and final5. The code verifies both hashes. The last command is an optional crosscheck of alternate hosts.

```sh
export W=/tmp/clock-labels OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python audit.py
python lattice.py
python branches.py
python verify.py
python fetch_alt.py
```

AI performed the analysis and wrote the code and note. No author or journal was contacted.
