"""Finite Monte Carlo uncertainty for KIC 9145984 sign reversals."""

from pathlib import Path
import pandas as pd
from scipy.stats import binomtest

D = Path(__file__).resolve().parent


def main():
    base = pd.read_csv(D / "null5984.csv")
    paired = pd.read_csv(D / "null_restored5984.csv")
    rows = []
    for run, tests in [
        ("original", base[base.tag.str.startswith("flip")]),
        ("restored", paired),
    ]:
        benchmark = base[(base.tag == run) & (base.sign == 1)].iloc[0]
        for metric in ["score", "normalized", "worst_delete_one"]:
            for side, data in [
                ("dip", tests[tests.sign == 1]),
                ("either", tests),
                ("rise", tests[tests.sign == -1]),
            ]:
                values = data.groupby("tag")[metric].max()
                k = int((values >= benchmark[metric]).sum())
                n = len(values)
                ci = binomtest(k, n).proportion_ci(
                    confidence_level=0.95, method="exact"
                )
                rows.append(
                    dict(
                        run=run,
                        metric=metric,
                        side=side,
                        threshold=benchmark[metric],
                        exceed=k,
                        trials=n,
                        plus_one=(k + 1) / (n + 1),
                        mc_low=ci.low,
                        mc_high=ci.high,
                    )
                )
    pd.DataFrame(rows).to_csv(D / "null_summary.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    main()
