"""Check sizes and candidate summary independently from frozen checks."""

import pandas as pd

s = pd.read_csv("seeds.csv")
x = s.drop_duplicates("kic")
assert len(s) == 480 and len(x) == 60
assert x.n.sum() == 3020984 and x.train.sum() == 2005821 and x.periods.sum() == 377625
d = pd.read_csv("checks.csv")
assert len(d) == 480
assert not d.duplicated(["kic", "sign", "rank"]).any()
z = d[(d.train_n >= 8) & (d.late_n >= 4) & (d.train_depth > 0) & (d.train_sap > 0)]
for sign, a in z.groupby("sign"):
    print(
        "Sign",
        sign,
        "eligible",
        len(a),
        "phase <= 0.01",
        sum(a.late_phase <= 0.01),
        "phase <= 0.05",
        sum(a.late_phase <= 0.05),
    )
    print(
        a.sort_values("late_stat", ascending=False)
        .head(4)
        .round(4)
        .to_string(index=False)
    )
