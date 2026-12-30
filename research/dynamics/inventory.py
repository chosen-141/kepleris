import pandas as pd

from obtain import D, read

if __name__ == "__main__":
    for key in ["times", "htt", "h17m", "rowe2", "ofir1", "summary", "mcrot"]:
        if (D / key).exists():
            a = read(key)
            print(
                key,
                len(a),
                a.KOI.nunique() if "KOI" in a else "",
                a.columns[:10].tolist(),
            )
    m = pd.read_csv(D / "masses", low_memory=False)
    print("masses", m.groupby("pl_bmassprov").pl_bmasse.describe().round(2))
    print(m.groupby("pl_bmassprov").pl_name.nunique())
    print(m.ttv_flag.value_counts(dropna=False))
    k = pd.read_csv(D / "koi.csv", low_memory=False)
    print("cat", k.koi_disposition.value_counts(), len(k))
