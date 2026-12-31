"""Sensitivity run with shorter baseline chosen after the primary transfer."""

from epoch import *


def main():
    k = 319.01
    r = targets.loc[k]
    u = r.koi_time0bk + np.arange(500) * r.koi_period
    pr = pd.read_csv("profiles.csv")
    pr = pr[(pr.koi == k) & (pr.flux == "PDC")].iloc[0]
    E = events(k, "T", window=1.9, custom=u)
    out = []
    for sub in [E, [e for e in E if e[0] == 80]]:
        for f in [1, 0]:
            out.append(grid(sub, pr, f))
    pd.DataFrame(out).to_csv("short.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    main()
