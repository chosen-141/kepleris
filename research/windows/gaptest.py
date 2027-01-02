"""Within each sector compare the last few hours before gaps to earlier data."""

from tess import *


def run():
    out = []
    for s in pd.read_csv("tesslog.csv").query('status=="ok"').sector:
        t, y, pc, w, ap, psf, r = load(s)
        for k in np.where(np.diff(t) > 0.50)[0]:
            age = t[k] - t
            j = (age >= 0) & (age < 0.55)
            g = (age > 2) & (age < 3.5)
            if sum(j) < 8 or sum(g) < 15:
                continue
            a = np.median(y[g], axis=0) - np.median(y[j], axis=0)
            out.append(
                [
                    s,
                    t[k],
                    t[k + 1] - t[k],
                    j.sum(),
                    g.sum(),
                    a @ w,
                    a @ ap,
                    r[a.argmax()],
                ]
            )
    a = pd.DataFrame(
        out, columns="sector time gap n reference signal aperture offset".split()
    ).sort_values("signal", ascending=False)
    a.to_csv("gaps.csv", index=False, float_format="%.10g")
    print(len(a), a.sector.nunique())
    print(a.head(10).round(2).to_string(index=False))


if __name__ == "__main__":
    run()
