"""Check sensitivity to offsets between TESS exposure modes."""

from summary import *


def run():
    tables = [table(x) for x in ["space", "middle", "extra"]]
    d = pd.concat(tables)
    z = table("trend")
    rows = []
    for n in z[z["sample"] == "extra"].name:
        a = d[(d.name == n) & (d.error >= 0.1)].copy()
        t = (a.t - a.t.mean()).values / 365.25
        mode = np.select([a.dt > 0.013, a.dt > 0.005], [0, 1], 2)
        x = np.column_stack([np.eye(3)[mode], t])
        h = np.linalg.pinv(x)
        row = [n, len(a)]
        for f in [a.response, a.aperture]:
            beta = h @ f
            err = np.linalg.norm(
                h[-1] * (f - x @ beta) / np.maximum(0.02, 1 - (x * h.T).sum(1))
            )
            row.extend([beta[-1], err])
        rows.append(row)
    u = pd.DataFrame(rows, columns="name n slope err aperture apErr".split())
    u.to_csv("cadence.csv", index=False, float_format="%.7g")
    print(u.round(3).to_string(index=False))


if __name__ == "__main__":
    run()
