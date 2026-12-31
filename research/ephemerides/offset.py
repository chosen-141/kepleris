"""How large a mission step could rescue a specified steady curvature?"""

from trends import *


def run():
    a = read_parts("timings")
    rows = []
    for mode in ["pdc", "sap", "linear", "floor"]:
        d = series(
            a[(a.kic == 11446443) & (a["mode"] == ("pdc" if mode == "floor" else mode))]
        )
        y = d["shift"].to_numpy() * 60
        s = d.error.to_numpy() * 60
        x = (d.bkjd.to_numpy() - 800) / 365.25
        v = -0.5 * 4.45e-10 * d.epoch.to_numpy() ** 2 * 86400
        j = d.file.str.startswith("T").to_numpy()
        if mode == "floor":
            s = np.hypot(s, np.where(j, 20, 3))
        for target in [0, 1]:
            b, e, r, chi, nu, L = solve(
                x, y - target * v, s, np.column_stack([np.ones(len(j)), x, 1.0 * j])
            )
            rows.append([mode, target, b[2], e[2], chi, nu])
    a = pd.DataFrame(rows, columns="mode curvature step_s error_s chi2 dof".split())
    a.to_csv("offset.csv", index=False, float_format="%.10g")
    print(a.to_string(index=False))


if __name__ == "__main__":
    run()
