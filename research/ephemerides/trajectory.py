"""Recover derivatives of projected velocity from the timing trajectory. Compare seasonal group deletions."""

from trends import *


def run():
    d = read_parts("timings")
    rows = []
    for mode in ["pdc", "sap", "linear", "floor"]:
        a = series(
            d[(d.kic == 10666592) & (d["mode"] == ("pdc" if mode == "floor" else mode))]
        )
        t = (a.bkjd.to_numpy() - 2167) / 365.25
        y = a["shift"].to_numpy() * 60
        k = a.file.str.startswith("K").to_numpy()
        sig = a.error.to_numpy() * 60
        if mode == "floor":
            sig = np.hypot(sig, np.where(k, 3.0, 20.0))
        years = np.floor((a.bkjd.to_numpy() - 100) / 365.25)
        for opt in ["quadratic", "cubic", "cubic_step", "quartic", "rv", "rv_step"]:
            H = (
                np.column_stack([t**j / j for j in (2, 3, 4)])
                * 365.25
                * 86400
                / 299792458
            )
            Z = H[
                :,
                : {"quadratic": 1, "cubic": 2, "quartic": 3}.get(opt.split("_")[0], 3),
            ]
            if opt.startswith("rv"):
                Z = Z @ np.array([34.9, 1.4, 0.033])[:, None]
            X = np.column_stack([np.ones(len(y)), t, Z])
            if "step" in opt:
                X = np.column_stack([X, 1.0 - k])
            for drop in [None, *np.unique(years)]:
                use = years != drop
                if np.ndim(use) == 0:
                    use = np.full(len(y), True)
                b, s, r, chi, nu, _ = solve(t[use], y[use], sig[use], X[use])
                v = b[2 : 2 + Z.shape[1]]
                values = np.full((3, 2), np.nan)
                values[: len(v), 0] = v
                values[: len(v), 1] = s[2 : 2 + len(v)]
                rows.append(
                    [
                        mode,
                        opt,
                        drop if drop is not None else -1,
                        nu,
                        chi,
                        *values.ravel(),
                        b[-1] if "step" in opt else np.nan,
                    ]
                )
    b = pd.DataFrame(
        rows, columns="mode model omitted dof chi2 a sa b sb c sc step_s".split()
    )
    print(b[(b["mode"] == "pdc") & (b.omitted == -1)].round(4).to_string(index=False))
    print(
        b[(b.model == "cubic") & (b.omitted != -1)]
        .groupby("mode")[["a", "b"]]
        .agg(["min", "max"])
    )
    b.to_csv("trajectory.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
