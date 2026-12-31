"""Check TESS sectors held out of the 2024 TrES-2 analysis. Refit the profile only on earlier sectors."""

from fit import *
from trends import series, solve


def run():
    r = pd.read_csv("targets.csv").iloc[0]
    assert r.kic == 11446443
    data = [extract(r, path) for path in sorted(W.glob(f"{r.kic}_T*.npz"))]
    train = [q for q in data if int(q[0][1:]) <= 75]
    late = [q for q in data if int(q[0][1:]) > 75]
    x, m, h = template(r, train)
    k = read_parts("timings")
    rows = []
    for style in ["early", "lower_limb", "round"]:
        model = m.copy()
        if style != "early":
            # Scale duration and edge to preserve equivalent half-depth width.
            grid, basis = profile(r, 2.0)
            z = h.copy()
            z[2] = 0.35 if style == "lower_limb" else 0.15
            if style == "round":
                z[1] = 0.78
            v = basis(z)
            model = (v + np.interp(-grid, grid, v)) / 2
            model = np.interp(x * sum(model > 0.5) / sum(m > 0.5), grid, model)
        for q in late:
            for item in fit_segment(r, q, x, model, h):
                kic, tag, mode, ne, n, N, t, sh, se = item[:9]
                d = series(
                    k[
                        (k.kic == r.kic)
                        & (k["mode"] == mode)
                        & k.file.str.startswith("K")
                    ]
                )
                y = d["shift"].to_numpy() * 60
                sig = d.error.to_numpy() * 60
                X = d.epoch.to_numpy()
                obs = sh * 60
                err = se * 60
                # Replace the published epoch and slope by fits to Kepler.
                predictions = []
                for qdot in [0.0, -4.45e-10]:
                    b, sd, res, stat, dof, L = solve(
                        X, y - 0.5 * 86400 * qdot * X**2, sig, 1
                    )
                    pred = np.array([1, N]) @ b + 0.5 * 86400 * qdot * N**2
                    model_error = (
                        np.linalg.norm(np.array([1, N]) @ L * sig)
                        * max(1, stat / dof) ** 0.5
                    )
                    predictions.extend([pred, model_error, obs - pred])
                # Compare the reported central ephemerides as printed in Table 6 as well.
                i0 = round((r.epoch + 2454833 - 2453957.635381) / r.period)
                e = N + i0
                linear = (
                    (2453957.635381 - 2454833 - r.epoch) + 2.47061355 * e - r.period * N
                ) * 86400
                dec = (
                    (2453957.635172 - 2454833 - r.epoch)
                    + 2.47061411 * e
                    - 0.5 * 4.45e-10 * e**2
                    - r.period * N
                ) * 86400
                rows.append(
                    [
                        style,
                        tag,
                        mode,
                        ne,
                        N,
                        obs,
                        err,
                        *predictions,
                        linear,
                        dec,
                        obs - linear,
                        obs - dec,
                    ]
                )
    out = pd.DataFrame(
        rows,
        columns="shape file mode events epoch obs err pred_lin err_lin oc_lin pred_dec err_dec oc_dec original_lin original_dec diff_lin diff_dec".split(),
    )
    out.to_csv("holdback.csv", index=False, float_format="%.10g")
    print(out[out["mode"] == "pdc"].round(3).to_string(index=False))


if __name__ == "__main__":
    run()
