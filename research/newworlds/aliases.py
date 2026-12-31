"""How well can these new timings separate the two published KOI-319 modes?
This is a harmonic sensitivity analysis, not an integration of osculating elements.
"""

from screen import *
from scipy.special import logsumexp
import tarfile, io


def context():
    for r in pd.read_csv("literature.csv").itertuples():
        if r.file not in ("nsource", "ps319"):
            continue
        f = V / r.file
        if not f.exists():
            req = requests.get(r.url, timeout=60)
            req.raise_for_status()
            f.write_bytes(req.content)
        assert digest(f) == r.sha256
    with tarfile.open(V / "nsource") as arc:
        tx = arc.extractfile("ms.tex").read().decode(errors="replace")
    assert all(i in tx for i in ["80.099", "109.20", "319.01"])
    a = pd.read_csv(V / "ps319")
    row = a[a.pl_refname.str.contains("EXOFOP")].iloc[0]
    return row.pl_tranmid, row.pl_orbper


def basis(n, f, H):
    phi = 2 * np.pi * n[:, None] * np.arange(1, H + 1) * f
    return np.column_stack([np.ones(len(n)), n / 100, np.cos(phi), np.sin(phi)])


def posterior(n, y, s, m, f, H):
    A = basis(n, f, H) / s[:, None]
    z = y / s
    C = np.linalg.inv(A.T @ A)
    b = C @ A.T @ z
    chi = np.sum((A @ b - z) ** 2)
    scale = max(1, chi / (len(z) - A.shape[1]))
    B = basis(m, f, H)
    return chi, B @ b, B @ C @ B.T * scale, np.sqrt(scale)


def prediction(means, covs, tt, ee):
    C = covs + np.diag(ee**2)
    resid = tt - means
    sq = np.einsum("ni,nij,nj->n", resid, np.linalg.inv(C), resid)
    return -0.5 * (sq + np.linalg.slogdet(C)[1] + len(ee) * np.log(2 * np.pi))


def run():
    ex0, exP = context()
    KOI, t = inputs()
    ep = KOI.loc[319.01]
    P = ep.koi_period
    T = ep.koi_time0bk
    ts = t[(t.KOI == 319.01) & (t.Out == 0) & (t.Over == 0)]
    n = ts.N.values - 1
    y = (ts.time.values + ts["O-C"].values / 1440 - T - P * n) * 1440
    s = ts["e_O-C"].values
    allpts = []
    pts = pd.concat([pd.read_csv("epoch.csv"), pd.read_csv("short.csv")])
    for z in pts[(pts.koi == 319.01) & (pts.n == 1)].itertuples():
        time = z.t0 + z.shift / 1440 + 2454833
        j = round((z.t0 - T) / P)
        allpts.append(
            dict(
                sector=z.sector,
                flux=z.flux,
                epoch=j,
                bjd_tdb=time,
                bjd16=z.t0 + z.shift16 / 1440 + 2454833,
                bjd84=z.t0 + z.shift84 / 1440 + 2454833,
                oc_DR25=z.shift,
                sigma=(z.shift84 - z.shift16) / 2,
                oc_ExoFOP=(time - ex0 - round((time - ex0) / exP) * exP) * 1440,
                ex_epoch=ex0,
                ex_period=exP,
            )
        )
    pt = pd.DataFrame(allpts)
    pt.to_csv("late_times.csv", index=False, float_format="%.15g")
    print(pt.round(5).to_string(index=False))
    m = pt[pt.flux == "PDC"].epoch.values
    out = []
    fore = []
    scans = []
    # Mirror the fundamental phase about Nyquist. Both signs can be fit with the same coefficients up to a sine reversal.
    for H in [2, 3, 4, 5, 6]:
        grid = np.linspace(0.411, 0.435, 481)
        sols = [posterior(n, y, s, m, f, H) for f in grid]
        chi, means, covs, scale = map(np.array, zip(*sols))
        mirror = posterior(n, y, s, m, 1 - grid[chi.argmin()], H)
        assert (
            abs(mirror[0] - chi.min()) < 1e-7
            and np.max(abs(mirror[1] - means[chi.argmin()])) < 1e-6
        )
        fitted = grid[np.argmin(chi)]
        for mode, center, sd in [("M1", 80.099, 0.056), ("M2", 109.2, 0.265)]:
            per = P / (1 - grid) if mode == "M1" else P / grid
            f0 = 1 - P / center if mode == "M1" else P / center
            a, b, c, d = posterior(n, y, s, m, f0, H)
            # Freeze noise inflation at the best-fitting Kepler value for the frequency profile.
            logw = (
                -0.5 * (chi - chi.min()) / scale[chi.argmin()] ** 2
                - 0.5 * ((per - center) / sd) ** 2
            )
            logw -= logsumexp(logw)
            w = np.exp(logw)
            avg = w @ means
            C = np.sum(
                (covs + (means - avg)[:, :, None] * (means - avg)[:, None, :])
                * w[:, None, None],
                axis=0,
            )
            scans.append(
                dict(
                    harmonics=H,
                    n=len(n),
                    mode=mode,
                    frequency=fitted,
                    P_eff=per[chi.argmin()],
                    P_published=center,
                    chi_min=chi.min(),
                    chi_center=a,
                    inflation=scale[chi.argmin()],
                )
            )
            for i, j in enumerate(m):
                fore.append(
                    dict(
                        mode=mode,
                        harmonics=H,
                        epoch=j,
                        fixed=b[i],
                        err_fixed=np.sqrt(c[i, i]),
                        mixed=avg[i],
                        err_mixed=np.sqrt(C[i, i]),
                    )
                )
            for flux in ["PDC", "SAP"]:
                obs = pt[pt.flux == flux]
                for L in [2, 3]:
                    tt = obs.oc_DR25.values[:L]
                    ee = obs.sigma.values[:L]
                    ll = prediction(means[:, :L], covs[:, :L, :L], tt, ee)
                    det = prediction(b[None, :L], c[None, :L, :L], tt, ee)
                    out.append(
                        dict(
                            mode=mode,
                            flux=flux,
                            n=L,
                            harmonics=H,
                            mixed=logsumexp(ll + logw),
                            fixed=det[0],
                        )
                    )
    for name, q in [
        ("alias_fit", scans),
        ("alias_forecast", fore),
        ("alias_likelihood", out),
    ]:
        pd.DataFrame(q).to_csv(name + ".csv", index=False, float_format="%.9g")
    a = pd.DataFrame(out)
    d = a.pivot(
        index=["flux", "n", "harmonics"], columns="mode", values=["mixed", "fixed"]
    )
    diff = d.xs("M1", axis=1, level=1) - d.xs("M2", axis=1, level=1)
    diff.to_csv("alias_delta.csv", float_format="%.9g")
    print(diff.round(3))


if __name__ == "__main__":
    run()
