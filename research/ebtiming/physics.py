"""Conditional orbital scales, astrometric covariance propagation and timing stability."""

import ast
import numpy as np, pandas as pd
from gaia_orbit import sky, ORIGIN, shape, regress, target
from validate import read, samples, save

AU_SECONDS = 499.004783836
N = 8192
rng = np.random.default_rng(11295026)


def orbit_samples(o, n):
    # Gaia DR3 NSS Orbital solution fields, lower triangle in archive order.
    names = [
        "ra",
        "dec",
        "parallax",
        "pmra",
        "pmdec",
        "a_thiele_innes",
        "b_thiele_innes",
        "f_thiele_innes",
        "g_thiele_innes",
        "period",
        "t_periastron",
        "eccentricity",
    ]
    mu = o[names].to_numpy(dtype=float)
    err = o[[k + "_error" for k in names]].to_numpy(dtype=float)
    corr = np.eye(12)
    corr[np.tril_indices(12, -1)] = np.array(ast.literal_eval(o.corr_vec))
    corr += np.tril(corr, -1).T
    assert np.linalg.eigvalsh(corr).min() > 0
    print("correlation min eigenvalue", np.linalg.eigvalsh(corr).min())
    vals = rng.multivariate_normal(mu, corr * err[:, None] * err, n)
    vals[0] = mu
    return vals


def evaluate(vals, t, Y, order=1):
    plx = vals[:, 2]
    M = vals[:, [5, 7, 6, 8]].reshape(-1, 2, 2)
    U, S, V = np.linalg.svd(M)
    i = np.arccos(np.linalg.det(M) / S[:, 0] ** 2)
    cs = V[:, -1, :]
    # Resolve SVD sign consistently with the nominal orbital solution.
    cs *= np.sign(cs @ cs[0])[:, None]
    P, tp, e = vals[:, 9:].T
    mean = (t[None, :] - ORIGIN - tp[:, None]) * (2 * np.pi / P[:, None])
    E = mean.copy()
    for _ in range(12):
        E -= (E - e[:, None] * np.sin(E) - mean) / (1 - e[:, None] * np.cos(E))
    Z = (np.cos(E) - e[:, None]) * cs[:, 0, None] + np.sqrt(
        1 - e[:, None] ** 2
    ) * np.sin(E) * cs[:, 1, None]
    X = np.vander((t - t.mean()) / 365, order + 1, increasing=True)
    Q = np.linalg.qr(X)[0]
    h = Z - (Z @ Q) @ Q.T
    y0 = Y - (Y @ Q) @ Q.T
    r = (h * y0).sum(axis=1)
    h2 = (h * h).sum(axis=1)
    corr = r / np.sqrt(h2 * (y0**2).sum(axis=1))
    coef = np.abs(r / h2)
    proj = AU_SECONDS * np.sin(i) * S[:, 0] / plx
    a = coef / (AU_SECONDS * np.sin(i))
    F = (coef / AU_SECONDS) ** 3 / (P / 365.25) ** 2
    velocity = 299792.458 * coef * 2 * np.pi / (P * 86400 * np.sqrt(1 - e**2))
    R = proj / coef
    results = dict(
        inclination_deg=np.degrees(i),
        photocenter_mas=S[:, 0],
        photocenter_au=S[:, 0] / plx,
        photocenter_scale_s=proj,
        corr=np.abs(corr),
        coefficient_s=coef,
        eb_axis_au=a,
        mass_function_solar=F,
        semiamplitude_kms=velocity,
        axis_ratio=R,
    )
    # M3^3/(M12+M3)^2 = F/sin(i)^3, units of solar mass.

    for m in [0.8, 1.2, 1.6, 2.0, 2.4]:
        z = F / np.sin(i) ** 3
        x = np.full(len(F), m)
        for _ in range(20):
            x = (z * (m + x) ** 2) ** (1 / 3)
        B = x / (m + x)
        for key, val in dict(
            m3_solar=x,
            light_same=B * (1 - R),
            light_reverse=B * (1 + R),
            mass_fraction=B,
        ).items():
            results[f"{key}_at_{m:g}"] = val
    return results


def summarize(scheme, s):
    out = []
    for k, v in s.items():
        out.append(
            dict(
                model=scheme,
                quantity=k,
                nominal=v[0],
                **{f"p{q:02}": np.percentile(v[1:], q) for q in [5, 16, 50, 84, 95]},
            )
        )
    return out


def sensitivity():
    t, y = samples(read(target))
    o = sky().loc[target]
    g = shape(t, o)
    Y = y[:, 3]
    r = regress(t, Y[:, None], g)
    w = r[2][:, 0]
    vals = orbit_samples(o, N + 1)
    rows = []
    # The same timing series under Gaussian draws of the astrometric parameters.
    A = evaluate(vals, t, np.broadcast_to(Y, (len(vals), len(Y))))
    rows += summarize("gaia", A)
    # Stress a coherent, block-dependent residual sign choice. The fixed signal and ephemeris remain.
    for duration in (28, 70, 140):
        b = ((t - 54950) // duration).astype(int)
        signs = rng.choice([-1.0, 1.0], size=(len(vals), b.max() + 1))
        signs[0] = 1
        draws = Y[None, :] + w[None, :] * (signs[:, b] - 1)
        V = evaluate(vals, t, draws)
        rows += summarize(f"gaia_sign{duration}", V)
    save("physical_scales", rows)
    print(
        pd.DataFrame(rows).query('model=="gaia_sign70"').round(5).to_string(index=False)
    )


def blocks():
    D = read(target)
    t, y = samples(D)
    o = sky().loc[target]
    g = shape(t, o)
    rows = []
    for width in [28, 70, 140, 280]:
        for idx, tag in [(0, "whole"), (3, "common"), (4, "difference")]:
            z = y[:, idx : idx + 1]
            # Delete groups of calendar weeks, keeping all other epochs.
            groups = (t - 54950) // width

            def proj(m):
                return regress(t[m], z[m], g[m])[0][0]

            a = proj(t > 0)
            b = np.array([proj(groups != i) for i in np.unique(groups)])
            rows.append(
                dict(
                    channel=tag,
                    block_d=width,
                    n=len(b),
                    estimate=a,
                    error=np.std(b) * np.sqrt(len(b) - 1),
                    min_omitting=b.min(),
                    max_omitting=b.max(),
                )
            )
    print(pd.DataFrame(rows).round(2))
    save("delete_blocks", rows)


def randomize():
    # Preserve the sign pattern in consecutive 105-day bins. Sign-flip entire null residual blocks.
    t, y = samples(read(target))
    g = shape(t, sky().loc[target])
    a, r, res, Z, h = regress(t, y, g)
    rows = []
    for day in [84, 105, 140, 210]:
        groups = ((t - 54950) // day).astype(int)
        k = groups.max() + 1
        signs = 1.0 - 2 * ((np.arange(2**k)[:, None] >> np.arange(k)) & 1)
        for idx, tag in [(0, "whole"), (3, "common"), (4, "difference")]:
            v = Z[:, idx]
            sums = np.bincount(groups, weights=h * v)
            hits = (np.abs(signs @ sums) >= abs(sums.sum()) - 1e-8).sum()
            rows.append(
                dict(
                    channel=tag,
                    block_d=day,
                    n_blocks=k,
                    total=len(signs),
                    as_extreme=hits,
                    fraction=hits / len(signs),
                )
            )
    save("sign_test", rows)
    print(pd.DataFrame(rows))


if __name__ == "__main__":
    blocks()
    randomize()
    sensitivity()
