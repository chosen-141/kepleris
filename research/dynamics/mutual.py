"""Sensitivity of opposite-phase flux timing signals at the predicted beat."""

from types import SimpleNamespace

import numpy as np
import pandas as pd

from individual import groups
from phase_search import fit, flux, stack
from pulsator import whiten


def derivative(data, u, amp, label, win=0.60, degree=1, compact=False, uniform=False):
    r = groups(data, u, degree=degree, win=win)
    if uniform:
        med = np.median([j["sig"] for j in r])
        for j in r:
            j["sig"] = med
    d = stack(r)
    m = fit(d, u, amp, compact)
    vel = flux(d, m.x, 0.5) - flux(d, m.x, -0.5)
    eta = np.bincount(d.ids, weights=vel * m.fun)
    info = np.bincount(d.ids, weights=vel**2)
    q = np.linalg.qr(m.jac[:, : 4 if compact else 5])[0]
    Q = np.column_stack([np.bincount(d.ids, weights=vel * x) for x in q.T])
    t = u.t0 + d.n * u.p
    return SimpleNamespace(
        koi=u.KOI,
        p=u.p,
        n=d.n,
        t=t,
        info=info,
        z=eta,
        quarter=d.q,
        A=Q,
        Q=q,
        r=m.fun,
        vel=vel,
        ids=d.ids,
        fit=m.x,
        label=label,
    )


def compress(a, period, extra="", drop=-1):
    t = a.t - 850.0
    idx = a.quarter != drop
    C = np.column_stack(
        (np.sin(2 * np.pi * t / period), np.cos(2 * np.pi * t / period))
    )
    if extra == "annual":
        C = np.column_stack(
            (C, np.sin(2 * np.pi * t / 372.53), np.cos(2 * np.pi * t / 372.53))
        )
    if extra == "quadratic":
        C = np.column_stack((C, (t / 720) ** 2))
    if extra == "season":
        C = np.column_stack((C, *[(a.quarter % 4 == i) * 1.0 for i in range(3)]))
    # Remove a given quarter by appending an independent nuisance center for each deleted event.
    if drop >= 0:
        C = np.column_stack((C, np.eye(len(t))[:, ~idx]))
    G = a.A.T @ C
    M = (C.T * a.info) @ C - G.T @ G
    if C.shape[1] > 2:
        L = np.vstack((np.eye(2), -np.linalg.pinv(M[2:, 2:], rcond=1.0e-8) @ M[2:, :2]))
        M = L.T @ M @ L
        C = C @ L
        G = G @ L
    eig, V = np.linalg.eigh(M)
    if min(eig) < 1.0e-10:
        raise ValueError("singular")
    R = (V * eig**-0.5) @ V.T
    # Compute projected inner products for each event to support clustered sign flips.
    response = (a.z[:, None] * C) - np.column_stack(
        [np.bincount(a.ids, weights=a.r * x) for x in a.Q.T]
    ) @ G
    event = response @ R
    beta = R @ event.sum(axis=0)
    return event, beta


def project_pair(pair, period, extra="", drop=-1):
    c = []
    est = []
    blocks = []
    for a in pair:
        e, v = compress(a, period, extra, drop)
        c.append(e)
        est.append(v)
        M = np.zeros((18, 2))
        np.add.at(M, a.quarter.astype(int), e)
        blocks.append(M)
    D = (blocks[0] - blocks[1]) / np.sqrt(2)
    z = D.sum(axis=0)
    angle = est[0] @ est[1] / np.linalg.norm(est[0]) / np.linalg.norm(est[1])
    stat = {
        "outer_or_first_amp": np.linalg.norm(est[0]),
        "second_amp": np.linalg.norm(est[1]),
        "cosine": angle,
        "first_score": np.linalg.norm(c[0].sum(axis=0)),
        "second_score": np.linalg.norm(c[1].sum(axis=0)),
        "joint_power": z @ z,
    }
    return D, stat, np.vstack((c[0], -c[1])) / np.sqrt(2)


def null(D, n=30000, seed=384):
    z = D.sum(axis=0)
    rng = np.random.default_rng(seed)
    b = rng.integers(0, 2, (n, len(D)), dtype=np.int8) * 2 - 1
    val = np.sum((b @ D) ** 2, axis=1)
    return (1 + sum(val >= z @ z - 1.0e-8)) / (1 + n)


def full(pair, period, kic):
    # Exact sign space for represented quarters, quotienting global sign symmetry.
    q = np.unique(np.concatenate([a.quarter for a in pair])).astype(int)
    n = 1 << (len(q) - 1)
    sign = np.ones((n, 18))
    sign[:, q[1:]] = 1.0 - 2.0 * (
        (np.arange(n)[:, None] >> np.arange(len(q) - 1)[None, :]) & 1
    )
    delta = max(a.p for a in pair)
    ts = np.concatenate([a.t for a in pair])
    freqs = np.arange(1.5 / np.ptp(ts), 0.5 / delta, 1 / (np.ptp(ts) * 8))
    grid = np.r_[period, 1 / freqs]
    bank = []
    for p in grid:
        D, _v, _ = project_pair(pair, p)
        bank.append(D)
    S = np.stack(bank, axis=1)
    observed = np.sum(S.sum(axis=0) ** 2, axis=1)
    peak = observed.argmax()
    mx = []
    for start in range(0, n, 1024):
        b = sign[start : start + 1024] @ S.reshape(18, -1)
        mx.append(np.max(np.sum(b.reshape(-1, len(grid), 2) ** 2, axis=2), axis=1))
    mx = np.concatenate(mx)
    vals = np.sum((sign @ bank[0]) ** 2, axis=1)
    row = {
        "kic": kic,
        "n": len(grid),
        "replicates": n,
        "period": period,
        "at_beat": observed[0],
        "local_hits": sum(vals >= observed[0] - 1.0e-7),
        "p_beat": np.mean(vals >= observed[0] - 1.0e-7),
        "p_beat_over_grid": np.mean(mx >= observed[0] - 1.0e-7),
        "peak_period": grid[peak],
        "peak": observed[peak],
        "p_peak_over_grid": np.mean(mx >= observed[peak] - 1.0e-7),
    }
    print(row, flush=True)
    pd.DataFrame({"days": grid, "power": observed}).to_csv(
        f"pair_{kic}.csv", index=False, float_format="%.8g"
    )
    return row


def work():
    out = []
    scans = []
    events = []
    for kic in [11013201, 11069176]:
        main = whiten(kic)
        u, v = main[-1]
        f = abs(5 / u.p - 3 / v.p) if kic == 11013201 else abs(4 / v.p - 3 / u.p)
        p = 1 / f
        methods = [
            ("primary", {}, {}),
            ("SAP", {"source": "SAP_FLUX"}, {}),
            ("quadratic", {}, {"degree": 2, "win": 0.9}),
            ("short", {"days": 11}, {}),
            ("uniform", {}, {"uniform": True}),
        ]
        if kic == 11013201:
            methods += [
                ("compact_inner", {}, {"compact": True}),
                ("alternate", {"method": "alias", "days": 11, "drift": 12}, {}),
                ("many", {"days": 18, "n": 24, "drift": 12}, {}),
                ("few", {"n": 3, "drift": 3}, {}),
                ("long", {"days": 40}, {}),
            ]
        for name, kw, opt in methods:
            data = whiten(kic, **kw) if kw else main
            amps = [370, 38] if kic == 11013201 else [190, 190]
            pair = [
                derivative(
                    data,
                    u,
                    amps[0],
                    name,
                    **{k: v for k, v in opt.items() if k != "compact"},
                ),
                derivative(data, v, amps[1], name, **opt),
            ]
            if name == "primary":
                scans.append(full(pair, p, kic))
                for a in pair:
                    events.append(
                        pd.DataFrame(
                            {
                                "koi": a.koi,
                                "quarter": a.quarter,
                                "epoch": a.n,
                                "bkjd": a.t,
                                "info": a.info,
                                "gradient": a.z,
                            }
                        )
                    )
            extras = (
                ["", "annual", "quadratic", "season", "year"]
                if name == "primary"
                else [""]
            )
            for extra in extras:
                pp = 372.53 if extra == "year" else p
                D, stats, e = project_pair(pair, pp, extra)
                stats.update(
                    kic=kic,
                    extraction=name,
                    nuisance=extra or "base",
                    period=pp,
                    p_quarter=null(D),
                    p_event=null(e),
                )
                if name == "primary" and not extra:
                    leave = []
                    for q in np.unique(np.r_[pair[0].quarter, pair[1].quarter]):
                        _qD, qs, _ = project_pair(pair, p, drop=q)
                        leave.append(dict(drop=q, **qs))
                    pd.DataFrame(leave).to_csv(
                        f"delete_{kic}.csv", index=False, float_format="%.7g"
                    )
                out.append(stats)
                print(
                    kic,
                    name,
                    extra,
                    round(stats["cosine"], 3),
                    round(stats["joint_power"], 2),
                    round(stats["p_quarter"], 4),
                    flush=True,
                )
    pd.DataFrame(out).to_csv("mutual.csv", index=False, float_format="%.8g")
    pd.DataFrame(scans).to_csv("mutual_null.csv", index=False, float_format="%.9g")
    pd.concat(events).to_csv("gradients.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    work()
