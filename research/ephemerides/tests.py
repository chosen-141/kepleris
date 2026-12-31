"""Offline consistency tests and a simultaneous search calibration under the linear clock."""

from trends import *


def nulltest(segments, targets, rates):
    seed = np.random.default_rng(8914640)
    R = 20000
    stats = []
    draws = []
    for r in targets.itertuples():
        a = series(segments[(segments.kic == r.kic) & (segments["mode"] == "pdc")])
        score = rates[(rates.kic == r.kic) & (rates.variant == "pdc")]
        if not len(score):
            continue
        q = score.iloc[0]
        t = (a.bkjd.to_numpy() - 800) / 365.25
        y = a["shift"].to_numpy() * 60
        s = a.error.to_numpy() * 60
        q0 = solve(t, y, s, 1)
        q1 = solve(t, y, s, 2)
        effect = q1[0][2]
        assert np.isclose(effect * 2000 * r.period / 365.25, q.ms_yr)
        # Normalize to the nominal coefficient error, held fixed in all randomizations.
        scale = np.linalg.norm(q1[-1][2] * s)
        lev = (q0[-1] * np.array([np.ones(len(t)), t])).sum(axis=0)
        noise = (
            seed.choice([-1, 1], (R, len(t))) @ (q0[2] / (1 - lev) * q1[-1][2]) / scale
        )
        draws.append(abs(noise))
        stats.append([r.name, abs(effect / scale)])
    maxima = np.max(draws, axis=0)
    rows = []
    for (name, score), d in zip(stats, draws):
        rows.append([name, score, R, sum(d >= score), sum(maxima >= score)])
    return pd.DataFrame(rows, columns="name score draws local_ge max_ge".split())


def run():
    i = read_parts("inventory")
    d = read_parts("timings")
    f = i[i.tag.str.match("^[KT][0-9]")].copy()
    assert (
        not f.duplicated(["kic", "tag"]).any()
        and len(f) == 610
        and f.n.sum() == 4974750
        and f.retained.sum() == 921212
    )
    assert f.sha256.str.len().eq(64).all()
    assert len(i.query('tag=="HTTPError"')) == 155
    a = d[d["mode"] == "pdc"]
    assert len(a) == 609 and a.events.sum() == 10681 and a.n.sum() == 297219
    assert not d.duplicated(["kic", "file", "mode"]).any()
    rates = pd.read_csv("rates.csv")
    r = rates.query("variant=='pdc'")
    assert len(r) == 18 and r.events.sum() == 8242
    tests = nulltest(d, pd.read_csv("targets.csv"), rates)
    tests.to_csv("simultaneous.csv", index=False, float_format="%.9g")
    for name in ["HAT-P-7 b", "TrES-2 b"]:
        z = pd.read_csv("predictions.csv").query("name==@name and variant=='pdc'")
        w = z.error**-2
        c = (
            pd.read_csv("comparisons.csv")
            .query("name==@name and variant=='pdc'")
            .iloc[0]
        )
        assert np.isclose(np.average(z.offset**2, weights=w), c.wrms_linear**2)
        assert np.isclose(np.average(z.remaining**2, weights=w), c.wrms_fixed**2)
    print(tests.sort_values("score", ascending=False).head(6).to_string(index=False))
    j = pd.read_csv("recovery.csv")
    assert j.query("mission_step==0").nearer.sum() == 4096
    assert j.clipped.sum() == 0
    v = pd.read_csv("holdback.csv")
    assert v.query("shape=='early' and mode=='pdc'").events.sum() == 25
    offset = pd.read_csv("offset.csv")
    assert len(offset) == 8 and np.allclose(
        offset.query("curvature==1")["step_s"].to_numpy(),
        [65.883827, 64.623451, 66.156859, 65.557777],
        atol=0.001,
    )
    print("All validations passed")


if __name__ == "__main__":
    run()
