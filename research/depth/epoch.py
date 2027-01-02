"""Descriptive Gaia G-band eclipse recovery at fixed OGLE phase."""

from gaia import *


def run():
    ids = pd.read_csv("crowding.csv", dtype={"sourceID": str}).set_index("name")
    rows = []
    for r in pd.read_csv("targets.csv").itertuples(index=False):
        if r.name not in ids.index:
            continue
        sid = ids.loc[r.name].sourceID
        path = C / (sid + "-gaiaDepth")
        if not path.exists():
            continue
        a = pd.read_csv(path, comment="#")
        a = a[
            (a.source_id.astype(str) == sid)
            & (~a.variability_flag_g_reject)
            & (~a.rejected_by_photometry)
        ].dropna(subset=["g_transit_time", "g_transit_flux"])
        if len(a) < 10:
            continue
        t = a.g_transit_time.to_numpy() + 5197.5 - 0.0008
        m = info(r)
        p = ((t - m.E) / m.P) % 1
        f = a.g_transit_flux.to_numpy() / a.g_transit_flux.median()

        def corr(phase):
            x = gauss(phase, r.ph1, r.width) + gauss(phase, r.ph2, r.width2)
            return np.corrcoef(x, 1 - f)[0, 1]

        u = corr(p)
        v = [corr(p + i / 1000) for i in range(1000)]
        rows.append([r.name, sid, len(t), u, np.nanmean(np.array(v) >= u)])
    pd.DataFrame(rows, columns="name sourceID n correlation phaseTail".split()).to_csv(
        "epoch.csv", index=False, float_format="%.7g"
    )


if __name__ == "__main__":
    run()
