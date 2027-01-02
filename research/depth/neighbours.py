"""Gaia DR3 cone search. Aggregate neighbours, excluding nominal counterpart."""

from screen import *
import requests, io, time


def run():
    rows = []
    for r in pd.read_csv("targets.csv").itertuples(index=False):
        ra, dec = round(r.ra, 7), round(r.dec, 7)
        q = f"SELECT TOP 400 source_id,ra,dec,phot_g_mean_mag,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.012)) ORDER BY phot_g_mean_mag"
        file = C / (r.name + "_depthGaia.csv")
        if not file.exists():
            time.sleep(0.35)
            try:
                x = requests.get(
                    "https://gea.esac.esa.int/tap-server/tap/sync",
                    params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
                    timeout=40,
                )
                if x.ok and b"source_id" in x.content[:150]:
                    file.write_bytes(x.content)
                else:
                    print(x.status_code, flush=True)
                    continue
            except requests.RequestException:
                continue
        g = pd.read_csv(file, dtype={"source_id": str})
        if not len(g):
            continue
        g["sep"] = np.hypot((g.ra - ra) * np.cos(np.radians(dec)), g.dec - dec) * 3600
        a = g.sort_values("sep").iloc[0]
        z = g[g.source_id != a.source_id]
        ratio = 10 ** (-0.4 * (z.phot_g_mean_mag - a.phot_g_mean_mag))
        rows.append(
            [
                r.name,
                a.source_id,
                a.sep,
                a.phot_g_mean_mag,
                a.phot_variable_flag,
                len(g),
                z.sep.min(),
                ratio[z.sep < 2].sum(),
                ratio[z.sep < 21].sum(),
                (z[z.sep < 21].phot_variable_flag == "VARIABLE").sum(),
            ]
        )
    pd.DataFrame(
        rows,
        columns="name sourceID sep G flag count nextArcsec ratio2 ratio21 flagged21".split(),
    ).to_csv("crowding.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    run()
