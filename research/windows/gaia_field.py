from assess import *
import requests, time
from concurrent.futures import ThreadPoolExecutor


def query(r):
    path = C / (r.name + "_windowGaia.csv")
    q = f"SELECT TOP 200 source_id,ra,dec,phot_g_mean_mag,bp_rp,phot_variable_flag,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.7f},{r.dec:.7f},0.008)) ORDER BY phot_g_mean_mag"
    if not path.exists():
        for attempt in range(2):
            try:
                x = requests.get(
                    "https://gea.esac.esa.int/tap-server/tap/sync",
                    params=dict(
                        REQUEST="doQuery",
                        LANG="ADQL",
                        FORMAT="csv",
                        QUERY=q.replace("200", str(200 - attempt), 1),
                    ),
                    timeout=32,
                )
                if x.ok and b"source_id" in x.content[:150]:
                    path.write_bytes(x.content)
                    break
            except requests.RequestException:
                pass
    if not path.exists():
        return []
    g = pd.read_csv(path, dtype={"source_id": str})
    g["sep"] = 3600 * np.hypot((g.ra - r.ra) * np.cos(np.radians(r.dec)), g.dec - r.dec)
    g = g.sort_values("sep")
    g["target"] = r.name
    return g


if __name__ == "__main__":
    s = read()
    x = (
        catalog()
        .loc[
            list(
                dict.fromkeys(
                    ["OGLE-LMC-ECL-08817", "OGLE-LMC-ECL-01166", "OGLE-LMC-ECL-05594"]
                    + s[s.clean & ~s.known].name.to_list()
                )
            )
        ]
        .reset_index()
    )
    with ThreadPoolExecutor(2) as pool:
        frames = [z for z in pool.map(query, x.itertuples(index=False)) if len(z)]
    if frames:
        a = pd.concat(frames)
        a[a.sep < 15].to_csv("gaia.csv", index=False, float_format="%.10g")
