from census import *
import requests
from concurrent.futures import ThreadPoolExecutor


def check(k):
    a = catalog().loc["OGLE-LMC-ECL-08817"]
    host = "https://gea.esac.esa.int/tap-server/tap/sync"
    what = "source_id,ra,dec,phot_g_mean_mag,bp_rp,phot_variable_flag,ruwe"
    if k in [0, 1, 2]:
        radius = [0.002, 0.003, 0.012][k]
        q = f"SELECT TOP 100 {what} FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',77.4156667,-68.9081944,{radius})) ORDER BY phot_g_mean_mag"
    elif k == 3:
        q = f"SELECT {what} FROM gaiadr3.gaia_source WHERE ra BETWEEN 77.408 AND 77.423 AND dec BETWEEN -68.911 AND -68.905"
    else:
        host = (
            "https://simbad."
            + ["cfa.harvard.edu", "cds.unistra.fr"][k - 4]
            + "/simbad/sim-tap/sync"
        )
        q = "select top 20 main_id,ra,dec,otype,nbref from basic where 1=contains(point('ICRS',ra,dec),circle('ICRS',77.4156667,-68.9081944,0.003))"
    try:
        x = requests.get(
            host,
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=30,
        )
        print(k, x.status_code, x.text[:110], flush=True)
        if x.ok and "ra,dec" in x.text[:150]:
            (C / f"check8817_{k}").write_bytes(x.content)
    except Exception as e:
        print(str(e)[:55])


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as p:
        list(p.map(check, [0, 4, 1, 5, 2, 3]))
