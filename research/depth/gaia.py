from validate import *
from urllib.parse import urlencode
import requests, zipfile, io, time
from concurrent.futures import ThreadPoolExecutor


def fetch(sid):
    path = C / (sid + "-gaiaDepth")
    if not path.exists():
        args = dict(
            ID="Gaia DR3 " + sid,
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_STANDARD",
            RELEASE="Gaia DR3",
            VALID_DATA="false",
        )
        try:
            r = requests.get(
                "https://gea.esac.esa.int/data-server/data?" + urlencode(args),
                timeout=25,
            )
            if r.ok and b"source_id" in r.content[:180]:
                path.write_bytes(r.content)
        except requests.RequestException:
            pass
    return path


def download():
    sids = []
    for n in pd.read_csv("targets.csv").name:
        file = C / (n + "_depthGaia.csv")
        if not file.exists():
            continue
        g = pd.read_csv(file, dtype={"source_id": str})
        r = catalog().loc[n]
        sep = np.hypot((g.ra - r.ra) * np.cos(np.radians(r.dec)), g.dec - r.dec) * 3600
        a = g.iloc[sep.argmin()]
        if sep.min() < 0.6 and a.phot_variable_flag == "VARIABLE":
            sids.append(a.source_id)
    print(len(sids), flush=True)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch, sids))


if __name__ == "__main__":
    download()


def batch():
    catalog_data = pd.read_csv("crowding.csv", dtype={"sourceID": str})
    ids = catalog_data[catalog_data.flag == "VARIABLE"].sourceID.to_list()
    for k in reversed(range(0, len(ids), 10)):
        sids = ids[k : k + 10]
        args = dict(
            ID=",".join("Gaia DR3 " + s for s in sids),
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_STANDARD",
            RELEASE="Gaia DR3",
            VALID_DATA="false",
        )
        try:
            r = requests.get(
                "https://gea.esac.esa.int/data-server/data?" + urlencode(args),
                timeout=30,
            )
            print(k, r.status_code, len(r.content), r.content[:80], flush=True)
            if r.ok and r.content.startswith(b"PK"):
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    for entry in z.namelist():
                        data = z.read(entry)
                        if b"source_id" not in data[:180]:
                            continue
                        sid = str(
                            pd.read_csv(
                                io.BytesIO(data), dtype={"source_id": str}
                            ).source_id.iloc[0]
                        )
                        if sid in sids:
                            (C / (sid + "-gaiaDepth")).write_bytes(data)
            elif r.ok and b"source_id" in r.content[:180]:
                table = pd.read_csv(
                    io.BytesIO(r.content), dtype={"source_id": str}, comment="#"
                )
                for sid, data in table.groupby("source_id"):
                    if sid in sids:
                        data.to_csv(C / (sid + "-gaiaDepth"), index=False)
        except Exception as e:
            print(str(e)[:80])
