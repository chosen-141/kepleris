"""Replay the fixed list without repeating mutable directory searches."""

from screen import *
from reduce import tics


def replay():
    for r in pd.read_csv("files.csv").itertuples():
        if not r.file.endswith(".fits"):
            continue
        p = V / r.file
        if not p.exists():
            a = requests.get(r.url, timeout=90, allow_redirects=False)
            a.raise_for_status()
            if hashlib.sha256(a.content).hexdigest() != r.sha256:
                raise ValueError(r.url)
            p.write_bytes(a.content)
        assert digest(p) == r.sha256
    for r in pd.read_csv("sources.csv").itertuples():
        p = D / r.file if (D / r.file).exists() else V / r.file
        if not p.exists():
            a = requests.get(r.url, timeout=90)
            a.raise_for_status()
            if hashlib.sha256(a.content).hexdigest() != r.sha256:
                raise ValueError(r.url)
            p.write_bytes(a.content)
        assert digest(p) == r.sha256
        if r.file == "ps":
            x = pd.read_csv(p)
            ids = x.tic_id.fillna("").str.replace("TIC ", "")
            for k, tic in tics.items():
                z = x[ids == str(tic)]
                q = pd.read_csv("screen0.csv").query("kic==@k").iloc[0]
                assert np.min(np.hypot(z.ra - q.ra, z.dec - q.dec)) < 0.002


if __name__ == "__main__":
    replay()
