"""Incremental refits when downloads are in progress. Recalculate each changed mission subset."""

from fit import *
import concurrent.futures


def batch(job):
    r, s = job
    files = sorted(W.glob(f"{r.kic}_{s}*.npz"))
    key = W / f"{r.kic}_{s}.csv"
    stamp = W / f"{r.kic}_{s}.stamp"
    digest = hashlib.sha256(
        "".join(p.name + str(p.stat().st_mtime_ns) for p in files).encode()
        + Path("fit.py").read_bytes()
    ).hexdigest()
    if not key.is_file() or not stamp.exists() or stamp.read_text() != digest:
        rows = []
        data = [a for p in files if (a := extract(r, p)) is not None]
        if data:
            x, model, shape = template(r, data)
            for a in data:
                rows.extend(fit_segment(r, a, x, model, shape))
        table = pd.DataFrame(
            rows,
            columns="kic file mode events n epoch bkjd shift error depth err_depth scatter rms ok width edge limb".split(),
        )
        table.to_csv(key, index=False, float_format="%.11g")
        stamp.write_text(digest)
        print(r.name, s, len(rows), flush=True)
    return pd.read_csv(key)


if __name__ == "__main__":
    from types import SimpleNamespace

    sample = [
        SimpleNamespace(**z) for z in pd.read_csv("targets.csv").to_dict("records")
    ]
    with concurrent.futures.ProcessPoolExecutor(2) as ex:
        d = list(ex.map(batch, [(r, s) for r in sample for s in "KT"]))
    write_parts("timings", pd.concat([a for a in d if len(a)]))
