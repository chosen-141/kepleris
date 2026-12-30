"""Re-run the prior two-sided grid on nearby and matched stars with no catalog KOIs or TCEs."""

from controltest import extract
from photometry import allow, deltas, D, C
import sys, pathlib
import pandas as pd, numpy as np

sys.path.insert(0, str(D.parent / "newplanets"))
from likelihood import Search, measure, step
from rank import calibrated


def main():
    machine = Search(C)
    controls = pd.read_csv(D / "controls.csv")
    files = pd.concat(
        [pd.read_csv(p) for p in sorted((D / "inputs").glob("control*.csv"))]
    )
    ids = [
        9146018,
        *sorted(
            set(controls[(controls.nkoi == 0) & (controls.ntce == 0)].kepid)
            & set(files.kic)
        ),
    ]
    scans = []
    folder = C / "blind"
    folder.mkdir(exist_ok=True)
    measured = {}
    for width in (12, 10, 5):
        for kid in ids:
            suffix = folder / f"{kid}_{width}.csv"
            if suffix.exists():
                scans.append(pd.read_csv(suffix))
                continue
            if kid not in measured:
                names = (
                    sorted(C.glob("*_llc.fits"))
                    if kid == 9146018
                    else [C / "nearby" / n for n in files[files.kic == kid].file]
                )
                parts = []
                for path in names:
                    _, _, _, t, _, y = extract(path)
                    keep = allow(t)
                    parts.append(
                        np.stack(
                            [
                                t[keep],
                                y[keep, 0],
                                np.full(keep.sum(), deltas(y[keep, 0])),
                            ]
                        )
                    )
                a = np.concatenate(parts, axis=1)
                assert np.all(np.diff(a[0]) > 0)
                measured[kid] = tuple(np.ascontiguousarray(r) for r in a)
            x = measured[kid]
            got = []
            for row in measure(machine, x, kid, width * step):
                _, h, sign, trials, p, e, score, *_ = row
                cal = calibrated(machine, x, p, e, h, sign)
                got.append(
                    dict(
                        kic=kid,
                        width=width,
                        sign=sign,
                        trials=trials,
                        period=p,
                        mid=e,
                        score=score,
                        events=cal[0],
                        support=cal[1],
                        oriented_depth=cal[2],
                        exact=cal[3],
                        phase_sd=cal[4],
                        normalized=cal[6],
                        robust=cal[7],
                        even=cal[10],
                        odd=cal[11],
                        worst_delete_one=cal[12],
                    )
                )
            part = pd.DataFrame(got)
            part.to_csv(suffix, index=False)
            scans.append(part)
        all_scans = pd.concat(scans, ignore_index=True)
        all_scans.to_csv(D / "blind.csv", index=False, float_format="%.11g")
        print("finished", width, all_scans.trials.sum() // 2, flush=True)


if __name__ == "__main__":
    main()
