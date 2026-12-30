"""Local false-positive stress test. Repeat the winning-width search after random quarter reversals."""

from follow_peaks import *
from time import monotonic


def main():
    files = pd.concat(
        [pd.read_csv(p) for p in sorted((D / "inputs").glob("control*.csv"))]
    )
    kid = 9145984
    t, y, s, a, q = raw(kid, files)
    train = allow(t)
    machine = Search(C)
    rng = np.random.default_rng(591476)
    restored = "restored" in sys.argv
    cases = [("original", np.ones(18)), ("restored", np.ones(18))]
    cases.extend([(f"flip{i:03d}", rng.choice([-1, 1], size=18)) for i in range(64)])
    if restored:
        cases = cases[2:34]
    rows = []
    start = monotonic()
    for i, (tag, flip) in enumerate(cases):
        use = np.ones(len(t), bool) if restored or tag == "restored" else train
        X = tuple(np.ascontiguousarray(e[use]) for e in (t, y * flip[q.astype(int)], s))
        for r in measure(machine, X, kid, 10 * step):
            _, h, sign, trials, p, e, score, *_ = r
            z = calibrated(machine, X, p, e, h, sign)
            rows.append(
                dict(
                    tag=tag,
                    q_signs="".join("+" if k > 0 else "-" for k in flip[1:]),
                    sign=sign,
                    grid_cells=trials,
                    period=p,
                    mid=e,
                    score=score,
                    n=z[0],
                    support=z[1],
                    depth=z[2],
                    exact=z[3],
                    normalized=z[6],
                    worst_delete_one=z[12],
                )
            )
        frame = pd.DataFrame(rows)
        frame.to_csv(
            D / ("null_restored5984.csv" if restored else "null5984.csv"),
            index=False,
            float_format="%.10g",
        )
        print("Done", tag, "elapsed", round(monotonic() - start, 1), flush=True)
    baseline = pd.read_csv(D / "null5984.csv")
    a = baseline[
        (baseline.tag == ("restored" if restored else "original"))
        & (baseline.sign == 1)
    ].iloc[0]
    b = frame[frame.tag.str.startswith("flip")]
    print(frame.head(4).round(3).to_string(index=False))
    for key in ["score", "normalized", "worst_delete_one"]:
        print(
            key,
            [(b[b.sign == k][key] >= a[key]).sum() for k in (1, -1)],
            (b.groupby("tag")[key].max() >= a[key]).sum(),
        )


if __name__ == "__main__":
    main()
