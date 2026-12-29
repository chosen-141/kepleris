"""Search 128 quarter-randomized controls over the full 31–45 day grid at one chosen duration."""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from likelihood import HERE, K, Search, prepare, step


def run(root):
    cat = pd.read_csv(root / "koi.csv", low_memory=False)
    t, y, s = prepare(root, K, cat[cat.kepid == K])
    X = np.load(root / f"{K}.npz")["X"]
    q = X[3, np.searchsorted(X[0], t)].astype(int)
    machine = Search(root)
    periods = np.linspace(31, 45, 7001)
    dx = step / 2
    h = 12 * step
    epoch = np.arange(120.0, 1605.0, dx)
    grid = np.zeros((len(periods), 7))
    rng = np.random.default_rng(78521)
    patterns = np.zeros(129, dtype=int)
    patterns[1:] = rng.choice(np.arange(1, 2**18), size=128, replace=False)
    rows = []
    for i, bits in enumerate(patterns):
        path = root / f"sign{bits}.npz"
        now = time.process_time()
        if path.exists():
            row = np.load(path)["row"]
        else:
            signs = 1.0 - 2.0 * ((bits >> q) & 1)
            a, b = machine.matched((t, signs * y, s), epoch, h)
            machine.surface(
                len(a), a, b, (b > 0).astype(float), dx, len(periods), periods, grid
            )
            j = np.argmax(grid[:, 1])
            k = np.argmin(grid[:, 4])
            row = [
                bits,
                int(grid[:, 0].sum()),
                periods[j],
                120.0 + dx * grid[j, 2],
                grid[j, 1],
                periods[k],
                120.0 + dx * grid[k, 5],
                -grid[k, 4],
            ]
            np.savez(path, row=row)
        rows.append(row)
        print(
            i,
            round(time.process_time() - now, 2),
            round(row[4], 3),
            round(row[7], 3),
            flush=True,
        )
    A = pd.DataFrame(
        rows,
        columns=["pattern", "n", "p_dip", "e_dip", "dip", "p_rise", "e_rise", "rise"],
    )
    A[["pattern", "n"]] = A[["pattern", "n"]].astype(np.int64)
    assert A.n.nunique() == 1 and abs(A.dip[0] - 7.46953166) < 1e-6
    for score in ["dip", "rise"]:
        print(
            score,
            (A[score].iloc[1:] >= A.dip[0]).sum(),
            A[score].iloc[1:].quantile([0.1, 0.5, 0.9, 0.95, 0.99]),
        )
    A.to_csv(HERE / "wild192.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
