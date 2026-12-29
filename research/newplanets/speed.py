"""Compare original and optimized kernels on the complete first training grid."""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import fftsearch, process, split, step

root = Path(sys.argv[1])
k = 10982872
x = np.load(root / f"{k}.npz")["X"]
K = pd.read_csv(root / "koi.csv", low_memory=False)
t, q, y, a, s = split(process(x, K[K.kepid == k]))[0]
ix = np.rint((t - t.min()) / (2 * step)).astype(int)
v = np.bincount(ix, weights=y / s - np.mean(y / s))
w = np.bincount(ix)


def trial(lib):
    start = time.process_time()
    out = fftsearch(v, w, root / lib, 18, 1000)
    print(lib, out.shape, time.process_time() - start, flush=True)
    return out


np.testing.assert_array_equal(trial("fold.so"), trial("opt.so"))
