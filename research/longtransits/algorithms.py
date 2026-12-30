"""Exercise the native search on deterministic signals with known answers."""

import os
import tempfile

import numpy as np


def main():
    with tempfile.TemporaryDirectory() as tdir:
        os.environ["LT"] = tdir
        from morphology import trapezoid
        from scan import COLS, CUT, DT, GRID, lib

        L = lib()
        t = DT * np.arange(-50, 51, dtype=float)
        t = t[np.r_[np.arange(46), np.arange(49, len(t))]]
        for width in [8, 13, 20, 30, 44]:
            x = t / (width * DT)
            model = trapezoid(x, width)
            y = 211.5 - 3 * x + 1.4 * x * x - 270 * model
            s = -740.0 + 12 * x - 0.5 * x * x - 335 * model
            ans = np.zeros((1, 3))
            L.local(len(t), t, y, s, DT, width * DT, 1, np.zeros(1), ans)
            B = np.column_stack([x * 0 + 1, x, x * x, model])[abs(x) <= 1.8]
            info = 1 / np.linalg.norm(np.linalg.pinv(B)[-1])
            assert np.allclose(ans[0], [270.0, 335.0, info], atol=1.0e-6)
        # The test window must have no effect on a seeded period or its training score.
        ids = np.array([2000, 21500, 41000, 60500], dtype=np.int32)
        s = np.zeros_like(GRID)
        s[ids] = 300.0
        w = np.zeros_like(GRID)
        w[ids] = 0.025

        def calc(last):
            z = np.zeros_like(GRID)
            z[ids] = [5, 7, 9, last]
            r = np.zeros((10, len(COLS)))
            L.pairs(len(z), GRID, z, s, w, len(ids), ids, 1, DT, CUT, 10, r)
            p = 19500 * DT
            q = r[np.isclose(r[:, 2], p)][0]
            assert np.allclose(q[3:7], [3, 3, 21 / np.sqrt(3), 12 / np.sqrt(2)])
            assert q[10] == 1 and q[12] == last
            return q[:10]

        assert np.array_equal(calc(8.0), calc(-8.0))
    print("Integrated profiles, local least squares and held-out pair tests passed.")


if __name__ == "__main__":
    main()
