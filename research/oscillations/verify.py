"""Offline consistency tests for the archived follow-up. No new observations."""
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from evaluate import assess, TARGETS

ROOT = Path(__file__).parent


class Validation(unittest.TestCase):
    def test_complex_convention_and_projection(self):
        # Synthetic code check only, not included in the archived output.
        t = np.arange(260, 348, .02043)
        a, b, _ = TARGETS[5395645]
        u, v = .01*np.exp(.8j), .013*np.exp(-.55j)
        g = 15*np.exp(.25j)
        flux = (u*np.exp(2j*np.pi*a*t) + v*np.exp(2j*np.pi*b*t)
                + g*u*v*np.exp(2j*np.pi*(a+b)*t)).real
        # Five identical streams exercise the same matrix fit.
        metrics, work = assess(t, np.tile(flux[:, None], (1,5)), (a,b,.6013))
        product, B, residual, *_ = work
        self.assertAlmostEqual(metrics["closure"], .25, places=8)
        pred = g*product
        np.testing.assert_allclose(B @ np.vstack([pred.real,-pred.imag]),residual,atol=1e-10)

    def test_accounting_and_summary(self):
        q = pd.read_csv(ROOT/"quarters.csv")
        c = pd.read_csv(ROOT/"controls.csv")
        p = pd.read_csv(ROOT/"pixels.csv")
        s = pd.read_csv(ROOT/"summary.csv")
        self.assertEqual(len(set(q.sha256)|set(c.sha256)),130)
        self.assertEqual(p.sha256.nunique(),5)
        self.assertTrue(c.same_channel.all())
        added = pd.concat([q[q.role!="pilot"], c[c.kepid!=5395645]])
        self.assertEqual(added.sha256.nunique(),122)
        self.assertEqual(added.n.sum(),397157)
        for k, group in q[q.role=="test"].groupby("kepid"):
            row = s[s.kepid==k].iloc[0]
            self.assertEqual(len(group),row.n_test)
            self.assertEqual((group.predict_gain>0).sum(),row.positive)
            self.assertAlmostEqual(group.predict_gain.median(),row.median_gain,places=6)
            self.assertAlmostEqual(abs(np.exp(1j*group.closure).mean()),row.closure_R,places=6)


if __name__ == "__main__":
    unittest.main()
