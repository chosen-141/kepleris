"""Run offline with python research/kepler92/checks.py."""
import unittest
import numpy as np
import pandas as pd
from data import ROOT, centered
from fixed import Window, fixed, shifted
from sensitivity import trapezoid
from velocities import fit


class Check(unittest.TestCase):
    def test_line_and_missing_shoulders(self):
        t = np.arange(.001,50.,.0201)
        inside = abs(centered(t,10.,4.))<.2
        y = (t[:,None]*[1.,-20.]+[300.,-40.])-inside[:,None]*[123.,45.]
        g = Window(1,t,y,.0201)
        trial = (10.,4.,9.6,123.)
        a = fixed([g],trial)
        np.testing.assert_allclose(a.depth,123.,atol=1e-6)
        np.testing.assert_allclose(a.sap,45.,atol=1e-6)
        values,n = shifted([g],trial,np.array([0.,1.]))
        np.testing.assert_allclose(values,[123.,0.],atol=1e-6)
        np.testing.assert_array_equal(n,[5,5])
        self.assertTrue(np.isnan(g.estimate(.01,.4)[0]).all())

    def test_exposure(self):
        x = trapezoid(np.array([-1.,-.45,0.,.45,1.]),0.,1.,.01)
        np.testing.assert_allclose(x,[0.,.5,1.,.5,0.],atol=1e-10)

    def test_velocity(self):
        t = np.arange(28.)
        X = np.column_stack([np.ones_like(t),-np.sin(2*np.pi*t/6.3)])
        v = X@np.array([-.28,3.44])
        beta,se,chi,_ = fit(X,v,np.ones_like(v))
        np.testing.assert_allclose(beta,[-.28,3.44])
        self.assertLess(chi,1e-15)
        self.assertTrue((se>0).all())

    def test_tables(self):
        events = pd.read_csv(ROOT/'events.csv')
        fixed_table = pd.read_csv(ROOT/'fixed.csv')
        for item in fixed_table.itertuples():
            y = events[(events.group==item.group)&(events.signal==item.signal)].depth.dropna()
            self.assertEqual(item.usable,len(y))
            if len(y)>0:
                self.assertAlmostEqual(item.depth,y.mean(),places=5)
            if len(y)>1:
                self.assertAlmostEqual(item.sem,y.sem(),places=5)
        inj = pd.read_csv(ROOT/'injection.csv')
        self.assertTrue((inj.trials==1024).all())
        self.assertGreater(inj.recovered.iloc[1],inj.recovered.iloc[0])
        self.assertAlmostEqual(inj.mean_response_ppm.iloc[1],.9*inj.injected_ppm.iloc[1],delta=.1)


if __name__=='__main__':
    unittest.main()
