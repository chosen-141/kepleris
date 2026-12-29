"""Offline table checks, independent of the archive state."""
import pandas as pd,numpy as np
def test_results():
    d=pd.read_csv('differences.csv')
    g=pd.read_csv('location.csv')
    assert len(g)==12
    for z in g.itertuples():
        a=d.query('signal==@z.signal and kernel==@z.kernel')
        assert len(a)==z.n and np.isclose(a.sum_ppm.mean(),z.aperture)
        assert np.isclose(a.toward_ppm.mean(),z.contrast)
        assert np.isclose(z.res_neighbor,z.contrast-z.aperture)
    assert g.query('signal in ["b","c"] and kernel=="cubic"').tail_neighbor.max()<.01
    assert len(pd.read_csv('projection.csv'))==sum(pd.read_csv('sources.csv').use=='pixels')
    assert pd.read_csv('totals.csv').query('signal=="B"').iloc[:,-1].sum()==0
    t=pd.read_csv('timing.csv').query('added=="B" and assumed_each_earth==1 and monitored=="c"')
    assert .36<t.rms_min.iloc[0]<.38
    assert pd.read_csv('precision.csv').difference_solver_min.max()<.001
    print('K192 checks passed')
if __name__=='__main__':test_results()
