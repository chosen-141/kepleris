"""Offline scientific consistency tests. Run in this directory."""
import numpy as np,pandas as pd,json
from pathlib import Path
def test_echoes():
    a=pd.read_csv('pairs.csv')
    assert len(a)==json.loads(Path('stats.json').read_text())['pairs']
    q=a.query('0<se1<0.5 and 0<se2<0.5 and apart<0.8 and to11>1.5 and to22>1.5')
    assert len(q)==29 and len(q.drop_duplicates(['k1','k2']))==21
    g=pd.read_csv('matches.csv')
    assert g.sep.max()<.26 and g.second.min()>1.3
    assert sum(g.fractional>.002)==3
    x=pd.read_csv('gaia.csv').query('sample=="clean"')
    assert len(x)==7 and x.top1.all()
    y=pd.read_csv('duty.csv').query('sample=="main" and factor==1')
    assert np.isclose(y.duty.prod(),pd.read_csv('joint.csv').query('sample=="main" and factor==1').conditional_tail.iloc[0])
    assert np.allclose(y.duty.to_numpy(),(x.H+x.H2)/x.K_days,atol=.00003)
    assert (x.n.sum()==len(pd.read_csv('visits.csv')))
    assert pd.read_csv('photometry.csv').file.nunique()==sum(pd.read_csv('sources.csv').kind=='Kepler')
    assert pd.read_csv('ztf.csv').n.sum()==273
    assert np.isclose(pd.read_csv('eccentric.csv').iloc[2].e,.49912281)
    print('Echo checks passed')
if __name__=='__main__':test_echoes()
