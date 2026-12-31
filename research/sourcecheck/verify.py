"""Recompute key results from the compact observation and prediction tables."""
import numpy as np
import pandas as pd
def run():
    data=pd.read_csv('gaia_prediction.csv')
    coeff=pd.read_csv('ogle_shape.csv')
    amplitude=np.linalg.norm(coeff[['I3','I4']].mean(axis=1).values[[17,21]])
    color=pd.read_csv('color.csv').query("model=='fixed' and component=='weak'").iloc[0]
    print('Blue, red, difference and central bounds, percentage points',100*amplitude*color[['blue','red','difference','low','high']].to_numpy(float))
    assert len(data)==148
    for band,u in data.groupby('band'):
        v=pd.read_csv('gaia_fit.csv').query('band==@band').set_index('model')
        t,y,p,s,w=u[['time','loss','orbital','strong','weak']].values.T
        for k,x in [('primary',p),('single_scale',p+s+w)]:
            folds=np.floor(t/4)
            X=np.column_stack((np.ones(len(t)),x))
            errors=[]
            for f in np.unique(folds):
                sel=folds!=f
                errors.extend(y[~sel]-X[~sel]@np.linalg.lstsq(X[sel],y[sel],rcond=None)[0])
            assert np.isclose(np.mean(np.square(errors))**.5,v.loc[k,'cv_rms'],atol=1.e-8)
    q=pd.read_csv('disjoint.csv')
    assert q.removed.eq(70).all() and q.n3.eq(1922).all() and q.n4.eq(311).all()
    a=pd.read_csv('controls.csv')
    assert len(a)==12 and a.flips.sum()==600000 and a.draws.sum()==300000
    b=pd.read_csv('reversal_detail.csv')
    assert len(b)==272
    c=b.query("tag=='5881' and band=='g'").nlargest(2,'loss')
    dt=np.ptp(c.time)
    assert abs(dt-618.476198)<.00001
    print('Deep Gaia transit spacing',dt)
    assert len(pd.read_csv('transfer.csv'))==29
    assert len(pd.read_csv('alias.csv'))==12
    print('All compact table checks passed.')
if __name__=='__main__':run()
