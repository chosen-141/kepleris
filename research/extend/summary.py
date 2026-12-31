"""Recompute forecast summaries. OGLE number groups are an approximate blocking device."""
import numpy as np,pandas as pd
from glob import glob
def collect(prefix):
    return pd.concat([pd.read_csv(p) for p in sorted(glob(prefix+'_*.csv'))],ignore_index=True)
def run():
    b=collect('future')
    t=collect('trials')
    assert np.array_equal(t.name,b.name) and np.allclose(t.quad,b.quad,atol=1.e-6)
    a=b.assign(frozen=t.frozen,grid0=t.grid0,grid1=t.grid1)
    for i,m in enumerate(['linear','quad','frozen','tangent']):
        a.loc[t[['cv0','cv1','cv2','cv3']].fillna(1e9).values.argmin(1)==i,'choice']=a[m]
    grouped=a.assign(win=(a.quad<a.linear).astype(int)).groupby('block').agg(n=('name','size'),wins=('win','sum'),linear=('linear','median'),quad=('quad','median'))
    grouped.to_csv('blocks.csv',float_format='%.8g')
    print(len(grouped),sum(grouped.wins<grouped.n/2),len(b),b.test.sum())
    rows=[]
    rng=np.random.default_rng(17345)
    for label in ['quad','tangent','frozen','mix','choice','grid1','rms_quad','rms_tangent','rms_mix']:
        base='grid0' if label=='grid1' else ('rms_linear' if label.startswith('rms') else 'linear')
        x=a[base];y=a[label]
        d=a.assign(win=(x>y)).groupby('block').win.agg(['sum','size']).values
        r=d[rng.integers(len(d),size=(10000,len(d)))].sum(1)
        rows.append([base,label,len(x),x.median(),y.median(),sum(x>y),sum(x==y),*np.quantile(r[:,0]/r[:,1],[.025,.975])])
    q=pd.DataFrame(rows,columns='base model n base_med med wins ties low high'.split())
    print(q.round(5).to_string(index=False))
    q.to_csv('scorecard.csv',index=False,float_format='%.9g')
    c=pd.read_csv('blg3_curves.csv')
    c=c[c.ok];z=c.pivot(index='name',columns='era',values='rate')
    s=c.pivot(index='name',columns='era',values='se')
    flip=z['3I']*z['4I']<0
    d=pd.DataFrame({'r3':z['3I'],'r4':z['4I'],'rV':z['4V'],'z3':z['3I']/s['3I'],'z4':z['4I']/s['4I'],'zV':z['4V']/s['4V']}).dropna(subset=['r3','r4'])
    d.to_csv('changes.csv',float_format='%.9g')
    h=d[(abs(d.z3)>5)&(abs(d.z4)>5)]
    print(len(d),sum(d.r3*d.r4<0),len(h),sum(h.r3*h.r4<0))
if __name__=='__main__':run()
