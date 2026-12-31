"""Secondary diagnostic only. Localize both dips for the reserved set."""
from locate import analyze
from timing import delta
from stars import V
import numpy as np
import pandas as pd

def run():
    timing=pd.read_csv('reserved_time.csv').query('ap==0 and good')
    timing=timing[timing['shape']==2]
    rows=[]
    for r in pd.read_csv('gdsplit.csv').iloc[16:].itertuples():
        items=[]
        for f in sorted(V.glob('G'+r.name[-6:]+'-s*.npz')):
            j=int(f.stem.split('-s')[1])
            with np.load(f) as d:
                t=d['t']
                key='early' if t.mean()<9450 else 'mid' if t.mean()<10457 else 'late'
                z=timing[(timing.name==r.name)&(timing.key==key)]
                if z.empty:continue
                fit=z.iloc[0]
                p=((t-r.E)/r.P)%1
                X=np.exp(-.5*(delta(p[:,None],[fit.p,fit.q])/[fit.u,fit.v])**2)
                X-=X.mean(axis=0)
                C=np.linalg.inv(X.T@X)
                items.append((j,d['x'],d['y'],C@(X.T@d['M'].astype(float)),1/(np.diag(C)*d['s'][0]**2)))
        if len(items)>=3 and min(x[0]for x in items)<=39 and max(x[0]for x in items)>39:
            rows.extend(analyze(r.name,items))
    q=pd.DataFrame(rows,columns=pd.read_csv('positions.csv').columns)
    q['offset']=np.hypot(q.east,q.north)
    q.to_csv('reserved_positions.csv',index=False,float_format='%.7g')
    print(q.groupby('name').offset.max().sort_values())
if __name__=='__main__':run()
