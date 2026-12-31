"""Localize each timed eclipse separately in the bright Galactic fields."""
from locate import analyze
from stars import cat
from timing import delta
import numpy as np,pandas as pd
from stars import V
def run():
    b=pd.read_csv('bgap.csv')
    a=pd.read_csv('gdtime.csv')
    rows=[]
    for name in ['BLG-ECL-116892','GD-ECL-004850','GD-ECL-005577','GD-ECL-003539','GD-ECL-002245','GD-ECL-004520','GD-ECL-422391','GD-ECL-397163','GD-ECL-000928']:
        bl=name.startswith('B');r=cat(name.split('-')[0].lower()).loc['OGLE-'+name]
        out=[]
        for p in sorted(V.glob(name[0]+name[-6:]+'-s*.npz')):
            j=int(p.stem.split('-s')[1])
            d=np.load(p);t=d['t'];M=d['M'].astype(float)
            phase=((t-r.E)/r.P)%1
            key='early' if t.mean()<9450 else 'mid' if t.mean()<10457 else 'late'
            g=b[(b.sector==j)&(b.ap==0)]if bl else a[(a.name=='OGLE-'+name)&(a.ap==0)&(a['shape']==2)&(a.key==key)&a.good]
            if not len(g):continue
            z=g.iloc[0]
            X=np.exp(-.5*(delta(phase[:,None],[z.p,z.q])/[z.u,z.v])**2)
            X-=X.mean(0)
            C=np.linalg.inv(X.T@X)
            out.append((j,d['x'],d['y'],C@(X.T@M),1/(np.diag(C)*d['s'][0]**2)))
        if len(out)>=3 and min(x[0]for x in out)<=39 and max(x[0]for x in out)>39:
            rows.extend(analyze(name,out))
    pd.DataFrame(rows,columns=pd.read_csv('positions.csv').columns).to_csv('spatial.csv',index=False,float_format='%.6g')
if __name__=='__main__':run()
