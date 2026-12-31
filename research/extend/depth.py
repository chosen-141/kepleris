"""Descriptive recovery counts at known ephemerides. Each file is one segment."""
import numpy as np,pandas as pd
from glob import glob
def audit():
    data=pd.concat(pd.read_csv(p) for p in glob('../ephemerides/timings_*.csv'))
    a=pd.read_csv('../ephemerides/targets.csv')
    rows=[]
    for r in a.itertuples():
        for mode in ['pdc','sap','linear']:
            g=data[(data.kic==r.kic)&(data['mode']==mode)]
            vals=[]
            for mission in 'KT':
                b=g[g.file.str.startswith(mission)]
                d=b[b.ok&(b.err_depth>0)]
                z=d.depth/d.err_depth
                vals.extend([len(b),len(z),z.median(),sum(z>3),sum(z>5),sum(z>10)])
            rows.append([r.name,r.kic,mode,*vals])
    return pd.DataFrame(rows,columns=['name','kic','mode']+[m+c for m in 'KT' for c in ('total','used','median','gt3','gt5','gt10')])
if __name__=='__main__':
    d=audit();d.to_csv('depth.csv',index=False,float_format='%.7g')
    for mode,a in d.groupby('mode'):
        print(mode,'usable segments',a.Kused.sum(),a.Tused.sum())
        for k in (3,5,10):
            x=a['Kgt'+str(k)];y=a['Tgt'+str(k)]
            print(k,sum(x>0),sum(y>0),sum((x>0)&(y>0)),sum((x>=2)&(y>=2)),sum((x+y)>0))
        print(a[(a.Kgt5==0)|(a.Tgt5==0)][['name','Kgt5','Tgt5']].to_string(index=False))
