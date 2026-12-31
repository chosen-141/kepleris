"""Explore shorter-baseline spectroscopic tests of the preferred timing aliases."""
import numpy as np
import pandas as pd
from astropy.time import Time
from velocity import solve,orbit

def run():
    dates=[f'{y}-{m:02}-15' for y in (2027,2028) for m in (1,2,3,10,11,12)]
    t=Time(dates).jd-2450000
    old=pd.concat([pd.read_csv('historical.csv'),pd.read_csv('smc_seasons.csv')])
    # Red and blue share nights. Keep pre-existing OGLE-II out of this fit.
    old=old[old.band.isin(['red','blue'])]
    table=pd.read_csv('cloud_shifts.csv').query('half==-1')
    models=pd.read_csv('cloud_models.csv').query("model=='cycle'")
    rows=[]
    for m in models.itertuples():
        if not m.name.endswith(('20642','05057','02828','03437','01775')):continue
        d=table[table.name==m.name]
        a=old[old.name==m.name].groupby('k')[['day','observed','err']].mean()
        for mode in (['OGLE','combined','separate']if len(a) else ['OGLE','separate']):
            x,y,s=[d[k].values for k in ('day','phase','err')]
            if mode!='OGLE':x,y,s=np.r_[a.day,x],np.r_[a.observed,y],np.r_[a.err,s]
            b=np.zeros((len(x),0))
            if mode=='separate':
                b=(x<5200)[:,None]
                if len(a):b=np.column_stack([b,x<1800])
            for deg in (1,2):
                for ecc in (False,True):
                    p,z,res=solve(x,y*m.P*86400,s*m.P*86400,b,m.T,deg,ecc)
                    v=(orbit(t+.05,p)-orbit(t-.05,p))@z*299792.458/8640
                    rows.append([m.name,mode,deg,ecc,p[0],p[1],np.median(abs(res)),*v])
    a=pd.DataFrame(rows,columns=['name','mode','degree','eccentric','period','e','mae']+dates)
    a.to_csv('short_velocity.csv',index=False,float_format='%.9g')
    out=[]
    for n,g in a.groupby('name'):
        for i in range(len(t)):
            for j in range(i+1,len(t)):
                if t[j]-t[i]>366:continue
                u=g[dates[j]]-g[dates[i]]
                out.append([n,dates[i],dates[j],t[j]-t[i],len(u),u.min(),u.median(),u.max(),max(0,u.min(),-u.max())])
    h=pd.DataFrame(out,columns='name first last days count low median high minimum_size'.split())
    h.to_csv('short_pairs.csv',index=False,float_format='%.8g')
    for span in (95,366):
        print(h[h.days<=span].sort_values('minimum_size',ascending=False).groupby('name').head(1).round(2).to_string(index=False))
if __name__=='__main__':run()
