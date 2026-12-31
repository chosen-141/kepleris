"""Fit the two disjoint orbital phase windows independently, allowing survey zero points."""
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from orbits import basis
def run():
    rows=[];pair=[]
    data=pd.read_csv('halves.csv')
    for tag,P in [('194940',.4654535),('280041',.3709233)]:
        d=data[data.name.str.endswith(tag)&(data.era!='4V')].copy()
        d['year']=np.floor((d.day-50)/365.25)
        tab=d.pivot(index=['era','year'],columns='half',values='delay').dropna()
        for band,g in tab.groupby(level=0):
            u=g[0].values-g[0].mean();v=g[1].values-g[1].mean()
            pair.append([tag,band,len(u),np.corrcoef(u,v)[0,1],np.std((u+v)/2)*P*1440,np.std((u-v)/2)*P*1440])
        for half in [0,1]:
            b=d[d.half==half]
            for old in [True,False]:
                a=b if old else b[b.era!='2I']
                t=a.day.values;y=a.delay.values
                # Half-window templates have an arbitrary phase origin in each era.
                C=pd.get_dummies(a.era,drop_first=True,dtype=float).values
                test=np.array([11588.,12684.])
                for deg in [1,2]:
                    def solve(v):
                        X=basis(t,*v,deg)
                        G=np.column_stack([C,X])
                        z=np.linalg.lstsq(G,y,rcond=None)[0]
                        return y-G@z,z[-2:]
                    grid=1/np.linspace(1/25,1/2.2,500)
                    rms=np.array([np.std(solve([p,0,0])[0]) for p in grid])
                    p=grid[rms.argmin()]
                    for ecc in [False,True]:
                        if ecc:
                            choices=[least_squares(lambda v:solve(v)[0],[p,.2,w],bounds=([p*.75,0,-7],[p*1.25,.8,13])) for w in np.arange(0,6,.85)]
                            v=min(choices,key=lambda r:r.cost).x
                        else:v=[p,0,0]
                        resid,z=solve(v)
                        f=lambda t:basis(t,*v,deg)[:,-2:]@z
                        dv=np.diff((f(test+.05)-f(test-.05))*P*299792.458/.1)[0]
                        rows.append([tag,half,old,len(a),deg,ecc,p,v[0],v[1],np.linalg.norm(z)*P*86400,np.std(resid)*P*86400,dv])
    q=pd.DataFrame(rows,columns='tag half include_II n degree eccentric peak period e amplitude_s rms_s dv_kms'.split())
    q.to_csv('split_fit.csv',index=False,float_format='%.9g')
    r=pd.DataFrame(pair,columns='tag era n correlation common_min differential_min'.split())
    r.to_csv('split_pair.csv',index=False,float_format='%.9g')
    print(r.round(3).to_string(index=False))
    print(q.groupby(['tag','include_II','half'])[['period','dv_kms']].agg(['min','max']).round(3))
if __name__=='__main__':run()
