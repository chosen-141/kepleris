"""Do widths carry the quadrature signature expected from eccentricity? Exploratory test."""
import pandas as pd, numpy as np
def analysis(k):
    x=pd.read_csv(f'turn{k}.csv')
    t=pd.read_csv('turnfit.csv')
    r=t[(t.k==k)&(t.floor==.003)&t.U.notna()].copy()
    x=x[x.good & ~x.block.str.startswith('4V')].merge(r,on='name',suffixes=['','_fit'])
    omega=2*np.pi*(x.t-6400)/(365.25*x.U)
    x['esin']=np.pi/2*(x.ec*np.sin(omega)-x.es*np.cos(omega))
    x['ecos']=np.pi/2*(x.ec*np.cos(omega)+x.es*np.sin(omega))
    x['width']=(x.wq-x.wp)/(x.wq+x.wp)
    x['depth']=(x.loss2-x.loss1)/(x.loss1+x.loss2)
    out=[]
    for n,u in x.groupby('name'):
        row=dict(name=n,k=k,n=len(u),U=u.U.mean(),resolved=u.hi.max()<2*u.lo.min() and u.linear.mean()-u.chi.mean()>20 and u.chi.mean()<3*(len(u)-3))
        for key in ('esin','ecos'):
            for y in ('width','depth'):
                a=u[key].to_numpy();b=u[y].to_numpy()
                row[y+'_'+key]=np.corrcoef(a,b)[0,1]
                row[y+'_'+key+'_slope']=np.polyfit(a,b,1)[0]
        out.append(row)
    return pd.DataFrame(out)
def run():
    a=pd.concat([analysis(k) for k in (2,3)])
    a.to_csv('durations.csv',index=False,float_format='%.9g')
    rng=np.random.default_rng(41948)
    for k,d in a.groupby('k'):
        for sel in [d,d[d.resolved]]:
            for f in ['width_esin','width_ecos','depth_esin','depth_ecos']:
                r=sel[f].to_numpy()
                p=(1+sum(abs(rng.choice([-1.,1.],(32768,len(r)))@r)>=abs(r.sum())))/32769
                print(k,len(r),f,round(r.mean(),3),sum(r>0),round(p,5),round(sel[f+'_slope'].median(),3))
if __name__=='__main__':run()
