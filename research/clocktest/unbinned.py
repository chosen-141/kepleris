"""Fit OGLE magnitudes directly, with separate baselines and shapes by survey."""
import numpy as np,pandas as pd
from common import series
from velocity import orbit
from scipy.optimize import least_squares
from astropy.time import Time

def run(r):
    from types import SimpleNamespace
    r=SimpleNamespace(**r)
    t,y,s=[np.r_[a,b]for a,b in zip(series(r.name,'3I'),series(r.name,'4I'))]
    good=(abs(y-np.median(y))<1)&(s<.12)
    t,y,s=t[good],y[good],s[good]
    x=(t-6500)/3652.5
    phase=((t-r.E)/r.P)%1
    year=np.floor((t-100)/365.25).astype(int)
    wt=1/np.hypot(s,.008)
    epochs=Time(['2027-01-15','2027-10-15' if r.name.endswith('03437') else '2030-01-15']).jd-2450000
    rows=[]
    for fold in ['full','future','0','1','2','3']:
        tr=np.ones(len(t),bool) if fold=='full' else (t<9000 if fold=='future' else year%4!=int(fold))
        for kind in ['steady','quadratic','spot','opposite','circle','eccentric']:
            def delay(u,z):
                return orbit(u,(z[3],z[4],z[5]))@z[1:3]
            def calc(z,score=False):
                shift=z[0]*x
                if kind=='quadratic':shift+=z[1]*x*x
                if kind in ['circle','eccentric','opposite']:
                    shift+=delay(t,z)*(np.cos(2*np.pi*phase) if kind=='opposite' else 1.)
                p=2*np.pi*(phase-shift)
                h=p[:,None]*np.arange(1,9)
                B=np.column_stack([np.ones(len(t)),np.sin(h),np.cos(h)])
                if kind=='spot':
                    # Allow the first two orbital harmonics to vary at the slow frequency.
                    v=2*np.pi*(t-6500)/z[1]
                    A=B[:,[1,2,9,10]]
                    B=np.column_stack([B,A*np.sin(v[:,None]),A*np.cos(v[:,None])])
                res=np.empty(len(t))
                for j in (t<5200,t>=5200):
                    k=j&tr
                    D=B[k];w=wt[k]
                    a=D.T*w**2
                    c=np.linalg.solve(a@D+.0001*np.eye(D.shape[1]),a@y[k])
                    res[j]=y[j]-B[j]@c
                return res if score else (res*wt)[tr]
            q=[r.slope,r.cos,r.sin,r.T,0.,0.]
            l=[-.12,-.15,-.15,.93*r.T,0.,-10]
            u=[.12,.15,.15,1.07*r.T,.75,10]
            if kind=='steady':q,l,u=[0.],l[:1],u[:1]
            if kind=='quadratic':q,l,u=[0.,0.],l[:2],u[:2]
            if kind=='spot':q,l,u=[r.slope,r.T],[l[0],l[3]],[u[0],u[3]]
            if kind in ['circle','opposite']:
                q,l,u=q[:4],l[:4],u[:4]
                if kind=='opposite':q[1:3]=[0.,0.]
            def zed(z):return np.r_[z,0.,0.] if len(z)==4 else z
            def fit(q):return least_squares(lambda z:calc(zed(z)),q,bounds=(l,u),loss='soft_l1',f_scale=2.,x_scale='jac',max_nfev=40)
            if kind=='eccentric':
                trials=[]
                for phi in (0.,2.,4.):
                    a,b=q[1:3]
                    trials.append(fit([q[0],a*np.cos(phi)-b*np.sin(phi),a*np.sin(phi)+b*np.cos(phi),r.T,.2,phi]))
                best=min(trials,key=lambda v:v.cost)
            else:best=fit(q)
            z=zed(best.x)
            e=calc(z,True)
            ev=tr if fold=='full' else ~tr
            err=e[ev]*1000
            dv=np.nan
            if kind in ['circle','eccentric']:
                v=(delay(epochs+.01,z)-delay(epochs-.01,z))/.02*r.P*299792.458
                dv=v[1]-v[0]
            rows.append([r.name,fold,kind,ev.sum(),np.median(abs(err)),np.mean(err**2)**.5,z[3] if len(z)==6 else (z[1] if kind=='spot' else np.nan),z[4] if len(z)==6 else np.nan,dv,best.success,*list(z)+[np.nan]*(6-len(z))])
        print(r.name,fold,np.round([v[4] for v in rows[-6:]],2),flush=True)
    return rows
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    a=pd.read_csv('cloud_models.csv').query("model=='cycle'")
    with ProcessPoolExecutor(2) as pool:
        rows=sum(pool.map(run,list(a[a.name.str.endswith(('20642','03437'))].to_dict('records'))),[])
    pd.DataFrame(rows,columns='name fold model n median_mmag rms_mmag period eccentricity dv_kms converged slope a b T e phi'.split()).to_csv('unbinned.csv',index=False,float_format='%.10g')
