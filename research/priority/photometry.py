"""Backtest direct observables using OGLE light curves. Fit dates strictly before t=9000."""
from common import catalog,series
from diagnose import R
import numpy as np,pandas as pd
from scipy.optimize import least_squares
C=pd.read_csv('comparison.csv')
T=pd.read_csv(R/'turn2.csv')
D=pd.read_csv('matches.csv')
def get(name):
    a=catalog().loc[name]
    rows=[]
    for j,k in enumerate(['3I','4I','4V']):
        t,m,s=series(name,k)
        f=1-10**(-.4*(m-np.median(m[t<9000] if (t<9000).any() else m)))
        rows.append(np.column_stack([t,((t-a.E)/a.P)%1,f,s*(1-f),np.full(len(t),j)]))
    return np.vstack(rows).T

def centers(t,z):
    b0,b1,e,w,u=z[:5]
    dt=(t-6000)/365.25
    angle=w+dt*2*np.pi/u
    f=np.pi/2-angle[:,None]+np.array([0.,np.pi])
    E=np.arctan2(np.sqrt(1-e**2)*np.sin(f),e+np.cos(f))
    correction=(E-e*np.sin(E)-f)/(2*np.pi)
    return (b0+b1*dt)[:,None]+np.array([0.,.5])+correction-np.rint(correction)
def flux(arr,z,k):
    t,p,y,s,g=arr
    shift=p[:,None]-centers(t,z)
    templ=np.exp(-.5*np.abs((shift-np.rint(shift))/z[5:7])**k)
    return templ@z[7:9]+np.where(g==0,z[9],z[10])
def run(name,subset,k):
    t,p,y,s,g=arr=get(name)
    train=(g<2)&((t<9000) if subset=='pre' else True)
    late=(g==1)&(t>=9000)
    a=arr[:,train]
    R0=D[D.name==name].iloc[0]
    dat=T[(T.name==name)&T.good]
    if subset=='pre': dat=dat[dat.t<9000]
    scores=[]
    for model in ['free','fixed']:
        r=C[(C.name==name)&(C.inc==90)&(C.k==2)&(C.subset==subset)&(C.model==model)].iloc[0]
        seed=[0,0,r.e,np.deg2rad(r.w)+2*np.pi*(6000-R0.epoch)/365.25/r.U,r.U]
        x=dat.t.to_numpy()
        y0=dat[['p','q']].to_numpy()-centers(x,seed)
        b1,b0=np.polyfit((x-6000)/365.25,y0.mean(axis=1),1)
        z=np.r_[b0,b1,seed[2:],dat[['wp','wq','loss1','loss2']].median().to_numpy(),0,0]
        idx=np.arange(11) if model=='free' else np.delete(np.arange(11),4)
        lo=np.r_[-.25,-.04,.001,z[3]-2,15,.006,.006,.02,.02,-.12,-.12]
        hi=np.r_[.25,.04,.6,z[3]+2,150,.09,.09,.6,.6,.12,.12]
        def cost(q):
            z[idx]=q
            return (flux(a,z,k)-a[2])/np.hypot(.014,a[3])
        sol=least_squares(cost,z[idx],bounds=(lo[idx],hi[idx]),x_scale='jac',loss='soft_l1',f_scale=2,max_nfev=90,ftol=3e-7)
        z[idx]=sol.x
        fit=flux(arr,z,k)
        row=dict(name=name,subset=subset,k=k,model=model,nfit=len(a[0]),success=sol.success,nfev=sol.nfev,cost=sol.cost)
        row.update(zip('offset slope e omega6000 U wp wq dp dq c3 c4'.split(),z))
        for label,j in [('train',train),('late',late),('V',g==2)]:
            row[label+'_n']=sum(j)
            if sum(j)<10:continue
            d=fit[j]-fit[j].mean()
            obs=y[j]-y[j].mean()
            row[label+'_rms']=np.mean((obs-d)**2)**.5
            row[label+'_corr']=np.corrcoef(obs,d)[0,1]
            row[label+'_scaled']=np.mean((obs-max(d@obs/(d@d),0)*d)**2)**.5
        scores.append(row)
        print(name,subset,model,k,sol.success,sol.nfev,round(z[4],3),round(row['late_corr'],4),flush=True)
    return scores
if __name__=='__main__':
    results=[]
    for k in [2,3]:
        for sub in ['pre','good']:
            for tag in ['02454','05247','04686']:
                results.extend(run('OGLE-SMC-ECL-'+tag,sub,k))
                pd.DataFrame(results).to_csv('photometry.csv',index=False,float_format='%.10g')
