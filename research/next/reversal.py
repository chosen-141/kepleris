"""Post-selection study of the largest absolute error in the reserved cohort."""
from stars import V,curve,cat
from disks import visible,gap,least_squares
from timing import solve
import numpy as np
import pandas as pd

def run():
    a=pd.read_csv('reserved_pairs.csv').query("window=='late'")
    n=a.loc[a.trend_error.idxmax(),'name']
    assert n=='OGLE-GD-ECL-005881'
    r=cat('gd').loc[n]
    rows=[]
    for f in sorted((V/'validation').glob('G005881-s*.npz')):
        with np.load(f) as d:
            t=d['t'];p=((t-r.E)/r.P)%1
            for ap,shape in [(0,2),(0,3),(1,2),(2,2),(3,2)]:
                y=d['Y'][:,ap].astype(float)
                z=solve(n,t,p,p,y,np.ones(len(y)),form=shape,anchor=.56)[0]
                good=z['bound']==0 and z['se']<.008 and min(z['d1']/z['err1'],z['d2']/z['err2'])>5
                rows.append(dict(sector=int(f.stem.split('-s')[-1]),t=t.mean(),n=len(t),ap=ap,shape=shape,good=good,**z))
    b=pd.DataFrame(rows).sort_values('t')
    b.to_csv('reversal_tess.csv',index=False,float_format='%.9g')
    h=b[(b.ap==0)&(b['shape']==2)]
    print(h[['sector','t','p','q','gap','se','good']].round(5).to_string(index=False),flush=True)
    data=[]
    for j in [3,4]:
        t,m,s=curve(n,j)
        y=1-10**(-.4*(m-np.median(m)))
        data.append(np.column_stack([t,((t-r.E)/r.P)%1,y,s*(1-y),t*0+j]))
    t,p,y,s,c=np.vstack(data).T
    X=np.column_stack([c==3,c==4,np.cos(4*np.pi*p),np.sin(4*np.pi*p),np.cos(2*np.pi*p),np.sin(2*np.pi*p)])
    fits=[]
    for mode in ['base','early','equal','uniform','quadratic','fixed','short','long']:
        use=t<9000 if mode=='early' else t>0
        W=1/np.hypot(.007,s[use])
        B=X[use];D=np.linalg.pinv(B*W[:,None])*W
        tt,pp,ff=t[use],p[use],y[use]
        ratio=1 if mode=='equal' else .85
        limb=0 if mode=='uniform' else .4
        sols=[]
        for U in {'fixed':[1000000],'short':[16,23],'long':[65,110]}.get(mode,[28,38,50]):
            seed=np.array([.050,-.0015,.145,-.44,U,79,.333,.48,.31,0.])
            ix=[i for i in range(10) if not(i==4 and mode=='fixed' or i==9 and mode!='quadratic')]
            lo=np.array([-.03,-.015,.003,-2.8,50 if mode=='long' else 10,68,.14,.015,.015,-.0008])
            hi=np.array([.15,.015,.48,2.,25 if mode=='short' else 300,89.9,.57,1,1,.0008])
            def cost(x):
                z=seed.copy();z[ix]=x
                f=ff-visible(tt,pp,z,ratio,limb)
                return W*(f-B@(D@f))
            q=least_squares(cost,seed[ix],bounds=(lo[ix],hi[ix]),max_nfev=140,loss='soft_l1',f_scale=2,x_scale='jac')
            seed[ix]=q.x
            sols.append((q.cost,q,seed))
        _,q,z=min(sols,key=lambda x:x[0])
        pred=visible(t,p,z,ratio,limb)
        pred+=X@(D@(ff-pred[use]))
        def rms(j):return np.mean((y[j]-pred[j])**2)**.5
        g=gap(np.r_[h.t,[10948,11700,12400]],6000,z[2],np.degrees(z[3]),z[4],z[5])
        fits.append([mode,q.success,sum(abs(q.active_mask)),q.cost,*z,ratio,limb,sum(use),rms(use),rms(t>=9000),*g])
        print(mode,q.success,np.round([q.cost,z[4],rms(use),rms(t>=9000),*g],5),flush=True)
    cols='mode success bound cost b a e w U i R A B quad ratio limb n rms rms28'.split()+['s'+str(j) for j in h.sector]+['day10948','day11700','day12400']
    pd.DataFrame(fits,columns=cols).to_csv('reversal_models.csv',index=False,float_format='%.10g')
if __name__=='__main__':run()
