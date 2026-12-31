"""Use time blocks, allow changing depth, and relax the geometric constraints."""
from blgmodel import data
from disks import *
from refit import fit,peaks
from stars import cat
def test(name):
    if name=='B116892':
        r=pd.read_csv('blgmodel.csv')
        z=r[(r.tag==116892)&(r['mode']=='all')].iloc[0]
        seed=z['b a e w U i R A B quad'.split()].to_numpy(float)
        t,p,f,s,c=data('116892')
    else:
        r=pd.read_csv('disks.csv')
        z=r[(r.name==name)&(r.stage=='all')&(r.variant=='default')&(r.fixed==0)].iloc[0]
        seed=z['b a e w U i sumR A B curve'.split()].to_numpy(float)
        t,p,f,s,c=get(name)
    X=np.column_stack([c==0,c==1,np.cos(4*np.pi*p),np.sin(4*np.pi*p),np.cos(2*np.pi*p),np.sin(2*np.pi*p)])
    chunk=(t//500).astype(int)
    for block in [-1,-2,-3,-4]+list(np.unique(chunk[c<2])):
        j=(c<2)&(chunk!=block)
        weight=1/np.hypot(np.maximum(s[j],.004),.007 if name[0]=='B'else .01)
        B=X[j];D=np.linalg.pinv(B*weight[:,None])*weight
        tt=t[j];pp=p[j];y=f[j]
        ini=np.r_[seed,np.zeros(2)]
        lo=np.r_[-.3,-.04,.005,seed[3]-1,10,68,.12,.02,.02,-.001,-.5,-.5]
        hi=np.r_[.3,.04,.6,seed[3]+1,180,89.9,.6,1.1,1.1,.001,.5,.5]
        def light(u):
            v=visible(tt,pp,u[:10],z.ratio,z.limb)
            if block in [-2,-3,-4]:
                trend=np.where(c[j]==0,1.,0.)if block==-2 else (tt-6000)/3652.5
                v*=1+trend*np.where(np.cos(2*np.pi*pp)>0,u[10],u[11])
            return v
        def residual(u):
            a=y-light(u)
            return weight*(a-B@(D@a))
        idx=list(range(9))+([9]if block==-4 else [])+([10,11]if block in [-2,-3,-4]else [])
        def err(x):
            q=ini.copy();q[idx]=x
            return residual(q)
        g=least_squares(err,ini[idx],bounds=(lo[idx],hi[idx]),loss='soft_l1',f_scale=2.,x_scale='jac',ftol=3e-7,max_nfev=60)
        ini[idx]=g.x
        future=gap(np.array([10900.,11700.,12400.,13100.]),6000,ini[2],np.degrees(ini[3]),ini[4],ini[5])
        yield [name,block,sum(j),g.success,sum(abs(g.active_mask)),g.cost,*ini,*future]
def year():
    tag='116892';t,p,f,s,c=data(tag)
    r=cat('blg').loc['OGLE-BLG-ECL-116892']
    rows=[]
    for j in np.unique(t//365.25):
        use=(c<2)&(t//365.25==j)
        if sum(use)<80:continue
        d=(t[use],-2.5*np.log10(1-f[use]),s[use]/(1-f[use]))
        h=peaks(*d,r.P,r.E)
        for k,b in [(2,1),(3,3)]:
            q=fit(d,r.P,r.E,*h[:,0],k,b)
            rows.append(dict(year=j,k=k,**q))
    pd.DataFrame(rows).to_csv('years.csv',index=False,float_format='%.8g')
if __name__=='__main__':
    year()
    rows=[]
    for n in ['B116892','S04686','L14013','L07352','S02454','S05247']:
        rows.extend(test(n))
        x=pd.DataFrame(rows,columns='name block n success bound cost b a e omega U i R A B quad change1 change2 pred10900 pred11700 pred12400 pred13100'.split())
        x.to_csv('robustness.csv',index=False,float_format='%.8g')
        d=x[x.name==n];print(n,len(d),d.U.min(),d.U.max(),d.bound.sum(),d.success.sum(),flush=True)
