"""Can early data separate two candidate apsidal periods? Paired, model-conditional trials."""
from disks import *
import multiprocessing
def experiment(n):
    cases=pd.read_csv('disks.csv')
    a=cases[(cases.name==n)&(cases.stage=='early')].sort_values('fixed')
    seeds=a['b a e w U i sumR A B curve'.split()].to_numpy()
    t,p,y,s,g=get(n)
    j=(g<2)&(t<9000)
    t,p,y,s,g=[q[j]for q in (t,p,y,s,g)]
    x=np.column_stack([g==0,g==1,np.cos(4*np.pi*p),np.sin(4*np.pi*p),np.cos(2*np.pi*p),np.sin(2*np.pi*p)])
    weight=1/np.hypot(np.maximum(s,.004),.01)
    D=np.linalg.pinv(x*weight[:,None])*weight
    ratio=a.ratio.iloc[0]
    def shape(z):
        v=visible(t,p,z,ratio,.35)
        return v-x@(D@v)
    m=np.array([shape(z)for z in seeds])
    noise=y-x@(D@y)-m[0]
    rng=np.random.default_rng(18000+int(n[1:]));res=[]
    lo=np.array([-.2,-.035,.001,seeds[0,3]-1.6,10,69,.18,.06,.06])
    hi=np.array([.2,.035,.52,seeds[0,3]+1.6,170,89.8,.60,1.,1.])
    for k in range(32):
        size=30 if k<16 else 180
        groups=np.unique(t//size,return_inverse=True)[1]
        r=noise*rng.choice([-1.,1.],size=groups.max()+1)[groups]
        r-=x@(D@r)
        for ix,truth in enumerate(m):
            obs=truth+r
            def cost(z):return weight*(obs-shape(np.r_[z,0.]))
            # Both starting locations are equally available under either injection.
            fits=[least_squares(cost,z[:9],bounds=(lo,hi),loss='soft_l1',f_scale=2,max_nfev=55,x_scale='jac',ftol=2.e-6)for z in seeds]
            f=min(fits,key=lambda q:q.cost)
            z=f.x[4]
            nearest=np.argmin(abs(1/z-1/seeds[:,4]))
            res.append([n,k,size,ix,seeds[ix,4],z,f.success,sum(abs(f.active_mask)),nearest==ix])
    print(n,sum(x[-1] for x in res),len(res),flush=True)
    return res
if __name__=='__main__':
    out=[]
    with multiprocessing.Pool(2)as pool:
        for r in pool.imap(experiment,['S04686','L14013','S02454','S05247']):
            out+=r
            pd.DataFrame(out,columns='name trial block case injected recovered success bound correct'.split()).to_csv('recovery.csv',index=False,float_format='%.8g')
