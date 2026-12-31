from disks import gap,visible,least_squares
from bulge_targets import *
from scipy.optimize import brentq
stars='116892 197919 074538 139689'.split()
def data(tag):
    n='OGLE-BLG-ECL-'+tag
    r=cat('blg').loc[n];out=[]
    for j,(t,m,s)in enumerate([curve(n,3),late(n)]):
        ph=((t-r.E)/r.P)%1
        f=1-10**(-.4*(m-np.median(m)))
        out.append(np.column_stack([t,ph,f,s*(1-f),t*0+j]))
    if (V/(tag+'-V4')).exists():
        t,m,s=np.loadtxt(V/(tag+'-V4')).T;t-=2450000
        ph=((t-r.E)/r.P)%1
        f=1-10**(-.4*(m-np.median(m)))
        out.append(np.column_stack([t,ph,f,s*(1-f),t*0+2]))
    return np.vstack(out).T
def run(tag):
    t,p,f,s,c=data(tag)
    for mode in ['prior','all','limb0','midpoint','equal','fixed']:
        test=(c==1)&(t>8400)
        use=(c!=2)&(~test if mode=='prior' else True)
        limb=0 if mode=='limb0'else .4
        ratio=.82 if mode!='equal' else 1.
        # Nuisance baseline with phase terms
        X=np.column_stack([c==0,c==1,np.cos(4*np.pi*p),np.sin(4*np.pi*p),np.cos(2*np.pi*p),np.sin(2*np.pi*p)])
        tt=t[use];pp=p[use];W=1/np.hypot(.007,s[use])
        B=X[use];D=np.linalg.pinv(B*W[:,None])*W
        h=pd.read_csv('seasons.csv')
        h=h[(h.k==2)&h.good&h.name.str.endswith(tag)]
        if mode=='prior':h=h[h.t<8400]
        a,b=np.polyfit((h.t-6000)/365.25,(h.p+h.q-.5)/2,1)
        # Linear drift of both eclipse times in the folded diagram vs precession
        om0={'116892':.75,'197919':3.8,'074538':.42,'139689':2.67}[tag]
        scale={'116892':.41,'197919':.26,'074538':.19,'139689':.28}[tag]
        seps=h.sep.values;times=h.t.values
        best=None
        for guess in ([1000000.] if mode=='fixed' else [80,300]):
            def sep(z):return gap(times,6000,z[0],np.degrees(z[1]),z[2],82)-seps
            z=least_squares(sep,[.17,om0,guess],bounds=([.01,om0-1.4,guess-1 if mode=='fixed'else 20],[.55,om0+1.4,guess+1 if mode=='fixed' else 1000])).x
            seed=np.r_[b,a,z,81.,scale,.54,.38,0]
            idx=list(range(9)) if mode!='midpoint' else list(range(10))
            if mode=='fixed':idx.remove(4)
            lo=np.array([-.3,-.04,.01,om0-1.6,20,68,.10,.03,.03,-.001])
            hi=np.array([.3,.04,.6,om0+1.6,1200,89.9,.60,1.1,1.1,.001])
            y=f[use]
            def cost(x):
                z=seed.copy();z[idx]=x
                v=y-visible(tt,pp,z,ratio,limb)
                return W*(v-B@(D@v))
            sol=least_squares(cost,seed[idx],bounds=(lo[idx],hi[idx]),loss='soft_l1',f_scale=2,x_scale='jac',max_nfev=85,ftol=1.e-7)
            if best is None or sol.cost<best.cost:
                best=sol;zz=seed.copy();zz[idx]=sol.x
        z=zz
        pred=visible(t,p,z,ratio,limb)
        pred+=X@(D@(f[use]-pred[use]))
        def ev(j):
            if sum(j)<4:return [sum(j),np.nan,np.nan]
            return [j.sum(),np.std(f[j]-pred[j]),np.corrcoef(f[j],pred[j])[0,1]]
        predgap=gap(np.array([9500,10800,11700]),6000,z[2],np.degrees(z[3]),z[4],z[5])
        cross=(np.pi/2-z[3])/(2*np.pi)*365.25*z[4]+6000 if tag=='116892' and mode!='fixed' else np.nan
        yield [tag,mode,best.success,sum(abs(best.active_mask)),best.cost,*z,ratio,limb,*ev(use),*ev(test),*ev(c==2),*predgap,cross]
if __name__=='__main__':
    rows=[]
    for tag in stars:
        for q in run(tag):
            rows.append(q)
            pd.DataFrame(rows,columns='tag mode ok bound cost b a e w U i R A B quad ratio limb n rms cor ntest testrms testcor nv vrms vcor gap9500 gap10800 gap11700 crossing'.split()).to_csv('blgmodel.csv',index=False,float_format='%.9g')
            print(tag,q[1],q[2],q[3],np.round([q[9],q[18],q[21],q[25],q[-3],q[-1]],5),flush=True)
