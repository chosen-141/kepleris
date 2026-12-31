"""Direct geometric eclipse models. Flux scales are independent nuisance amplitudes."""
from joint import *
from numba import njit
from common import series
@njit(cache=True)
def lens(r,s,d):
    if d>=r+s:return 0.
    if d<=abs(r-s):return np.pi*min(r,s)**2
    x=(d*d+r*r-s*s)/(2*d)
    return r*r*np.arccos(min(1.,max(-1.,x/r)))+s*s*np.arccos(min(1.,max(-1.,(d-x)/s)))-d*np.sqrt(max(0.,r*r-x*x))
@njit(cache=True)
def visible(t,phase,z,ratio,limb):
    b,a,e,w,U,i,R,A,B,c=z
    r=R/(1+ratio);s=r*ratio
    m=np.zeros(len(t))
    cosi=np.cos(np.pi*i/180)
    for j in range(len(t)):
        y=(t[j]-6000)/365.25
        om=w+2*np.pi*y/U
        M=np.pi/2+2*np.pi*(phase[j]-b-a*y-c*y*y)-om
        E=M
        for h in range(6):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        u=np.cos(E)-e;v=np.sqrt(1-e*e)*np.sin(E)
        Y=u*np.sin(om)+v*np.cos(om)
        d=np.hypot(u*np.cos(om)-v*np.sin(om),Y*cosi)
        if d>=R:continue
        if Y>0:p,q,scale=r,s,A
        else:p,q,scale=s,r,B
        flux=(1-limb)*lens(p,q,d)
        if limb:
            for h in range(1,9):
                mu=(h-.5)/8
                flux+=limb*lens(p*np.sqrt(1-mu**2),q,d)/8
        m[j]=scale*flux/(np.pi*p*p*(1-limb/3))
    return m
def get(n):
    r=catalog().loc[code(n)]
    d=[]
    for j,h in enumerate(['3I','4I','4V']):
        t,m,s=series(code(n),h)
        f=1-10**(-.4*(m-np.median(m)))
        d.append(np.column_stack([t,((t-r.E)/r.P)%1,f,s*(1-f),t*0+j]))
    return np.vstack(d).T
def run(n):
    t,phase,y,err,label=get(n)
    init={'S04686':(.038,-.0014,79.,.376,.924,29.8),'L14013':(-.018,-.007,81.27,.365,.93,40.1),'L07352':(-.005,.000,80.,.39,1.,0),'S02454':(-.034,.0037,77.6,.37,1.,95.),'S05247':(.054,-.0032,79.1,.36,1.,92.)}
    b,a,inc,R,k,pub=init[n]
    if n[0]=='S':
        u=pd.read_csv('../priority/photometry.csv')
        r=u[(u.name==code(n))&(u.subset=='pre')&(u.model=='free')&(u.k==2)].iloc[0]
        w,e,U=r.omega6000,r.e,r.U
    elif n=='L14013': w,e,U=1.79,.33,59.
    else:
        a,b=tables()[2];b-=a*400/365.25;w,e,U=3.04,.061,15.
    for stage,variant in [('early','default'),('all','default'),('all','uniform'),('all','quadratic'),('all','fixed_i'),('all','size')]:
        limb=0. if variant=='uniform' else .35
        ratio=.8 if variant=='size' else k
        use=(label<2)&((t<9000)if stage=='early'else True)
        late=(t>=9000)&(label==1)
        q=np.maximum(err[use],.004)
        weight=1/np.hypot(q,.010)
        X=np.column_stack([label==0,label==1,np.cos(4*np.pi*phase),np.sin(4*np.pi*phase),np.cos(2*np.pi*phase),np.sin(2*np.pi*phase)])
        X1=X[use]
        D=np.linalg.pinv(X1*weight[:,None])*weight
        tt,ph,obs=t[use],phase[use],y[use]
        for fix in [0,pub] if pub and variant=='default' else [0]:
            seed=np.array([b,a,e,w,fix or U,inc,R,.43,.4,0.])
            idx=[j for j in range(10)if not((j==4 and fix)or(j==9 and variant!='quadratic')or(j==5 and variant=='fixed_i'))]
            low=np.array([-.2,-.035,.001,w-1.6,10,69,.18,.06,.06,-.001])
            high=np.array([.2,.035,.52,w+1.6,170,89.8,.60,1.,1.,.001])
            def cost(x):
                z=seed.copy();z[idx]=x
                v=obs-visible(tt,ph,z,ratio,limb)
                return weight*(v-X1@(D@v))
            g=least_squares(cost,seed[idx],bounds=(low[idx],high[idx]),loss='soft_l1',f_scale=2.,max_nfev=95,x_scale='jac',ftol=3.e-8)
            seed[idx]=g.x
            pred=visible(t,phase,seed,ratio,limb)
            pred+=X@(D@(obs-pred[use]))
            def stat(mask):
                f=pred[mask];l=y[mask]
                return [len(f),np.std(l-f),np.corrcoef(f,l)[0,1]]
            gap10900=gap(np.array([10900]),6000,seed[2],np.degrees(seed[3]),seed[4],seed[5])[0]
            yield [n,stage,variant,fix,g.success,np.sum(abs(g.active_mask)),g.cost,*seed,ratio,limb,*stat(use),*stat(late),*stat(label==2),gap10900]
if __name__=='__main__':
    rows=[]
    for n in ['S04686','L14013','L07352','S02454','S05247']:
        for z in run(n):
            rows.append(z)
            d=pd.DataFrame(rows,columns='name stage variant fixed success bound cost b a e w U i sumR A B curve ratio limb nfit rms cor nlate rmslate corlate nV rmsV corV gap10900'.split())
            d.to_csv('disks.csv',index=False,float_format='%.9g')
            print(n,z[1],z[2],z[3],*np.round([z[11],z[12],z[13],z[5],z[20],z[23],z[26],z[27]],4),flush=True)
