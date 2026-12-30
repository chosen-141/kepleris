"""Check within-window drift bias in the width contrast inferred from the timing model."""
from turning import *
def pred(r,tt):
    angle=2*np.pi*(tt-6400)/365.25/r.U
    return r.ec*np.cos(angle)+r.es*np.sin(angle),np.pi/2*(r.ec*np.sin(angle)-r.es*np.cos(angle))
def mid(d):
    # No extrapolation of the eclipse half separation in this fit.
    return np.polyfit((d.t-6400)/365.25,(d.p+d.q)/2-.25,1)
def shear(r,d,c):
    R=catalog().loc[r['name']]
    out=[]
    for label,(t,y,s) in sections(r['name']):
        if label not in d.index:continue
        row=d.loc[label]
        p,q=row.p,row.q
        h=pred(r,t)[0]
        dh=h-h.mean()
        dt=c[0]*(t-t.mean())/365.25
        where=abs(delta((t-R.E)/R.P-p))<abs(delta((t-R.E)/R.P-q))
        adj=t-R.P*(dt+np.where(where,-dh,dh)/2)
        f=fit((adj,y,s),R.P,R.E,p,q)
        # Place a fixed pair of widths and depths at the actual timestamps with moving centers.
        # Preserve per-window mean phases, substitute the within-window secular drift.
        template1=delta((adj-R.E)/R.P-p)/d.wp.median()
        template2=delta((adj-R.E)/R.P-q)/d.wq.median()
        flux=1-d.loss1.median()*np.exp(-template1**2/2)-d.loss2.median()*np.exp(-template2**2/2)
        fake=-2.5*np.log10(np.maximum(.04,flux))
        base=fit((t,fake,s),R.P,R.E,p,q)
        pair=lambda x:(x['wq']-x['wp'])/(x['wq']+x['wp'])
        out.append(dict(name=r['name'],block=label,esin=pred(r,t.mean())[1],observed=pair(row),adjusted=pair(f),fixed=pair(base),bound=f['bound']+base['bound']))
    return out
def vband(r,d,c):
    R=catalog().loc[r['name']]
    # Use all IV V points and only phases predicted from I. Free nuisance parameters
    # include depths, their variation, widths, level, and shifts of the two centers.
    t,y,s=series(r['name'],'4V')
    if len(t)<60:return
    phase=(t-R.E)/R.P
    x=(t-6400)/365.25
    h,g=pred(r,t)
    M=np.polyval(c,x)
    W=np.column_stack([delta(phase-M+.5*h),delta(phase-M-.5-.5*h)])
    widths=np.array([d.wp.median(),d.wq.median()])
    n=(abs(W)<1.5*widths).sum(axis=0).min()
    if n<5:return
    scale=g.std()
    if scale<.006:return
    g=(g-g.mean())/scale
    Y=1-10**(-.4*(y-np.median(y)))
    w0=1/np.hypot(s,np.median(s));w0/=np.median(w0)
    z=np.r_[0,0,0,widths,d.loss1.median(),d.loss2.median()]
    low=np.r_[-.15,-.02,-.02,widths*.6,.01,.01]
    high=np.r_[.15,.02,.02,widths*1.6,1,1]
    def cost(z):
        return w*(np.exp(-.5*((W-z[1:3])/z[3:5])**2)@z[5:7]+z[0]-Y)
    w=w0
    for i in range(3):
        v=least_squares(cost,z,bounds=(low,high))
        z=v.x;res=v.fun/w
        if i<2:w=w0*np.sqrt(np.minimum(1,3*max(.003,np.median(abs(res))*1.4826)/np.maximum(abs(res),1e-7)))
    # Linear width changes in opposite directions after projecting out depth changes
    # and phase changes proportional to the same predicted variable.
    L=v.jac
    H=np.column_stack([L,L[:,[1,2,5,6]]*g[:,None]])
    b=(L[:,4]*z[4]-L[:,3]*z[3])*g
    h=b-H@np.linalg.lstsq(H,b,rcond=None)[0]
    effect=-np.dot(h,v.fun)/np.dot(h,h)/scale
    j=np.unique((t//15).astype(int),return_inverse=True)[1]
    err=np.linalg.norm(np.bincount(j,h*v.fun))/np.dot(h,h)/scale
    return dict(name=r['name'],n=len(t),both=n,variation=scale,bound=sum(abs(v.active_mask)),slope=effect,se=err)
def worker(r):
    d=pd.read_csv('turn2.csv')
    d=d[(d.name==r['name'])&(~d.block.str.startswith('4V'))&d.good].set_index('block')
    c=mid(d)
    return shear(r,d,c),vband(r,d,c)
def run():
    a=pd.read_csv('turnfit.csv')
    r=a[(a.k==2)&(a.floor==.003)&a.U.notna()]
    catalog();series(r.name.iloc[0]);series(r.name.iloc[0],'3I')
    with mp.get_context('fork').Pool(3)as pool:
        out=pool.map(worker,[v for i,v in r.iterrows()])
    y=pd.DataFrame(sum([b[0] for b in out],[]))
    y.to_csv('shear.csv',index=False,float_format='%.8g')
    for k in ['observed','adjusted','fixed']:
        a=[np.polyfit(b.esin,b[k],1)[0] for n,b in y.groupby('name')]
        print(k,len(a),np.median(a),sum(np.array(a)>0),np.quantile(a,[.1,.9]))
    u=pd.DataFrame([z for _,z in out if z is not None])
    u.to_csv('vwidth.csv',index=False,float_format='%.9g')
    for b in (u,u[u.bound==0]):
        print('V',len(b),sum(b.slope>0),b.slope.median(),np.average(b.slope,weights=1/(b.se**2+.5**2)))
if __name__=='__main__':run()
