"""Independent, catalogue-period folded eclipse fits to the new TESS images."""
from project import *
from scipy.optimize import least_squares
def data(n):
    R=catalog().loc[code(n)]
    for k,t,y,s,Z in prepare(n):
        a=((t-R.E)/R.P)%1
        b=((t-7300.409235)/1.369465)%1
        yield k,t,a,b,y,s
def solve(n,t,a,b,y,w,init=None,form=2,pa=False,anchor=None):
    ex=n=='L06746'
    # Broad branch windows. Secondary ranges cover 14013's catalogued-era shift.
    centers=[0,.33 if n=='L14013'else .5]+([0,.44]if ex else [])
    angles=np.array([a,a]+([b,b]if ex else [])).T
    k=len(centers)
    lo=np.array([-.09,.20 if n=='L14013' else .36]+([-.115,.33]if ex else []))
    hi=np.array([.09,.55 if n=='L14013' else .64]+([.115,.56]if ex else []))
    if anchor is not None:
        centers=[0,anchor];lo[1]=anchor-.10;hi[1]=anchor+.10
    # Fit binned flux on the first clock or the two clocks simultaneously.
    N=160
    index=np.rint(a*N).astype(int)%N
    if ex:index=N*index+np.rint(b*N).astype(int)%N
    ix,j=np.unique(index,return_inverse=True)
    g=np.bincount(j,weights=w)
    q=np.bincount(j,weights=w*y)/g
    theta=np.array([ix//N if ex else ix]*2+([ix%N]*2 if ex else [])).T/N
    def basis(d,z):
        u=abs(delta(d,z[:k])/z[k:2*k])
        x=np.column_stack([np.ones(len(d)),np.exp(-.5*u**form)])
        if pa:x=np.column_stack([x,np.cos(4*np.pi*d[:,0]),np.sin(4*np.pi*d[:,0])])
        return x
    def cost(z):
        X=basis(theta,z)
        beta=np.linalg.solve((X.T*g)@X+1.e-10*np.eye(X.shape[1]),X.T@(g*q))
        return np.sqrt(g)*(q-X@beta)
    v=least_squares(cost,np.r_[centers,np.full(k,.029)] if init is None else init,bounds=(np.r_[lo,np.full(k,.011)],np.r_[hi,np.full(k,.067)]),max_nfev=60)
    z=v.x;X=basis(theta,z)
    beta=np.linalg.lstsq(np.sqrt(g[:,None])*X,q*np.sqrt(g),rcond=None)[0]
    model=X@beta
    res=y-model[j]
    # Cluster coefficient influence by two-day windows. Linearize all fitted parameters.
    J=np.column_stack([*[(basis(theta,z+zz)@beta-model)/1.e-6 for zz in np.eye(len(z))*1.e-6],X])
    jac=J[j];inv=np.linalg.pinv((J.T*g)@J)
    h=np.unique((t//2).astype(int),return_inverse=True)[1]
    influence=inv@np.array([np.bincount(h,x*w*res) for x in jac.T])
    se=np.sqrt((influence**2).sum(1))
    rows=[]
    for i in range(0,k,2):
        rows.append(dict(pair=i//2,p=z[i],q=z[i+1],u=z[k+i],v=z[k+i+1],gap=z[i+1]-z[i],se=np.linalg.norm(influence[i]-influence[i+1]),se1=se[i],se2=se[i+1],d1=beta[1+i],d2=beta[2+i],err1=se[2*k+1+i],err2=se[2*k+2+i],bound=sum(abs(v.active_mask)),blocks=h.max()+1))
    return rows
def run():
    out=[];fold=[]
    for n in names:
        items=list(data(n));ids,t,a,b,y,s=zip(*items)
        weights=np.vstack([np.tile(1/d**2,(len(g),1))for d,g in zip(s,t)])
        years=np.concatenate([np.full(len(d),int((d.mean()-8260)//365.25))for d in t])
        t,a,b,y=map(np.concatenate,(t,a,b,y))
        for key,mask in [(str(r),years==r) for r in np.unique(years)]+[('late',t>10457),('early',t<9300)]:
            if sum(mask)<400:continue
            x=float(np.average(t[mask],weights=weights[mask,0]))
            p,w,_=model(n,t[mask])
            for ip,order,fit in [(0,2,False),(1,2,False),(0,3,False),(0,2,True)]:
                g=solve(n,t[mask],a[mask],b[mask],y[mask,ip],weights[mask,ip],form=order,pa=fit)
                for z in g:
                    m=z['pair']*2
                    pred=np.average(p[:,m]-p[:,m+1],weights=weights[mask,0])
                    out.append(dict(target=n,window=key,ap=ip,order=order,extra=int(fit),time=x,n=sum(mask),pred=pred,**z))
            if key not in ['late','early']:continue
            for side,phase in enumerate([a,b]if n=='L06746'else[a]):
                i=np.rint(phase[mask]*100).astype(int)%100
                num=np.bincount(i,y[mask,0]*weights[mask,0]);den=np.bincount(i,weights[mask,0])
                for j,v in enumerate(num/den):fold.append(dict(name=n,arm=side,group=key,phase=j/100,loss=v))
    r=pd.DataFrame(out)
    r.to_csv('timing.csv',index=False,float_format='%.8g')
    pd.DataFrame(fold).to_csv('folds.csv',index=False,float_format='%.8g')
    print(r.query('ap==0 and order==2 and extra==0')[['target','window','pair','n','time','pred','gap','se','d1','d2','bound']].round(4).to_string(index=False))
if __name__=='__main__':run()
