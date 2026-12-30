"""Relative motion of the two minima on the secondary clock in OGLE-LMC-ECL-06746."""
from shape import *
from scipy.optimize import least_squares
from scipy.special import ndtr
NAME='OGLE-LMC-ECL-06746'
def intervals():
    a,b,c=series(NAME,'4I')
    yield 'III',series(NAME,'3I')
    for tag,lo,hi in [('early',5100,7000),('middle',7000,9000),('late1',9000,10050),('late2',10050,10800)]:
        j=(a>=lo)&(a<hi)
        yield tag,(a[j],b[j],c[j])
    t,y,s=series(NAME,'4V')
    yield 'V', (t,y,s)
def fit(tag,obs,h=10,power=2,avoid=False):
    t,y,s=obs;R=catalog().loc[NAME]
    T=pd.read_csv('secondaries.csv').set_index('name').loc[NAME]
    a=(t-R.E)/R.P;b=(t-T.ref)/T.trialP
    if avoid:
        j=abs(delta(a*2,0))>.18
        t,y,s,a,b=t[j],y[j],s[j],a[j],b[j]
    F=10**(-.4*(y-np.median(y)))-1.
    s=s*(F+1.)
    wt=1/(s**2+np.median(s)**2)
    wt=wt/wt.mean()
    X=np.column_stack((np.ones(len(t)),basis(a,1,np.arange(1,h+1))))
    if avoid:X=X[:,:5]
    w=wt.copy()
    def G(z):
        p,q,u,v,A,B=z
        return -A*np.exp(-.5*abs(delta(b,p)/u)**power)-B*np.exp(-.5*abs(delta(b,q)/v)**power)
    def cost(z):
        y=F-G(z)
        return np.sqrt(w)*(y-X@(J@y))
    low=[-.10,.351,.012,.012,0,0];high=[.1,.65,.115,.115,.2,.2]
    for repeat in range(3):
        Z=X.T*w
        J=np.linalg.solve(Z@X+1.e-6*np.eye(X.shape[1]),Z)
        if repeat==0:
            starts=[[0.,q,.045,.045,.09,.06] for q in [.41,.47,.53,.59]]
            fits=[least_squares(cost,p,bounds=(low,high),max_nfev=80)for p in starts]
            m=min(fits,key=lambda v:v.cost)
        else:m=least_squares(cost,m.x,bounds=(low,high))
        rr=m.fun/np.sqrt(w)
        if repeat<2:w=wt*np.minimum(1,3*max(.006,np.median(abs(rr))*1.4826)/np.maximum(abs(rr),1e-7))
    j=np.unique(np.floor(t/15),return_inverse=True)[1]
    V=np.linalg.pinv(m.jac.T@m.jac)
    inf=V@np.array([np.bincount(j,k*m.fun)for k in m.jac.T])
    se=np.sqrt(np.sum(inf**2,axis=1))
    p,q,u,v,A,B=m.x
    # Profiles for plots after subtracting only the catalogued component and level.
    r=F-X@(J@(F-G(m.x)))
    bins=np.arange(72)/72
    raw=[]
    for z in bins:
        k=abs(delta(b,z))<1/144
        raw.append((tag,z,sum(k),np.median(r[k]) if sum(k)else np.nan))
    info=dict(block=tag,h=h,power=power,avoid=int(avoid),n=len(t),mean=t.mean(),p=p,q=q,se_p=se[0],se_q=se[1],sep=q-p,se=np.linalg.norm(inf[1]-inf[0]),sigma_p=u,sigma_q=v,depth_p=A,depth_q=B,bound=sum(abs(m.active_mask)))
    return info,raw
def run():
    rows=[];out=[]
    for h,g,flag in [(10,2,False),(6,2,False),(14,2,False),(10,3,False),(10,2,True)]:
        for tag,obs in intervals():
            a,r=fit(tag,obs,h,g,flag);rows.append(a)
            if (h,g,flag)==(10,2,False):out.extend(r)
        print(h,g,flag,flush=True)
    pd.DataFrame(rows).to_csv('drift.csv',index=False,float_format='%.10g')
    pd.DataFrame(out,columns='block phase n residual'.split()).to_csv('drift_shapes.csv',index=False,float_format='%.8g')
if __name__=='__main__':run()
