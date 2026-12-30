"""Bound third-body light-time diagnostic from three phase markers, no circularity assumption."""
from baseline import *
from scipy.optimize import brentq
SEC=86400.
C_MS=299792458.
GM=1.32712440018e20
def minimum(t,n,tolerance=0.):
    """Return a lower bound in solar masses. t and tolerance are in days, n in cycles."""
    cycles=np.diff(n)
    assert len(n)==3 and np.all(cycles>0)
    p=np.diff(t)/cycles
    w=cycles**(1/3)
    b=w@p/w.sum()
    delta=max(0.,abs(p[0]-p[1])-2*tolerance*np.sum(1/cycles))
    # For a nonzero envelope use an upper bound on the optimal intrinsic period.
    if tolerance>0:b=np.max(p+2*tolerance/cycles)
    return (delta/np.sum(1/w))**3*SEC*C_MS**3/(9*GM*b**2)
def marker(v,arm,interval,h=12):
    R,d,bb=ephem(v)
    t,y,s=series(code(v))
    z=ph(t,R,d);ns=np.arange(1,h+1)
    # Empirical shape with one common offset. Only used to identify a fiducial phase.
    X=np.column_stack((np.ones(len(t)),basis(z,1,ns)))
    w=weights(t,s)
    for _ in range(3):
        Z=X.T*w;b=np.linalg.solve(Z@X+1e-7*np.eye(X.shape[1]),Z@y)
        r=y-X@b
        w*=np.minimum(1.,4*np.median(abs(r))*1.4826/np.maximum(abs(r),1e-7))
    P=np.arange(4096)/4096
    Y=basis(P,1,ns)@b[1:]
    m=P[np.argmax(Y)];m2=P[np.argmax(Y-100*(abs(delta(P,m))<.32))]
    if arm==2:m=m2
    j=(t>=interval[0])&(t<interval[1])
    t0=t[j].mean()
    n=np.rint(ph(np.array([t0]),R,d)[0]-m)
    if arm:j&=abs(delta(z,m))<.22
    t,y,s=t[j],y[j],s[j];x=(t-t0)/365.25
    u=(t-R.E)/R.P-m-n
    weight=np.sqrt(weights(t,s))
    # Fit a local phase, slope, baseline and amplitude, with no assumed curvature.
    def cost(p):
        model=basis(u+m+p[0]+x*p[1],1,ns)@b[1:]
        return weight*(y-p[2]-p[3]*model)
    x0=(t0-7700)/2556.75
    p0=np.array([d[0]*x0+d[1]*x0*x0,(d[0]+2*d[1]*x0)/7,b[0],1.])
    bd=np.array([.11,.075,.35,.8])
    fit=least_squares(cost,p0,bounds=(p0-bd,p0+bd),loss='soft_l1',f_scale=max(.008,np.median(s)))
    a,k,base,amp=fit.x
    period=1/(1/R.P+k/365.25)
    epoch=t0+period*(n+m-(t0-R.E)/R.P-a)
    # Clustered sandwich estimate from derivative of soft-L1 estimating equations.
    r=fit.fun;S=max(.008,np.median(s))
    q=np.sqrt(1+(r/S)**2)
    J=fit.jac*q[:,None]**1.5
    c=np.unique(np.floor(t/45),return_inverse=True)[1]
    M=np.array([np.bincount(c,b*r/q)for b in J.T])
    dx=np.linalg.pinv(fit.jac.T@fit.jac)@M
    error=period*np.linalg.norm(dx[0]+dx[1]*(epoch-t0)/365.25)
    return dict(target=v,arm=arm,h=h,n=int(n),points=len(t),first=t.min(),last=t.max(),epoch=epoch,period=period,se=error,amplitude=amp,hit=sum(abs(fit.active_mask)))
def calculate():
    rows=[];tests=[]
    for v in focus[:4]:
        for arm in (0,1,2):
            for h in (12,8):
                results=[marker(v,arm,interval,h)for interval in [(5250,6200),(7300,8650),(9800,10475)]]
                rows+=results
                E=np.array([x['epoch'] for x in results])
                N=np.array([x['n'] for x in results])
                error=max(x['se']for x in results)
                p,q=np.diff(E)/np.diff(N)
                minmass=minimum(E,N)
                tol=brentq(lambda s:minimum(E,N,s)-100.,0.,50.) if minmass>100 else 0.
                tests.append(dict(target=v,arm=arm,h=h,N1=N[1]-N[0],N2=N[2]-N[1],P1=p,P2=q,solar=minmass,largest_se=error,
                          floor3=minimum(E,N,3*error),floor_005=minimum(E,N,.005*clocks().loc[code(v)].P),tol100=tol,
                          delta_v=C_MS*abs(p-q)/(p+q)*.002))
    pd.DataFrame(rows).to_csv('epochs.csv',index=False,float_format='%.14g')
    a=pd.DataFrame(tests)
    a.to_csv('mass.csv',index=False,float_format='%.10g')
    print(a.query('h==12').round(5).to_string(index=False))
if __name__=='__main__':calculate()
