"""Independent drift coefficients from the two minima, allowing separate seasonal levels and scales."""
from baseline import *
from scipy.signal import find_peaks
def twoclocks(v,flux=False):
    R,d,B=ephem(v);t,y,s=series(code(v));p=ph(t,R,d);x=(t-7700)/2556.75
    F=10**(-.4*(y-np.median(y))) if flux else y-np.median(y)
    W=weights(t,s)
    X=np.column_stack((np.ones(len(t)),basis(p,1,range(1,13))))
    w=W.copy()
    for _ in range(3):
        Z=X.T*w
        b=np.linalg.solve(Z@X+np.eye(25)*1e-7,Z@F);r=F-X@b
        w=W*np.minimum(1.,4*max(.002,1.4826*np.median(abs(r)))/np.maximum(abs(r),1e-6))
    def template(q):return b[0]+basis(q,1,range(1,13))@b[1:]
    a=np.arange(8192)/8192;f=template(a)*(-1 if flux else 1)
    m1=a[f.argmax()];m2=a[(f-1e5*(abs(delta(a,m1))<.32)).argmax()]
    g=season(t)
    data=[]
    for z,m in enumerate([m1,m2]):
        mask=abs(delta(p,m))<.218
        j=mask&(np.bincount(g[mask],minlength=16)[g]>=14)
        G=g[j];Fj=F[j];wj=w[j];Y=center(Fj,wj,G)
        def cost(u):
            h=center(template(p[j]+u[0]+u[1]*x[j]+u[2]*x[j]**2),wj,G)
            scale=np.bincount(G,wj*h*Y)/np.maximum(1e-9,np.bincount(G,wj*h*h))
            return np.sqrt(wj)*(Y-h*scale[G])
        res=least_squares(cost,[0,0,0],bounds=(-.10,.10))
        a0,u,q=res.x
        pdot=rate(R,d+np.array([u,q]))[1]
        # Small-shift covariance with observing season as the cluster.
        J=res.jac
        mat=np.linalg.pinv(J.T@J)
        scores=np.array([np.bincount(G,l*res.fun) for l in J.T])
        se=np.linalg.norm((mat@scores)[2])*2*86400*R.P7**2/(49*365.25)
        data.append(dict(target=v,flux=int(flux),half=z+1,phase=m,separation=(m2-m1)%1,n=sum(j),seasons=len(np.unique(G)),pdot=pdot,se=se))
    return data
def historical():
    r,d,b=ephem('S09446')
    t,y,s=archive()
    # Keep actual seasonal weights for OGLE-II. Reference waveform is from IV.
    g=np.floor((t-t.min()+50)/365.25).astype(int)
    def fit(t,y,s):
        w=1/(s*s+.006**2);w/=w.mean()
        F=10**(-.4*(y-np.median(y)))
        a=np.mean(t);u=(t-a)/365.25
        z=ph(t,r,d)
        def fun(par):
            X=basis(z+par[0]+u*par[1]+u*u*par[2],1,np.arange(1,13))@b
            return np.sqrt(w)*(F-par[3]-par[4]*X)
        res=least_squares(fun,[-.09,.016,0,1,.25],loss='soft_l1',f_scale=.01)
        h,k,l,offset,amp=res.x
        p=1/(1/epochP(a,r,d)+k/365.25)
        dp=-2*(d[1]/49+l)*p*p*86400/365.25
        return dict(t=a,P=p,pdot=dp,phase=h,scale=amp,rms=np.sqrt(np.mean(res.fun**2)))
    return [dict(exclude=i,**fit(t[g!=i],y[g!=i],s[g!=i]))for i in [-1,*np.unique(g)]]
if __name__=='__main__':
    a=pd.DataFrame([row for v in focus[:4] for fl in (False,True)for row in twoclocks(v,fl)])
    a.to_csv('eclipses.csv',index=False,float_format='%.10g')
    print(a.round(5).to_string(index=False))
    h=pd.DataFrame(historical());h.to_csv('oldrate.csv',index=False,float_format='%.10g')
    print(h.round(4))
