"""Measure seasonal delays without a forced quadratic. Fit descriptive waves on the shifts."""
from curvature import prep, np,pd
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks
from second import harmonics
def shifts(n,r):
    out=[]
    for era in ('2I','3I','4I','4V'):
        data=prep(n,era)
        if data is None:continue
        t,m,s=data
        for season in np.unique(np.floor((t-50)/365.25)):
            ix=np.floor((t-50)/365.25)==season
            if sum(ix)<24:continue
            a,b,h=t[ix],m[ix],s[ix]
            w=1/(h**2+np.median(h)**2)
            x=harmonics((a-r.E)/r.P,1,min(len(a)//10,6))
            X=np.column_stack([np.ones(len(a)),x])
            L=np.linalg.solve((X.T*w)@X+1.e-6*np.eye(X.shape[1]),X.T*w)
            beta=L@b;res=b-X@beta
            J=[2,2+x.shape[1]//2]
            v=beta[J];g=np.linalg.norm(v)
            if g<.01:continue
            ids=np.unique(a//5,return_inverse=True)[1]
            h=np.bincount(ids,weights=res*(v[::-1]*[-1,1]@L[J]))/(4*np.pi*g**2)
            err=np.linalg.norm(h)*np.sqrt(len(a)/(len(a)-len(beta)))
            out.append([n,era,np.mean(a),len(a),np.angle(complex(*v))/(4*np.pi),err,g,np.std(res)])
    return out
def test(t,y,s):
    x=(t-t.mean())/365.25
    w=1/(s*s+.002**2)
    def fit(p=0,degree=1):
        X=np.vander(x,degree+1,increasing=True)
        if p:X=np.column_stack([X,np.cos(2*np.pi*x/p),np.sin(2*np.pi*x/p)])
        B=X.T*w
        z=np.linalg.solve(B@X,B@y)
        e=y-X@z
        return np.sqrt(np.average(e**2,weights=w)),z,X@z
    p=1/np.linspace(1/25,1/2.2,400)
    iq=np.argmin([fit(u)[0] for u in p])
    opt=minimize_scalar(lambda u:fit(u)[0],bounds=(p[min(iq+1,399)],p[max(iq-1,0)]),method='bounded')
    v=opt.x
    val,z,yp=fit(v)
    return [len(t),np.ptp(x),fit()[0],fit(0,2)[0],v,np.linalg.norm(z[2:]),val],yp
if __name__=='__main__':
    a=pd.read_csv('blg3_top.csv',index_col=0).head(75)
    rows=[];fitrows=[]
    for n,r in a.iterrows():
        rows+=shifts(n,r)
    d=pd.DataFrame(rows,columns='name era day count delay error amplitude rms'.split())
    d['wave']=np.nan
    for n,b in d[d.era.isin(['3I','4I'])&(d.error<.02)].groupby('name'):
        if len(b)<14:continue
        info,z=test(b.day.values,np.unwrap(b.delay.values,period=.5),b.error.values)
        fitrows.append([n,*info]);d.loc[b.index,'wave']=z
    q=pd.DataFrame(fitrows,columns='name n years linear quad cycle amp resid'.split())
    q['ratio']=q.resid/q.quad
    q['repeats']=q.years/q.cycle
    q=q.sort_values('ratio')
    q.to_csv('waves.csv',index=False,float_format='%.9g')
    print(q.head(14).round(5).to_string(index=False))
    for k in range(0,len(d),800):d.iloc[k:k+800].to_csv(f'season_{k//800}.csv',index=False,float_format='%.9g')
