"""Sensitivity to correlated noise at fixed timestamps. These are post-selection diagnostics."""
import numpy as np,pandas as pd
def test(n,d,tau,rng,trials):
    t=d.day.values;y=d.phase.values;s=d.err.values
    grid=np.linspace(1/4000,1/500,201)
    x=(t-t.mean())/3652.
    z=np.column_stack([x*0+1,x])
    A=2*np.pi*np.outer(t,grid)
    B=np.column_stack([np.sin(A),np.cos(A)])
    # Treat the full observed RMS about the fitted line as potential stochastic activity.
    sigma=np.std(y-z@np.linalg.lstsq(z,y,rcond=None)[0])
    V=np.diag(s*s+(.0008)**2)+sigma**2*np.exp(-abs(t[:,None]-t)/max(tau,.01))
    L=np.linalg.cholesky(V)
    Q=np.linalg.qr(np.linalg.solve(L,z))[0]
    R=np.eye(len(t))-Q@Q.T
    H=R@np.linalg.solve(L,B)
    W=np.linalg.qr(np.stack(np.split(H,2,axis=1),axis=2).transpose(1,0,2))[0]
    W=W.transpose(2,0,1).reshape(-1,len(t))
    def scan(v):
        a=W@(v/np.linalg.norm(v,axis=0))
        p,q=np.split(a,2)
        return p*p+q*q
    b=scan(R@np.linalg.solve(L,y))
    val=b.max()
    count=0
    for j in range(trials//2000):
        trial=scan(R@rng.normal(size=(len(t),2000)))
        count+=sum(trial.max(axis=0)>=val)
    return [n,tau,len(y),sigma,1/grid[b.argmax()],val,trials,count]
if __name__=='__main__':
    rng=np.random.default_rng(921)
    d=pd.read_csv('cloud_shifts.csv')
    rows=[]
    for n,g in d[d.half==-1].groupby('name'):
        for tau in [0,180,730,2200]:
            rows.append(test(n,g,tau,rng,50000))
    a=pd.DataFrame(rows,columns='name tau days noise peak r2 trials exceeded'.split())
    a.to_csv('redness.csv',index=False,float_format='%.9g')
    print(a.pivot(index='name',columns='tau',values='exceeded'))
