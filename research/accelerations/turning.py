"""Study the 70 large reversals by remeasuring in shorter time intervals."""
from bridge import *
def sections(n,variant=0):
    # Individual window estimates over the full span, never split on measured depth.
    for i,d in enumerate([series(n,'3I'),series(n,'4I'),series(n,'4V')]):
        t,y,s=d
        if i==0:edges=[0,3000,4050,5100]
        if i==1:edges=[5100,5870,6650,7850,9500,10100,11000]
        if i==2:edges=[5100,6800,9500,11000]
        for a,b in zip(edges,edges[1:]):
            j=(t>=a)&(t<b)
            if j.sum()>=75:yield ['3I','4I','4V'][i]+str(a),(t[j],y[j],s[j])
def each(n):
    r=catalog().loc[n]
    data=[]
    for label,d in sections(n):
        a=peaks(*d,r.P,r.E)
        for k,m in [(2,1),(3,3)]:
            f=fit(d,r.P,r.E,*a[:,0],k=k,smooth=m)
            good=bool(f['coverage']>=4 and not f['bound'] and f['ok'] and f['se']<.015 and min(f['loss1'],f['loss2'])>1.5*f['noise'] and .2<f['sep']<.8 and a[:,3].min()>6)
            data.append(dict(name=n,block=label,k=k,good=good,**f))
    return data
def compare(r,floor=.003):
    d=r[(~r.block.str.startswith('4V'))&r.good]
    if len(d)<6:return {}
    other=r[r.block.str.startswith('4V')&r.good]
    x=(d.t.to_numpy()-6400)/365.25
    y=d.sep.to_numpy()-.5
    s=np.hypot(d.se.to_numpy(),floor)
    grid=np.arange(5,100.01,.025)
    def mat(x):
        a=x[None,:]*2*np.pi/grid[:,None]
        return np.stack([np.cos(a),np.sin(a)],axis=-1)
    def search(u):
        M=mat(x[u]);Z=M.swapaxes(1,2)/s[u]**2
        beta=np.linalg.solve(Z@M,(Z@y[u])[:,:,None]).squeeze(-1)
        chi=(((M*beta[:,None,:]).sum(axis=2)-y[u])**2/s[u]**2).sum(axis=1)
        return chi,beta
    chi,beta=search(np.arange(len(d)))
    best=np.argmin(chi);q=grid[chi<=chi.min()+9]
    xc=(other.t.to_numpy()-6400)/365.25
    pred=mat(xc)[best]@beta[best]+.5
    obs=other.sep.to_numpy()
    alt=np.polyfit(x,y,1,w=1/s)
    chi1=sum(((np.polyval(alt,x)-y)/s)**2)
    loo=[]
    for i in range(len(d)):
        a,b=search(np.arange(len(d))!=i);loo.append(grid[a.argmin()])
    return dict(n=len(d),span=x.max()-x.min(),nV=len(other),U=grid[best],lo=q.min(),hi=q.max(),omitlo=min(loo),omithi=max(loo),chi=chi.min(),linear=chi1,ec=beta[best,0],es=beta[best,1],eproxy=np.linalg.norm(beta[best])*np.pi/2,vabs=np.mean(abs(obs-pred)) if len(obs)else np.nan,vline=np.mean(abs(obs-.5-np.polyval(alt,xc)))if len(obs)else np.nan)
def run():
    a=pd.read_csv(C/'bridge.csv')
    a=a[a.stable&(a.backscore<-3)]
    with mp.get_context('fork').Pool(2)as pool:
        r=pd.DataFrame(sum(pool.map(each,a.name),[]))
    for k in [2,3]:
        q=r[r.k==k]
        q.to_csv('turn'+str(k)+'.csv',index=False,float_format='%.8g')
    fits=[]
    for (n,k),d in r.groupby(['name','k']):
        for floor in [.003,.006]:fits.append(dict(name=n,k=k,floor=floor,**compare(d,floor)))
    w=pd.DataFrame(fits);w.to_csv('turnfit.csv',index=False,float_format='%.9g')
    print(w[(w.k==2)&(w.floor==.003)].sort_values('U').head(8).round(3).to_string(index=False))
if __name__=='__main__':run()
