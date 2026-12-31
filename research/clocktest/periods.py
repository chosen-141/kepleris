"""Estimate effective periods directly on disjoint arcs. No imposed decay or outer solution in the measurements."""
from validate import *
from scipy.optimize import minimize_scalar
from concurrent.futures import ProcessPoolExecutor
def period(t,y,w,P,K):
    t=t-np.mean(t)
    freq=1/P
    def cost(f,full=False):
        a=basis((t*(freq+f/86400))%1,K)
        b=a.T*w
        c=np.linalg.solve(b@a+1.e-6*np.eye(a.shape[1]),b@y)
        u=y-a@c
        if not full:return u@(u*w)
        # local frequency errors, including nuisance harmonics and clustering by night.
        j=np.arange(1,K+1)
        grad=(a[:,1:K+1]@(j*c[K+1:])-a[:,K+1:]@(j*c[1:K+1]))*2*np.pi*t/86400
        g=grad-a@np.linalg.solve(b@a+1.e-6*np.eye(a.shape[1]),b@grad)
        z=u*g*w/(g@(g*w))
        err=np.linalg.norm(np.bincount(np.unique(t.astype(int),return_inverse=True)[1],weights=z))
        return (1/(freq+f/86400)-P)*86400,err*P*P,np.std(u)
    span=min(18/P**2,86400*.44/np.ptp(t))
    grid=np.linspace(-span,span,21)
    h=np.argmin([cost(z) for z in grid])
    f=minimize_scalar(cost,bounds=(grid[max(0,h-1)],grid[min(20,h+1)]),method='bounded').x
    return *cost(f,True),abs(f/span)
def one(pair):
    n,P=pair
    t,y,s=read(n)
    ok=(s<3*np.median(s)+.01)&(abs(y-np.median(y))<1.)
    t,y,s=t[ok],y[ok],s[ok]
    w=1/(1+(s/np.median(s))**2)
    out=[]
    for k,(u,v)in enumerate([(5200,6500),(6500,7400),(7400,9000),(9600,11000)]):
        j=(t>=u)&(t<v)
        if sum(j)<50 or np.ptp(t[j])<300:continue
        for H in [2,5]:
            x,se,scatter,bound=period(t[j],y[j]-np.median(y[j]),w[j],P,H)
            out.append([n,k,H,t[j].mean(),j.sum(),P,x,se,scatter,bound])
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(2)as pool:rows=[row for batch in pool.map(one,[(n,p)for n,p,clock in models()]) for row in batch]
    a=pd.DataFrame(rows,columns='name arc K day n P delta se scatter bound'.split())
    a.to_csv('periods.csv',index=False,float_format='%.10g')
    out=[]
    for n,P,clock in models():
        t,y,s=read(n)
        for K in [2,5]:
            d=a[(a.name==n)&(a.K==K)].set_index('arc')
            if not {2,3}.issubset(d.index):continue
            diff=d.delta[3]-d.delta[2]
            err=np.hypot(d.se[3],d.se[2])
            pred=[]
            for lo,hi in [(7400,9000),(9600,11000)]:
                x=t[(t>=lo)&(t<hi)]
                yy=np.unwrap((clock(x)-(x-7000)/P)%1,period=1)
                pred.append(-np.polyfit(x-x.mean(),yy,1)[0]*P*P*86400)
            out.append([n,K,d.day[2],d.day[3],diff,err,*pred,pred[1]-pred[0],d.loc[[2,3],'bound'].max()])
    b=pd.DataFrame(out,columns='name K day2 day3 change error mid_model late_model expected bound'.split())
    b.to_csv('period_change.csv',index=False,float_format='%.8g')
    for K,g in b.groupby('K'):
        print(K,len(g),g[['change','expected']].median(),sum(g.change>0),sum(g.change>g.expected),max(g['bound']))
        print(g.nlargest(5,'change').round(3).to_string(index=False))
