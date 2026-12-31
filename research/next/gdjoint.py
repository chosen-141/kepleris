"""TESS and OGLE gap fits. Leave out last TESS season and inspect profile curvature."""
from galaxy import *
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks
def individual(n,r):
    for v in [3,4]:
        t,y,s=curve(n,v)
        if len(t)<100:continue
        subsets=[]
        if v==3:subsets=[np.argsort(t)] if np.ptp(t)<500 else np.array_split(np.argsort(t),min(4,len(t)//200)or 1)
        else:
            for j in [t<9000,t>=9000]:
                if sum(j)>=100:subsets.append(np.where(j)[0])
        for h in subsets:
            d=t[h],y[h],s[h]
            z=peaks(*d,r.P,r.E)
            for k,smooth in [(2,1),(3,3)]:
                q=fit(d,r.P,r.E,*z[:,0],k,smooth)
                if q['ok'] and not q['bound'] and q['coverage']>=3 and q['se']<.01 and min(q['loss1'],q['loss2'])>3*q['noise']:
                    yield [n,k,'O'+str(v),q['t'],q['n'],q['sep'],q['se']]
def solve(g,cut,floor):
    T=g.t.values;y=g.gap.values-.5;sig=np.hypot(g.se.values,floor)
    t=(T-8000)/365.25
    j=np.ones(len(t),bool) if not cut else (g.src.values!='Tlate')
    def pred(z,k=0):
        X=np.stack([t**i for i in range(k+1)],1) if k else np.stack([np.cos(t*2*np.pi/z),np.sin(t*2*np.pi/z)],1)
        v=np.linalg.lstsq(X[j]/sig[j,None],y[j]/sig[j],rcond=None)[0]
        return X@v,v
    def cost(z):return np.sum((((pred(z)[0]-y)/sig)[j])**2)
    U=np.geomspace(7,400,700)
    c=np.array([cost(u)for u in U])
    i=c.argmin()
    best=minimize_scalar(cost,bounds=(U[max(0,i-1)],U[min(len(U)-1,i+1)]),method='bounded')
    p,v=pred(best.x);p1,_=pred(best.x,1);p2,_=pred(best.x,2)
    keep=c<best.fun+4
    if not any(keep):keep[i]=True
    return [cut,floor,sum(j),best.x,U[keep].min(),U[keep].max(),np.linalg.norm(v),*v,best.fun,np.sum((((p1-y)/sig)[j])**2),np.sum((((p2-y)/sig)[j])**2),p[-1]+.5,p1[-1]+.5,p2[-1]+.5,g.gap.iloc[-1]]
def run():
    a=pd.read_csv('gdsplit.csv',index_col=0)
    time=pd.read_csv('gdtime.csv');b=[]
    for n,r in a[~a.index.duplicated()].head(16).iterrows():b.extend(individual(n,r))
    for r in time[(time.ap==0)&time.good].itertuples():b.append([r.name,r.shape,'T'+r.key,r.time,r.n,r.gap,r.se])
    q=pd.DataFrame(b,columns='name k src t n gap se'.split()).sort_values(['name','k','t'])
    q.to_csv('gdpoints.csv',index=False,float_format='%.8g')
    rows=[]
    for (n,k),g in q.groupby(['name','k']):
        for cut in [False,True]:
            if cut and g.src.iloc[-1]!='Tlate':continue
            if len(g)-cut<4:continue
            for floor in [.0015,.003]:
                rows.append([n,k,*solve(g,cut,floor)])
    h=pd.DataFrame(rows,columns='name k omit floor n best low high amp ec es cost linear quadratic guess line parabola actual'.split())
    h.to_csv('gdjoint.csv',index=False,float_format='%.8g')
    print(h[(h.k==2)&(h.floor==.0015)&~h.omit][['name','n','best','low','high','cost','linear','quadratic']].round(3).to_string(index=False))
if __name__=='__main__':run()
