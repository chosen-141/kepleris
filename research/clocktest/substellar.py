"""A period-independent range test and shape diagnostics for BLG-200302."""
from independent import read,X,curve,light,wave,np,pd
from timing import measure,template
from scipy.optimize import linprog,brentq
N='OGLE-BLG-ECL-200302'
def alltimes():
    r=pd.read_csv(X/'solutions.csv',index_col=0).loc[N]
    t,m,e=read(N)
    u,y,s=curve(N,3)
    t=np.r_[u,t];m=np.r_[y,m];e=np.r_[s,e]
    period=r.P*86400
    a=(e<.05)&(abs(m-np.median(m))<1.5)
    t,m,e=t[a],m[a],e[a]
    p=((t-r.E)/r.P)%1
    w=1/(1+(e/np.median(e))**2)
    flux=light(m)
    rows=[]
    for k in [6,12,18]:
        base=t>5200
        v=template(p[base],flux[base],w[base],k)
        for length in [91.3125,182.625,365.25]:
            g=np.floor((t-50)/length)
            for j in sorted(set(g)):
                b=g==j
                for h in [-1,0,1]:
                    z=b if h<0 else b&(np.cos(2*np.pi*p)*(-1)**h>=0)
                    if z.sum()<15:continue
                    q,amp,sc,se=measure(p[z],flux[z],e[z],w[z],v,.08)
                    rows.append([k,length,j,h,t[z].mean(),z.sum(),q*period,amp,sc,se*period,wave(t[z],r).mean()])
    a=pd.DataFrame(rows,columns='K width bin half day count delay scale scatter err pred'.split())
    a.to_csv('delay.csv',index=False,float_format='%.9g')
    return a,r
def minimum(t,y,degree):
    X0=np.vander((t-6500)/4000,degree+1)
    A=np.vstack([X0,-X0])
    res=linprog(np.r_[np.zeros(degree+1),1.],np.column_stack([A,-np.ones(len(A))]),np.r_[y,-y],bounds=(None,None))
    assert res.success
    return res.fun
def chord(t,y):
    z=(t[1]-t[0])/(t[2]-t[0])
    return y[1]-(1-z)*y[0]-z*y[2]
def run():
    a,r=alltimes()
    rng=np.random.default_rng(197)
    rows=[];base=[]
    for (K,width),d in a.groupby(['K','width']):
        d=d[d.err<70]
        q=d.pivot(index='bin',columns='half',values=['day','delay','err','pred']).dropna()
        t=q.day[[0,1]].mean(axis=1).values
        y=q.delay[[0,1]].mean(axis=1).values
        z=q.delay[0].values-q.delay[1].values
        pred=q.pred[[0,1]].mean(axis=1).values
        err=np.hypot(q.err[0].values,q.err[1].values)/2
        if K==12 and width==182.625:
            pd.DataFrame(dict(day=t,observed=y,half_difference=z/2,error=err,model=pred)).to_csv('paired.csv',index=False,float_format='%.9g')
        # Take the intersection of bins for all summaries. Equal weight per time interval.
        for label,Y in [('both',y),('full',q.delay[-1].values),('first',q.delay[0].values),('second',q.delay[1].values)]:
            tt=t if label=='both' else q.day[{'full':-1,'first':0,'second':1}[label]].values
            pp=pred if label=='both' else q.pred[{'full':-1,'first':0,'second':1}[label]].values
            for windows in ['early','late','long']:
                mask={'early':[(2100,4900),(5400,6900),(8000,9000)],'late':[(5300,6400),(8200,9000),(9700,10600)],'long':[(2100,4500),(5800,7200),(9800,10600)]}[windows]
                g=[np.where((tt>=lo)&(tt<hi))[0]for lo,hi in mask]
                if not all(len(j)>0 for j in g):continue
                u,v,w=[[vec[j].mean() for j in g] for vec in [tt,Y,pp]]
                c=chord(u,v)
                draws=[rng.choice(j,(len(j),3000),replace=True)for j in g]
                ts,ys=[[vec[j].mean(0) for j in draws]for vec in [tt,Y]]
                low,high=np.quantile(chord(ts,ys),[.025,.975])
                rows.append([K,width,label,windows,*[len(j)for j in g],*u,*v,c,chord(u,w),low,high])
        for key,j in [('IV',t>=5200),('III+IV',t>0)]:
            for deg in [1,2]:
                val=minimum(t[j],y[j],deg)
                base.append([K,width,key,deg,sum(j),val,minimum(t[j],(y-pred)[j],deg)])
    d=pd.DataFrame(rows,columns='K width method windows n1 n2 n3 t1 t2 t3 y1 y2 y3 chord predicted lo hi'.split())
    d.to_csv('chords.csv',index=False,float_format='%.8g')
    f=pd.DataFrame(base,columns='K width era degree n min_scale after_fixed'.split())
    f.to_csv('bounds.csv',index=False,float_format='%.8g')
    print(d.query("K==12 and width==182.625").iloc[:,[2,3,4,5,6,-4,-3,-2,-1]].round(2).to_string(index=False))
    print(f.groupby(['era','degree']).min_scale.agg(['min','max']))
    print(d.groupby(['windows','method']).chord.agg(['min','max']).round(1))
if __name__=='__main__':run()
