"""Simultaneous local period and curvature estimation on each Galactic I-band series."""
from stars import cat,raw,load,extra,np,pd,njit,Path,os
import sys
W=Path(os.environ['W'])
@njit(cache=True)
def sweep(x,start,count,P,E):
    results=np.zeros((len(P),10))
    for j in range(len(P)):
        d=x[start[j]:start[j]+count[j]]
        use=(d['m']>9000)&(d['m']<25000)&(d['s']>0)&(d['s']<=300)
        a=d[use]
        if len(a)<85: continue
        t=a['t']*1.e-5
        T=np.ptp(t)
        if T<800:continue
        tt=(t-t.min())*(2/T)-1.
        z=a['m']*.001
        y=z-np.median(z)
        s=a['s']*.001
        sig=np.median(s)
        w=1./(1.+(s/sig)**2)
        bound=max(4*sig,1.8*np.sort(np.abs(y))[int(.9*len(t))])
        y=np.maximum(-bound,np.minimum(bound,y))
        phase=((t-E[j])/P[j])%1.
        pars=np.zeros(2)
        n=len(t)
        X=np.empty((n,13))
        wt=w.copy()
        for i in range(4):
            u=2*np.pi*(phase-pars[0]*tt-pars[1]*tt*tt)
            X[:,0]=1.
            cc=np.cos(u);ss=np.sin(u)
            X[:,1]=cc;X[:,2]=ss
            for h in range(2,7):
                X[:,2*h-1]=cc*X[:,2*h-3]-ss*X[:,2*h-2]
                X[:,2*h]=cc*X[:,2*h-2]+ss*X[:,2*h-3]
            B=X.T*wt
            cov=np.linalg.inv(B@X+np.eye(13)*.01)
            coeff=cov@(B@y)
            model=X@coeff
            res=y-model
            sc=max(sig*.65,np.median(np.abs(res))*1.4826)
            if i==0:
                if np.hypot(coeff[3],coeff[4])<sc*.44:break
                first=sc
            deriv=np.zeros(n)
            for h in range(1,7):
                deriv+=2*np.pi*h*(X[:,2*h]*coeff[2*h-1]-X[:,2*h-1]*coeff[2*h])
            L=np.empty((n,2))
            L[:,0]=tt*deriv;L[:,1]=tt*tt*deriv
            H=L-X@(cov@(B@L))
            Z=H.T*wt
            normal=Z@H
            C=np.linalg.inv(normal+np.eye(2)*.00001)
            step=C@(Z@res)
            if i==3:
                results[j]=np.array([float(n),T,t.mean(),first,sc,np.hypot(coeff[3],coeff[4]),pars[0],pars[1],np.sqrt(C[1,1]*np.mean(wt))*sc,step[1]])
            pars+=np.maximum(-.06,np.minimum(.06,step))
            wt=w*np.minimum(1.,2.8*sc/(np.abs(res)+1.e-9))
            if i==0 and abs(step[1])<.005:break
    return results
def run(f,v):
    q=load(f,v);q=q[(q.band=='I')&(q.n>=85)&(q.maximum-q.minimum>=800)].set_index('name').join(cat(f))
    d=q[(q.P>=.15)&(q.P<2)&(q.A>.06)&q.E.notna()].copy()
    print(f,v,len(d),d.n.sum(),flush=True)
    x=raw(f,v);g=[]
    for k in range(0,len(d),10000):
        b=d.iloc[k:k+10000]
        arr=sweep(x,b.start.values,b.n.values,b.P.values,b.E.values)
        g.append(pd.DataFrame(arr,index=b.index,columns='kept T time before after amp linear quad error step'.split()))
        if k%50000==0:print(k,flush=True)
    b=pd.concat(g).join(d[['P','E','I','A','B']])
    b=b[b.kept>0].copy()
    b['rate']=8*b.quad*b.P**2/b['T']**2*86400*365.25
    b['score']=abs(b.quad)/np.hypot(.001,b.error)
    b['err_rate']=b.rate*b.error/b.quad
    b.sort_values('score',ascending=False).to_csv(W/f'{f}{v}.csv',float_format='%.11g')
    c=b[(abs(b.step)<.002)&(b.amp>2*b.after)&(b.score>5)].nlargest(300,'score')
    c=c.join(extra(f,set(c.index)))
    c.to_csv(f'{f}{v}_top.csv',float_format='%.11g')
    print(c[['P','rate','quad','score','type','remark']].head(12).to_string())
    pd.DataFrame([[f,v,len(d),d.n.sum(),len(b),len(c)]],columns='region era tried input_rows iterated published'.split()).to_csv(f'{f}{v}_log.csv',index=False)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
