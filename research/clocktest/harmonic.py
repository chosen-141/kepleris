"""Independent estimates of phase using individual orders, including higher even modes.
Allow each Fourier coefficient, not just the normalization, to change in every bin."""
from timing import *
from concurrent.futures import ProcessPoolExecutor
def single(nr):
    n,r=nr
    f=X/(n+'.harm')
    if f.exists():return
    t,m,s=read(n)
    if len(t)<200:return
    j=(abs(m-np.median(m))<1.5)&(s<3*np.median(s)+.008)
    t,m,s=t[j],m[j],s[j]
    K=8;P=r.P
    D=basis(((t-r.E)/P)%1,K)
    w=1/(1+(s/np.median(s))**2)
    y=m-np.median(m)
    g=np.floor((t-7400)/182.625)
    rows=[]
    for b in np.unique(g):
        a=g==b
        if sum(a)<55:continue
        A=D[a];B=A.T*w[a]
        op=np.linalg.solve(B@A+.00001*np.eye(2*K+1),B)
        c=op@y[a];u=y[a]-A@c
        for h in [1,2,3,4,6]:
            amp=np.hypot(c[h],c[h+K])
            G=(c[h]*op[h+K]-c[h+K]*op[h])/(amp**2*2*np.pi*h)
            se=max(np.linalg.norm(G*s[a]),np.linalg.norm(G*u))
            phase=np.arctan2(c[h+K],c[h])/(2*np.pi*h)
            rows.append([n,h,b,t[a].min(),t[a].mean(),t[a].max(),sum(a),phase,se,amp,wave(t[a],r).mean(),quad(t[a],r).mean()])
    d=pd.DataFrame(rows,columns='name h block start day stop count phase unc amp pred secular'.split())
    d.to_csv(f,index=False,float_format='%.12g')
def load(n,r):
    a=pd.read_csv(X/(n+'.harm'))
    d=a[(a.unc*a.h<.05)&(a.amp>.003)].copy()
    d['half']=-1
    d['error']=d.unc*r.P*86400
    d['observed']=d.groupby('h').phase.transform(lambda s:np.unwrap(s,period=1/a.loc[s.index[0],'h']))*r.P*86400
    return d
def main():
    q=pd.read_csv(X/'solutions.csv',index_col=0)
    items=[(n,r)for n,r in q.iterrows()if (X/(n+'-I.gz')).exists()]
    with ProcessPoolExecutor(2)as pool:list(pool.map(single,items,chunksize=5))
    rows=[]
    for n,r in items:
        d=load(n,r)
        if n.endswith('200302'):d.to_csv('harmonics.csv',index=False,float_format='%.9g')
        for h,g in d.groupby('h'):
            x=score(g,r,6,3)
            if x:rows.append([n,h,x['early'],x['late'],x['line'],x['orbit'],x['reverse']])
    d=pd.DataFrame(rows,columns='name h early late line orbit reverse'.split())
    d.to_csv(X/'check.csv',index=False)
    for i in [2,4,6]:d[d.h==i].to_csv('order%d.csv'%i,index=False,float_format='%.8g')
    print(d.groupby('h').size())
if __name__=='__main__':main()
