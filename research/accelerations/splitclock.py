"""Two-minimum timing survey of OGLE-IV. Candidate generation, no detection probabilities."""
from common import *
from numba import njit
def delta(x):return (x+.5)%1-.5
@njit(cache=True)
def peaks(t,m,s,p,e):
    # weighted 200 bin profiles with multiwidth filters. Time-order does not enter.
    y=np.median(m)
    noise=max(np.median(s),.004)
    a=np.zeros(200);w=np.zeros(200);b=np.zeros(200)
    cap=max(.2,12*noise,1.2*(np.quantile(m,.98)-y))
    for i in range(len(t)):
        k=int(np.rint(((t[i]-e)/p)*200))%200
        v=2./(1+(s[i]/noise)**2)
        x=min(cap,max(-cap,m[i]-y))
        a[k]+=v*x;w[k]+=v;b[k]+=v*x*x
    out=np.zeros((2,6));first=0.
    for z in range(2):
        score=-1.
        for i in range(200):
            h=(i+100)%200-100
            if (z==0 and abs(h)>26) or (z==1 and abs(h)<48):continue
            A=B=C=0.
            for j in range(13):
                f=(i+j)%200
                A+=a[f];B+=w[f];C+=b[f]
                if j>0:
                    f=(i+200-j)%200
                    A+=a[f];B+=w[f];C+=b[f]
                if B<5 or j not in (2,4,7,12):continue
                g=A/(B**.5*noise)
                if g>score:
                    score=g
                    out[z,0]=i/200. if z else h/200.
                    out[z,1]=(j+.5)/200.
                    out[z,2]=A/B
                    out[z,3]=g
                    out[z,4]=B
                    out[z,5]=max(0.,C/B-(A/B)**2)**.5/noise
    return out
def scan():
    a=catalog()
    rows=[];n=0;total=0;sz=0
    for r in a[a.subtype=='NC'].itertuples():
        t,y,s=series(r.Index);n+=1;total+=len(t)
        if not np.isfinite(r.P+r.E) or r.P<=0:continue
        i=t.searchsorted(7400);j=t.searchsorted(9000)
        if min(i,len(t)-j)<90:continue
        v=np.array([peaks(t[:i],y[:i],s[:i],r.P,r.E),peaks(t[j:],y[j:],s[j:],r.P,r.E)])
        sz+=i+len(t)-j
        np1,nq=np.diff(v[:,:,0],axis=0)[0]
        d=nq-np1
        precision=np.linalg.norm(v[:,:,1]/np.maximum(1,v[:,:,3]))
        rows.append([r.Index,i,len(t)-j,np1,nq,d,abs(d)/(precision+.002),v[:,:,3].min(),v[:,:,2].min(),v[:,:,4].min(),v[:,:,5].max(),*v[:,:,0].ravel()])
    b=pd.DataFrame(rows,columns='name n0 n1 dp dq diff rank weak shallow count scatter p0 q0 p1 q1'.split()).set_index('name')
    b.sort_values('rank',ascending=False).to_csv(C/'split.csv',float_format='%.9g')
    print(n,total,len(b),sz,flush=True)
    print(b.join(a).groupby('note').size().sort_values(ascending=False).head(10),flush=True)
if __name__=='__main__':scan()
