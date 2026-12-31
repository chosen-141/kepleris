"""Frequency scan for recurrent delays in high-cadence Magellanic Cloud binaries."""
from common import catalog,series,merged
from fetch import np,pd,X
from numba import njit
@njit(cache=True)
def phases(t,y,e,P,E,length):
    k=np.argsort(t); t=t[k];y=y[k];e=e[k]
    mid=np.median(y)
    s=np.median(e)
    u=np.floor((t-100.)/length)
    out=np.zeros((len(t)//25+1,7))
    i=0;j=0
    D=np.empty((len(t),7))
    w=np.empty(len(t))
    for l in range(len(t)):
        ang=2*np.pi*(t[l]-E)/P
        D[l,0]=1
        for h in range(1,4):
            D[l,h]=np.cos(ang*h)
            D[l,h+3]=np.sin(ang*h)
        w[l]=1/(1+(e[l]/s)**2) if abs(y[l]-mid)<1.5 and e[l]<3*s+.01 else 0.
    while i<len(t):
        b=i+1
        while b<len(t) and u[b]==u[i]:b+=1
        if np.sum(w[i:b]>0)>=25:
            A=D[i:b];Y=y[i:b]-mid
            B=A.T*w[i:b]
            H=np.linalg.solve(B@A+.0001*np.eye(7),B)
            c=H@Y;r=Y-A@c;am=np.hypot(c[2],c[5])
            if am>.01:
                g=(c[2]*H[5]-c[5]*H[2])/(4*np.pi*am**2)
                err=np.sqrt(max(np.sum((g*r)**2)*(b-i)/(b-i-7),np.sum((g*e[i:b])**2)))
                out[j]=np.array([np.mean(t[i:b]),np.arctan2(c[5],c[2])/(4*np.pi),err,am,float(b-i),np.min(t[i:b]),np.max(t[i:b])])
                j+=1
        i=b
    return out[:j]
def scan(t,y,s):
    T=np.ptp(t)
    grid=np.arange(2.0/T,1./500,1/T/16)
    if len(grid)<2:return
    x=(t-t.mean())/T
    w=1./np.hypot(s,np.median(s)*.5+.0008)
    H=np.column_stack([w,x*w])
    q=np.linalg.qr(H)[0]
    z=y*w-q@(q.T@(y*w))
    a=2*np.pi*x[:,None]*(T*grid)
    R=np.concatenate([np.cos(a),np.sin(a)],axis=1)*w[:,None]
    R-=q@(q.T@R)
    B=np.stack(np.split(R,2,axis=1),axis=2).transpose(1,0,2)
    Q=np.linalg.qr(B)[0];l=np.sum((Q.transpose(0,2,1)@z)**2,axis=1)
    ix=l.argmax();f=grid[ix]
    beta=np.linalg.lstsq(B[ix],z,rcond=None)[0]
    return [1/f,np.linalg.norm(beta),l[ix]/(z@z),np.sqrt(l[ix]/2),np.sqrt((z@z-l[ix])/(len(t)-4)),len(t),T]
if __name__=='__main__':
    rows=[];counts=[];all_ph=[]
    for field in ['smc','lmc']:
        d=merged('4');d=d[d.index.str.contains(field.upper())]
        d=d[(d.band=='I')&(d.n>=800)&(d.P>=.15)&(d.P<6)&(d.D1>.065)&(d.D2>.015)&d.E.notna()]
        d=d[~d.index.duplicated()]
        used=npts=0
        print(field,len(d),flush=True)
        for idx,(n,r) in enumerate(d.iterrows()):
            data=series(n,'4I')
            if len(data[0])<700:continue
            a=phases(*data,r.P,r.E,182.625)
            npts+=len(data[0])
            a=a[a[:,2]<.025]
            if len(a)<14 or np.ptp(a[:,0])<3300:continue
            used+=1
            t,y,s=a[:,:3].T
            y=np.unwrap(y,period=.5)
            result=scan(t,y,s)
            if result is None:continue
            rows.append([n,r.P,r.E,r.I,r.subtype,*result,r.ra,r.dec,r.note])
            if result[2]>.4:all_ph.extend([[n,*j]for j in a])
            if idx%2000==0:print(idx,used,flush=True)
        counts.append([field,len(d),npts,used])
    q=pd.DataFrame(rows,columns='name P E I type period amp r2 score residual bins span ra dec note'.split())
    q['rank']=q.score/np.maximum(1.,q.residual)
    q=q.sort_values('rank',ascending=False)
    pd.DataFrame(counts,columns='field targets measurements searched'.split()).to_csv('cloud_log.csv',index=False)
    q.to_csv(X/'cloud.csv',index=False)
    q.head(150).to_csv('cloud_rank.csv',index=False,float_format='%.9g')
    print(q.head(14).round(4).to_string(index=False))
