"""Epoch-wise shifts of early I-band templates. All shifts and errors are seconds."""
from fetch import read,X,np,pd,Path
import sys
from scipy.optimize import minimize_scalar
def wave(t,r):
    m=((np.asarray(t)-r.tau)/r.P2+.5)%1*2*np.pi-np.pi
    E=m+.85*r.e*np.sign(np.sin(m))
    for j in range(14):E-=(E-r.e*np.sin(E)-m)/(1-r.e*np.cos(E))
    w=np.deg2rad(r.omega)
    return -r.a*(695700/299792.458)*((np.cos(E)-r.e)*np.sin(w)+np.sqrt(1-r.e*r.e)*np.sin(E)*np.cos(w))
def quad(t,r):
    return 0*t if not np.isfinite(r.drift) else .5e-10*r.drift*((t-r.epoch)/r.Pin)**2*86400
def basis(u,K):
    z=np.exp(2j*np.pi*np.outer(u,np.arange(1,K+1)))
    return np.column_stack([u*0+1,z.real,z.imag])
def template(u,y,w,K=10):
    D=basis(u,K)
    wt=w
    for i in range(3):
        A=D.T*wt
        beta=np.linalg.solve(A@D+.01*np.eye(D.shape[1]),A@y)
        e=y-D@beta
        wt=w*np.minimum(1.,4.2*np.median(abs(e))/(abs(e)+1.e-8))
    grid=np.arange(4097)/4096
    z=np.zeros(2049,dtype=complex)
    z[0]=beta[0];z[1:K+1]=(beta[1:K+1]-1j*beta[K+1:])/2
    v=np.fft.irfft(z,n=4096)*4096
    return np.r_[v,v[0]]
def measure(p,y,s,w,v,limit=.14):
    def proj(p):
        u=(p%1)*4096
        i=u.astype(int)%4096
        return v[i]+(u-i)*(v[i+1]-v[i])
    yy=y-y@w/w.sum()
    def loss(h,full=False):
        x=proj(p-h);x=x-x@w/w.sum()
        a=np.clip(x@(yy*w)/(x@(x*w)+1.e-10),0.,3.)
        res=yy-a*x
        if full:return a,res
        return (res*w)@res
    grid=np.linspace(-limit,limit,15)
    k=np.argmin([loss(h) for h in grid])
    h=minimize_scalar(loss,bounds=(grid[max(0,k-1)],grid[min(14,k+1)]),method='bounded',options=dict(xatol=2e-6)).x
    a,res=loss(h,True)
    g=(proj(p-h+.0001)-proj(p-h-.0001))*a/.0002
    J=np.column_stack([p*0+1,proj(p-h),g])
    B=J.T*w
    L=(np.linalg.pinv(B@J)@B)[2]
    sigma=max(np.linalg.norm(s*L),np.linalg.norm(L*res))
    return h,a,np.std(res),sigma
def bins(n,r,binwidth=91.3125,K=10,half=-1,phase=None):
    t,m,e=read(n)
    ok=(e<3*np.median(e)+.008)&(abs(m-np.median(m))<1.5)
    t,m,e=t[ok],m[ok],e[ok]
    if (t<7400).sum()<120:return []
    p=((t-r.epoch)/r.Pin)%1
    w=1/(1+(e/np.median(e))**2)
    y=m-np.median(m)
    train=t<7400
    v=template(p[train],y[train],w[train],K)
    # Initial stationary template, reject only large photometric outliers.
    err=y-np.interp(p,np.arange(4097)/4096,v)
    good=abs(err)<max(.12,10*np.median(abs(err[train])))
    if half!=-1:good&=(np.cos(2*np.pi*p)*(-1)**half>=0)
    group=np.floor((t-7400)/binwidth)
    pred=wave(t,r)
    secular=quad(t,r)
    rows=[]
    for j in np.unique(group):
        a=(group==j)&good
        if a.sum()<20:continue
        h,amp,scatter,sigma=measure(p[a],y[a],e[a],w[a],v)
        if not np.isfinite(h+sigma) or not .1<amp<2.9 or sigma<=0 or abs(h)>=.139:continue
        rows.append([n,half,j,t[a].min(),t[a].mean(),t[a].max(),a.sum(),h*r.Pin*86400,sigma*r.Pin*86400,amp,scatter,pred[a].mean(),secular[a].mean()])
    return rows
cols='name half block start day stop count observed error scale rms pred secular'.split()
def score(d,r,ne=8,nl=6):
    t=d.day.values
    y=d.observed.values
    err=d.error.values
    a=d.stop.values<7400
    b=d.start.values>=8800
    middle=(d.start.values>=7400)&(d.stop.values<8800)
    if sum(a)<ne or sum(b)<nl:return
    w=1/(err[a]**2+np.median(err[a])**2)
    Z=np.column_stack([np.ones(len(t)),(t-6500)/1000])
    B=Z[a].T*w
    op=Z@np.linalg.solve(B@Z[a],B)
    observed=y-op@y[a]
    q=d.pred.values;pred=q-op@q[a]
    s=d.secular.values;sec=s-op@s[a]
    out=dict(name=d.name.iloc[0],half=d.half.iloc[0],group=r['list'],P2=r.P2,sP2=r.sP2,extra=np.isfinite(r.drift),early=sum(a),late=sum(b),n=d['count'].sum(),noise=np.median(err[b]),signal=np.std(q[b]))
    for label,res in [('line',observed),('orbit',observed-pred-sec),('reverse',observed+pred-sec),('light',observed-pred)]:
        out[label]=np.median(abs(res[b]));out['rms_'+label]=np.mean(res[b]**2)**.5
        out['mid_'+label]=np.median(abs(res[middle])) if sum(middle) else np.nan
        out['train_'+label]=np.median(abs(res[a]))
    return out
def run():
    src=pd.read_csv(X/'solutions.csv',index_col=0)
    tag=sys.argv[1];rows=[];scores=[]
    targets=list(src.index)
    if tag=='bd':targets=['OGLE-BLG-ECL-200302']
    for i,n in enumerate(targets):
        if not (X/(n+'-I.gz')).exists():continue
        r=src.loc[n]
        for h in ([-1,0,1] if tag=='bd' else [-1]):
            b=bins(n,r,half=h)
            rows+=b
            x=score(pd.DataFrame(b,columns=cols),r) if len(b) else None
            if x:scores.append(x)
        if i%50==0:print(i,len(rows),len(scores),flush=True)
    d=pd.DataFrame(rows,columns=cols)
    d.to_csv('brown.csv' if tag=='bd' else X/(tag+'_epochs.csv'),index=False,float_format='%.10g')
    q=pd.DataFrame(scores)
    q.to_csv('brown_score.csv' if tag=='bd' else X/(tag+'_scores.csv'),index=False,float_format='%.10g')
    if len(q):
        print(q.iloc[:3,:16].round(2).to_string(index=False))
        for key,g in q.groupby(['group','extra']):
            print(key,len(g),sum(g.orbit<g.line),g[['line','orbit','reverse','train_line','train_orbit','train_reverse']].median().round(2).to_dict())
if __name__=='__main__':run()
