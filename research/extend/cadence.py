"""Exploratory forecast controls. Can early evidence select when to extrapolate?"""
from predict import shape,fit,pd,np,W
from stars import curve
from curvature import seed
from glob import glob

def models(r,t,m,s,u,initial):
    coef=[]
    for z0 in ([initial[0],0],initial):
        linear=not len(coef)
        f,(x,p,model,e,_,w)=fit(t,m,s,r.P,r.E,z0,fixed=linear)
        j=f['a'];k=f['b']
        h=(u-f['time'])/f['scale']
        ph=(u-r.E)/r.P-j*h
        X=shape((p-j*x-k*x**2)%1)
        beta=np.linalg.lstsq(X*np.sqrt(w[:,None]),np.sqrt(w)*m,rcond=None)[0]
        coef.append((f,shape((ph-k*h*h)%1)@beta))
    # Keep only the phase correction at the end, freeze at the mean rate.
    modes=[coef[0][1],coef[1][1],shape((ph-k)%1)@beta,shape((ph-k*(2*h-1))%1)@beta]
    return modes,coef[0][0],coef[1][0]

def run():
    a=pd.concat([pd.read_csv(p) for p in sorted(glob('future_*.csv'))])
    ranked=pd.read_csv(W/'ranked.csv',index_col=0)
    rows=[]
    for i,n in enumerate(a.name):
        r=ranked.loc[n]; t,m,s=curve(n,4)
        j=t<9400;late=~j&(s<3*np.median(s[j])+.01)
        u,y=t[late],m[late];t,m,s=t[j],m[j],s[j]
        modes,lin,q=models(r,t,m,s,u,[r.linear,r.quad])
        err=[np.median(abs(y-x)) for x in modes]
        # Start with a grid of early frequencies, independent of the curvature estimate.
        z=seed(t,m,s,r.P,r.E,1.6)
        independent,_,_=models(r,t,m,s,u,z)
        late_err=[np.median(abs(y-x)) for x in independent[:2]]
        a0=t<np.quantile(t,.72)
        val=[np.nan]*4;rate=np.nan
        if min(sum(a0),sum(~a0))>=24 and np.ptp(t[a0])>500:
            inp=t[a0],m[a0],s[a0]
            modes2,_,q2=models(r,*inp,t[~a0],seed(*inp,r.P,r.E,1.6))
            val=[np.median(abs(m[~a0]-x)) for x in modes2];rate=q2['rate']
        rows.append([n,lin['mad'],q['mad'],q['rate'],q['se'],q['b'],q['scale'],rate,*err,*late_err,*val])
        if i%300==0:print(i,flush=True)
    d=pd.DataFrame(rows,columns='name mad0 mad1 rate se b scale first linear quad frozen tangent grid0 grid1 cv0 cv1 cv2 cv3'.split())
    for k in range(0,len(d),500):d.iloc[k:k+500].to_csv(f'trials_{k//500}.csv',index=False,float_format='%.7g')
if __name__=='__main__':run()
