"""Compare each LOS against the two clocks, with aperture and pipeline products."""
from compare import *
from astropy.io import fits
from scipy.ndimage import median_filter
def extract(f):
    with fits.open(C/f) as h:
        d=h[1].data
        keep=(d['SAP_QUALITY']==0)&np.isfinite(d['TIME']+d['SAP_FLUX']+d['PDCSAP_FLUX'])
        t=d['TIME'][keep].astype(float)
        curves=[]
        for field in ('PDCSAP_FLUX','SAP_FLUX'):
            y=d[field][keep].astype(float)
            curves.append((y/median_filter(y,79)-1)*1e6)
        return h[0].header['KEPLERID'],h[0].header['QUARTER'],t,*curves
def contrast(t,y,p,e,H):
    z=[]
    for j in range(int(np.floor((t[0]-e)/p)),int(np.ceil((t[-1]-e)/p))+1):
        c=e+j*p
        u=slice(*np.searchsorted(t,[c-H*1.55,c+H*1.55]))
        x=t[u]-c
        m=abs(x)<H/2;l=x<-H*.76;r=x>H*.76
        if m.sum()<max(1,H*18) or min(l.sum(),r.sum())<1:continue
        b=(x[m].mean()-x[l].mean())/(x[r].mean()-x[l].mean())
        z.append([j,c,(1-b)*y[u][l].mean()+b*y[u][r].mean()-y[u][m].mean()])
    return np.array(z).reshape(-1,3)
def profile(t,y,p):
    # One-cycle robust phase profile. Hold out a whole quarter in prediction checks.
    phase=(t%p)/p
    n=80
    j=np.minimum(79,(phase*n).astype(int))
    a=pd.DataFrame({'y':y,'j':j}).groupby('j').y.median().reindex(np.arange(n))
    if a.count()<15:return np.zeros(n)
    return a.interpolate(limit_direction='both').to_numpy()
def main():
    z={};results=[];events=[];obs=[];pred=[];fold=[];box=[]
    ref=pd.read_csv('locations.csv')
    files=pd.read_csv('sources.csv').query('kind=="Kepler"')
    cat=collect()
    for f in files.file:
        k,q,t,x,s=extract(f)
        r=next(r for r in ref.itertuples()if k in [r.k1,r.k2])
        p,e,h,e2,h2=get_eph(r)
        if r.k1==5308419:h=h2=.075
        g=cat[cat.k1==r.k1]
        alt=float(g.period.iloc[0]) if len(g) else np.nan
        obs.append([f,k,q,len(t),t.min(),t.max()])
        for key,y in [('PDC',x),('SAP',s)]:
            z.setdefault((k,key),[]).append([q,t,y,p,e,h,e2,h2,alt])
            for a,b,c in [('primary',e,h),('other',e2,h2)]:
                arr=contrast(t,y,p,b,c)
                for j,tc,v in arr:events.append([k,key,q,a,j,tc,v])
    for (k,key),frames in z.items():
        q,t,y,p,e,h,e2,h2,alt=frames[0]
        t=np.concatenate([f[1] for f in frames]);y=np.concatenate([f[2]for f in frames])
        for label,ep,width in [('primary',e,h),('other',e2,h2)]:
            for i in range(80):
                lo,hi=(i-40)/20,(i-39)/20
                phase=delta(t,p,ep)/width
                ix=(phase>=lo)&(phase<hi)
                if any(ix):fold.append([k,key,label,(lo+hi)/2,ix.sum(),np.median(y[ix]),np.mean(y[ix])])
        for lab,period in [('K',p),('G',alt)]:
            if not np.isfinite(period):continue
            for a in frames:
                if len(frames)<2:break
                q1,u,v=a[:3]
                others=[f for f in frames if f[0]!=q1]
                if not others:continue
                prof=profile(np.concatenate([f[1]for f in others]),np.concatenate([f[2]for f in others]),period)
                forecast=np.interp((u/period)%1,(np.arange(80)+.5)/80,prof,period=1)
                m=np.abs(delta(u,p,e))<h/2
                n=np.abs(delta(u,p,e2))<h2/2
                pred.append([k,key,lab,q1,len(u),np.corrcoef(v,forecast)[0,1],1-np.mean((v-forecast)**2)/np.mean(v**2),np.median(forecast[m|n]) if any(m|n) else np.nan])
        # Enforce a second period test using the same fixed-duration window with free phase on either clock
        for lab,period in [('K',p),('G',alt)]:
            if not np.isfinite(period):continue
            nbin=3000
            a=(t/period%1*nbin).astype(int)
            half=max(1,round(h/period/2*nbin))
            def sums(weights):
                z=np.bincount(a,weights=weights,minlength=nbin)
                u=np.r_[0,np.cumsum(np.r_[z[-half:],z,z[:half]])]
                return u[2*half:2*half+nbin]-u[:nbin]
            mv=sums(None);sv=sums(y-np.median(y))
            beta=np.where(mv>0,-sv/np.maximum(1,mv),-np.inf)
            score=beta*np.sqrt(np.maximum(0,mv))
            ix=np.argmax(score)
            box.append([k,key,lab,period,h,mv[ix],ix/nbin,beta[ix],score[ix]])
    d=pd.DataFrame(events,columns='kic kind q eclipse cycle bk loss'.split())
    for (k,key,a),m in d.groupby(['kic','kind','eclipse']):
        for group,f in [('all',m)]+[(str(q),f) for q,f in m.groupby('q')]:
            results.append([k,key,a,group,len(f),f.loss.mean(),f.loss.sem(),f.loss.median(),(f.loss>0).sum()])
    for f,data,cols in [('photometry',obs,'file kic quarter n start end'),('depths',results,'kic kind eclipse q n loss_ppm sem median positive'),('fold',fold,'kic kind eclipse widths n median mean'),('holdout',pred,'kic kind clock q n r reduction median_predicted_in'),('blind',box,'kic kind clock days duration n phase loss score')]:
        pd.DataFrame(data,columns=cols.split()).to_csv(f+'.csv',index=False,float_format='%.10g')
    print(pd.read_csv('depths.csv').query('kind=="PDC" and q=="all"').round(2).to_string(index=False))
if __name__=='__main__':main()
