"""Is a loss consistent with occultation of the bright source or the LP600 neighbor?"""
from audit import *
from astropy.wcs import WCS
from scipy.ndimage import shift
from scipy.stats import median_abs_deviation as mad
import warnings
warnings.filterwarnings('ignore',message='All-NaN slice')
def clocks():
    a={row.kepler_name[-1]:(row.koi_period,row.koi_time0bk,row.koi_duration/24,row.koi_depth) for row in pd.read_csv('known.csv').itertuples()}
    a.update({row.signal:(row.days,row.epoch,row.hours/24,row.depth) for row in signals().itertuples()})
    return a
def read(f):
    with fits.open(f) as h:
        d=h[1].data
        t=d['TIME'].astype(float)
        pix=d['FLUX'].astype(float)
        a=h[2].data&2>0
        wcs=WCS(h[2].header)
        m=wcs.pixel_scale_matrix*3600
        dp=np.linalg.solve(m,1.83*np.array([np.sin(np.radians(137)),np.cos(np.radians(137))]))
        q=h[0].header['QUARTER']
        j=(d['QUALITY']==0)&np.isfinite(t)&np.all(np.isfinite(pix[:,a]),axis=1)
        im=np.nan_to_num(np.nanmedian(pix[j],axis=0))
        p=np.maximum(im-np.median(np.sort(im.flatten())[:5]),0.)
        p/=p[a].sum()
        # Two approximations to the unknown instrumental pixel response.
        alts=[np.clip(shift(p,dp[::-1],order=i,mode='grid-constant'),0,None) for i in (1,3)]
        return q,t[j],pix[j][:,a]*1.e6/im[a].sum(),p[a],[x[a]/x[a].sum() for x in alts],dp
def windows(t,y,mask,centers,H):
    for epoch in centers:
        s=slice(*np.searchsorted(t,[epoch-H*1.75,epoch+H*1.75]))
        u=t[s]-epoch
        core=(abs(u)<H/2)&mask[s]
        out=(abs(u)>H*.75)&mask[s]
        if core.sum()<.45*H/.020433 or min((out&(u<0)).sum(),(out&(u>0)).sum())<3:continue
        w=u[out]-np.mean(u[out])
        # Linear out-of-transit prediction evaluated at actual core mean time
        weights=1/len(w)+w*(np.mean(u[core])-np.mean(u[out]))/(w@w)
        yield epoch,weights@y[s][out]-np.mean(y[s][core],axis=0), weights@weights+1/core.sum()
def avoid(t,obj):
    p,e,h,_=obj
    return np.abs((t-e+p/2)%p-p/2)>h*.85
def solve(tpf):
    objs=clocks()
    rng=np.random.default_rng(2842)
    rows=[]; geometry=[]; tests={}
    for f in tpf:
        q,t,y,p,alts,dp=read(f)
        print(q,end=' ',flush=True)
        geometry.append([q,len(t),len(p),*dp])
        # Fit on sums and contrasts. Never train on in-window differences.
        off=np.logical_and.reduce([avoid(t,v) for v in objs.values()])
        for label,(period,t0,H,depth) in objs.items():
            mask=np.logical_and.reduce([avoid(t,v)for n,v in objs.items()if n!=label])
            epochs=t0+period*np.arange(-20,260)
            on=list(windows(t,y,mask,epochs,H))
            if not on:continue
            noise=list(windows(t,y,off,np.arange(t.min(),t.max(),H*.67),H))
            nr=np.array([z/np.sqrt(v) for e,z,v in noise])
            z=np.max(np.abs(nr-np.median(nr,axis=0))/mad(nr,axis=0,scale='normal'),axis=1)
            C=np.atleast_2d(np.cov(nr[z<5].T))
            C=.82*C+.18*np.diag(C.diagonal())
            indices=rng.integers(len(nr),size=(5000,len(on)))
            for alt,method in zip(alts,['linear','cubic']):
                # Contrast is zero on primary and unity on secondary, units of summed loss.
                X=np.stack([p,alt-p],axis=1)
                wc=np.linalg.solve(C,X)
                w=np.linalg.solve(X.T@wc,wc.T)[1]
                ratio=(w@nr.T)
                for i,(epoch,loss,v) in enumerate(on):
                    rows.append([label,q,method,epoch,loss.sum(),loss@w,np.sqrt(v*w@C@w),len(noise)])
                    null=nr[indices[:,i]]*np.sqrt(v)
                    tests.setdefault((label,method),[]).append((null.sum(axis=1),ratio[indices[:,i]]*np.sqrt(v)))
    print()
    df=pd.DataFrame(rows,columns=['signal','q','kernel','BKJD','sum_ppm','toward_ppm','formal','off'])
    df.to_csv('differences.csv',index=False,float_format='%.9g')
    pd.DataFrame(geometry,columns=['q','n','pixels','dx','dy']).to_csv('projection.csv',index=False,float_format='%.8g')
    out=[]
    for (key,method),g in df.groupby(['signal','kernel']):
        a,b=np.array(tests[key,method]).mean(axis=0)
        total=g.sum_ppm.mean()
        sec=g.toward_ppm.mean()
        # A strong common-mode residual can correlate with the neighbor contrast.
        dep=objs[key][-1]
        out.append([key,method,len(g),total,sec,b.std(),sec-total,(b-a).std(),(abs(b)>=abs(sec)).mean(),(abs(b-a)>=abs(sec-total)).mean(),
                  (b<dep/2).mean(),(b>=-dep/2).mean(),g.groupby('q').toward_ppm.apply(lambda x:(g.toward_ppm.sum()-x.sum())/(len(g)-len(x))).min(),g.groupby('q').toward_ppm.apply(lambda x:(g.toward_ppm.sum()-x.sum())/(len(g)-len(x))).max()])
    r=pd.DataFrame(out,columns=['signal','kernel','n','aperture','contrast','se_primary','res_neighbor','se_neighbor','tail_primary','tail_neighbor','class_primary','class_neighbor','loo_min','loo_max'])
    r.to_csv('location.csv',index=False,float_format='%.8g')
    print(r.round(3).to_string(index=False))
if __name__=='__main__':
    fs=[root/n for n in pd.read_csv('sources.csv').query('use=="pixels"').file] if Path('sources.csv').exists() else sorted(root.glob('*.gz'))
    solve(fs)
