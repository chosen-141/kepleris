"""Fit one local timing offset per quarter or sector, preserving cycle numbering."""
from orbit import *
from kepleris.validation.focus import good,relative
import importlib.util
spec=importlib.util.spec_from_file_location('ind_check',out.parent/'independent'/'check.py')
check=importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)
def segments():
    t,q,y,a=np.load(root/'residual.npy').T
    for j in np.unique(q):
        yield 'K',int(j),t[q==j],y[q==j],.02043365
    for fn in pd.read_csv(out.parent/'independent'/'inputs.csv').filename:
        with fits.open(root.parent/'independent'/fn) as h:
            d=h[1].data
            m=good(d)
            t=d['TIME'][m]
            y=relative(d['PDCSAP_FLUX'][m])*1e6
            z=check.phasefit(t,y)[0][8][1]
            yield 'T',h[0].header['SECTOR'],t+2167,z,2/1440
grid=np.arange(-36,36.25,.25)/1440
rows=[]
for mission,seg,t,y,cad in segments():
    for duration,order in [(2.56,2),(2.56,1),(2.8,2),(2.3,2)]:
        w=duration/24
        ab=np.zeros_like(grid);bb=np.zeros_like(grid)
        ids=[]
        for j in np.unique(np.rint((t-t0)/P)):
            dt=t-t0-j*P
            m=abs(dt)<.185
            x=dt[m];v=y[m]
            if min(sum(x<-.083),sum(x>.083),sum(abs(x)<.05))<(3 if mission=='K' else 25):continue
            # Project both signal and template off per-event polynomial space.
            Q=np.linalg.qr(np.vander(x/np.ptp(x),order+1))[0]
            vv=v-Q@(Q.T@v)
            u=x[:,None]-grid
            template=sum(np.clip((.5-abs(u+offset*cad)/w)/.2,0,1) for offset in np.arange(-5,6)/11)/11
            template-=Q@(Q.T@template)
            ab-=vv@template
            bb+=(template**2).sum(0)
            ids.append(j)
        if not ids:continue
        k=np.argmax(ab/np.sqrt(bb))
        rows.append([mission,seg,duration,order,len(ids),np.mean(ids),1440*grid[k],ab[k]/bb[k]])
tab=pd.DataFrame(rows,columns='mission segment duration order events cycle oc_min depth'.split())
tab.to_csv(out/'timings.csv',index=False,float_format='%.10g')
rng=np.random.default_rng(331)
fits_out=[]
def fitline(x,y,w):
    xmean=np.sum(w*x,axis=-1)/np.sum(w,axis=-1)
    dx=x-np.expand_dims(xmean,-1)
    beta=np.sum(w*dx*y,axis=-1)/np.sum(w*dx**2,axis=-1)
    return np.sum(w*y,axis=-1)/np.sum(w,axis=-1)-beta*xmean,beta
for (duration,order),d in tab.groupby(['duration','order']):
    for variant in ['K','both','equal']:
        df=d[d.mission=='K'] if variant=='K' else d
        x,y=df.cycle.values,df.oc_min.values/1440
        w=np.ones_like(x) if variant=='equal' else df.events.values.astype(float)
        epoch,beta=fitline(x,y,w)
        residual=(y-epoch-beta*x)*1440
        idx=np.hstack([rng.choice(np.where(df.mission.values==mission)[0],(10000,len(part))) for mission,part in df.groupby('mission')])
        e,b=fitline(x[idx],y[idx],w[idx])
        fits_out.append([duration,order,variant,len(df),df.events.sum(),t0+epoch,P+beta,*np.percentile(t0+e,[2.5,97.5]),*np.percentile(P+b,[2.5,97.5]),np.sqrt(np.average(residual**2,weights=w))])
res=pd.DataFrame(fits_out,columns='hours baseline_order sample segments events bkjd period epoch_low epoch_high period_low period_high rms_min'.split())
res.to_csv(out/'ephemeris.csv',index=False,float_format='%.11f')
print(res.to_string(index=False,float_format=lambda x:'%.9f'%x))
