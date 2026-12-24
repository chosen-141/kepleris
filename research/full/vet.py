"""Apply the same filter and event tests to leading positive and inverted fits."""
from search import *
from astropy.timeseries import BoxLeastSquares
from scipy.stats import binomtest
root=Path(sys.argv[1])
d=pd.read_csv(root/'koi.csv',low_memory=False)
tce=pd.read_csv(root/'tce.csv',low_memory=False)
systems=pd.read_csv(out/'systems.csv')
df=pd.read_csv(out/'peaks.csv')
rows=[]
for direction in (1,-1):
    for r in df[df.sign==direction].nlargest(5,'ratio').itertuples():
        k=r.kic
        files=[root/f for f in systems.file if int(f[4:13])==k]
        kois=d[d.kepid==k]
        tcs=tce[tce.kepid==k]
        for window in [.7,1.5,3.]:
            t,y,a,q,s=clean(files,kois,window)
            # Same ephemeris, three detrendings. Independent of box implementation.
            n=np.rint((t-r.epoch)/r.period)
            dt=(t-r.epoch)-n*r.period
            h=r.hours/24
            inner=abs(dt)<h/2
            outer=(abs(dt)>h*.8)&(abs(dt)<1.8*h)
            vals=[]
            for cycle in np.unique(n[inner]):
                u=(n==cycle)&inner
                b=(n==cycle)&outer
                if u.sum()<max(2,.45*h/step) or min((b&(dt<0)).sum(),(b&(dt>0)).sum())<2:continue
                delta=[]
                for z in (y,a):
                    v=np.polyfit(dt[b],z[b],1)
                    delta.append(direction*np.mean(np.polyval(v,dt[u])-z[u]))
                vals.append([cycle,*delta])
            v=np.array(vals)
            vv=v[:,1]
            # Astropy BLS local frequency refinement, chosen on the same data.
            grid=r.period*(1+np.linspace(-1.5,1.5,81)*h/np.ptp(t))
            bl=BoxLeastSquares(t,direction*y).power(grid,h,oversample=12)
            j=bl.power.argmax()
            ep=abs((bl.transit_time[j]-r.epoch+r.period/2)%r.period-r.period/2)
            rows.append([k,direction,r.period,r.epoch,r.hours,r.ratio,window,len(v),vv.mean(),vv.std(ddof=1)/np.sqrt(len(v)),v[:,2].mean(),np.mean(vv>0),np.median(vv),vv.sum()-vv.max(),bl.period[j],bl.depth[j],ep*24,min(abs(kois.koi_period/r.period-1)),min(abs(tcs.tce_period/r.period-1)) if len(tcs) else np.nan])
v=pd.DataFrame(rows,columns='kic sign period epoch hours original_ratio window_d events depth sem sap support median sum_without_best bls_days bls_depth epoch_offset_h nearest_koi_fraction nearest_tce_fraction'.split())
v.to_csv(out/'checks.csv',index=False,float_format='%.10g')
print(v[v.window_d==1.5].round(3).to_string(index=False))
