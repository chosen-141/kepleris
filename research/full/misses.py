"""Forced photometry of three missed signals. Never scored as blind recoveries."""
from search import *
root=Path(sys.argv[1])
d=pd.read_csv(root/'koi.csv',low_memory=False)
systems=pd.read_csv(out/'systems.csv')
test=pd.read_csv(out/'combined2.csv')
rows=[]
for r in test[~test.also_epoch].itertuples():
    k=r.kic
    files=[root/f for f in systems.file if int(f[4:13])==k]
    kois=d[d.kepid==k]
    obj=kois[kois.kepler_name==r.name].iloc[0]
    for window in [.6,1.5]:
        t,y,a,q,s=clean(files,kois[kois.kepler_name!=r.name],window,True)
        h=obj.koi_duration/24
        period=obj.koi_period
        for phase in [0,.5]:
            center=obj.koi_time0bk+period*phase
            n=np.rint((t-center)/period)
            dt=t-center-n*period
            z=[]
            for j in np.unique(n):
                m=(abs(dt)<1.7*h)&(n==j)
                x=dt[m]/h
                if min((x<-.72).sum(),(x>.72).sum(),(abs(x)<.45).sum())<2:continue
                template=np.clip((.5-abs(x))/.2,0,1)
                b=np.linalg.lstsq(np.column_stack([np.ones_like(x),x,-template]),np.c_[y[m],a[m]],rcond=None)[0]
                z.append([j,q[m][0],*b[-1]])
            arr=np.array(z)
            v=arr[:,2]
            quart=np.array([v[arr[:,1]==j].mean() for j in np.unique(arr[:,1])])
            rows.append([r.name,window,phase,obj.koi_depth,len(v),v.mean(),v.std(ddof=1)/np.sqrt(len(v)),arr[:,3].mean(),len(quart),quart.mean(),quart.std(ddof=1)/np.sqrt(len(quart))])
result=pd.DataFrame(rows,columns='name window phase koi_depth events depth se sap quarters quarterly qse'.split())
result.to_csv(out/'misses.csv',index=False,float_format='%.7g')
print(result.round(3).to_string(index=False))
