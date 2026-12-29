"""Forward-apply the Kepler TCE windows to independent observations, without retiming."""
from epoch import *
from scipy.stats import rankdata
def readings(source):
    f=C/('g'+str(source))
    d=pd.read_csv(f,sep='\t',comment='#',dtype=str).iloc[2:].apply(pd.to_numeric,errors='coerce')
    d['bk']=d.TimeG+364.5
    return d.dropna(subset=['bk','Gmag'])
def get_eph(r):
    k=pd.read_csv('alerts.csv')
    x=k[(k.kepid==r.k1)&(abs(k.tce_period/r.p1-1)<.0002)]
    x=x.sort_values('tce_depth',ascending=False).iloc[:2]
    h,e,p=x.tce_duration.to_numpy()/24,x.tce_time0bk.to_numpy(),x.tce_period.to_numpy()
    if len(x)==1:
        return p[0],e[0],h[0],e[0]+p[0]/2,h[0]
    # Keep the phase difference frozen, propagate with a shared clock.
    return p[0],e[0],h[0],e[1],h[1]
def delta(t,p,e):return (t-e+p/2)%p-p/2
def test(t,y,eph):
    p,e,h,e2,h2=eph
    a=delta(t,p,e)
    b=delta(t,p,e2)
    # A symmetric, two-notch statistic independent of measured depth ratio
    # rewards either eclipse and uses both measured durations.
    def mat(q):
        u=delta(a,p,q*p)
        v=delta(b,p,q*p)
        return np.maximum(np.exp(-.5*(u/(h*.3))**2),np.exp(-.5*(v/(h2*.3))**2))
    x=mat(0)
    n=5000
    dot=[]
    for u in np.array_split(np.arange(n)/n,20):
        dot.append(mat(u[:,None]))
    X=np.vstack(dot)
    z=np.column_stack([y,rankdata(y),np.where(y==y.max(),np.median(y),y)])
    z-=z.mean(axis=0)
    k=X@z
    tail=(k>=k[0]-1.e-9).sum(axis=0)
    return a,b,x,[round(np.corrcoef(x,y)[0,1],5),*tail]
def main():
    rows=[];points=[];ztf=[];st=[]
    v=pd.read_csv('sources.csv')
    for r in collect().query('period>0').itertuples():
        d=readings(r.source)
        eph=get_eph(r)
        p,e,h,e2,h2=eph
        for sub,s in [('finite',d),('clean',d[(d.GrVFlag==0)&(d.noisyFlag==0)])]:
            t,y=s.bk.values,s.Gmag.values
            a,b,x,ans=test(t,y,eph)
            inside=(abs(a)<h/2)|(abs(b)<h2/2)
            top=inside[np.argsort(-y)]
            rows.append([r.k1,r.source,sub,r.period,*eph,len(t),sum(inside),*top[:4],*ans])
            if sub=='clean':
                for i,rr in enumerate(s.itertuples()):
                    points.append([r.k1,r.source,rr.bk,rr.Gmag,rr.FG,rr.e_FG,rr.BPmag,rr.RPmag,rr.NG,a[i],b[i],x[i],inside[i]])
        if ('ztf'+str(r.k1)) not in set(v.file):continue
        z=pd.read_csv(C/('ztf'+str(r.k1)))
        for oid,ss in z.groupby('oid'):
            t0=ss[(ss.catflags==0)&(ss.magerr>0)&(ss.magerr<.20)].dropna(subset=['hjd','mag'])
            sep=3600*np.hypot((ss.ra.mean()-r.ra)*np.cos(np.radians(r.dec)),ss.dec.mean()-r.dec)
            if len(t0)<12:
                ztf.append([r.k1,str(oid),ss.filtercode.iloc[0],sep,len(ss),len(t0)]+[np.nan]*7)
                continue
            t,y=t0.hjd.values-2454833,t0.mag.values
            a,b,x,ans=test(t,y,eph)
            j=(abs(a)<h/2)|(abs(b)<h2/2)
            ztf.append([r.k1,str(oid),ss.filtercode.iloc[0],sep,len(ss),len(t0),sum(j),np.mean(y[j])-np.median(y[~j]) if j.any() else np.nan,len(np.unique(np.floor(t[j]))),*ans])
            for u in range(50):
                ix=(((t-e)/p)%1*50).astype(int)==u
                if any(ix):st.append([r.k1,str(oid),int(u),(u+.5)/50,ix.sum(),np.median(y[ix]),np.median(y)])
    for f,data,cols in [('gaia',rows,'k1 source sample Gaia_days K_days BKJD H BKJD2 H2 n inside top1 top2 top3 top4 r shift rank_shift delete_shift'),
         ('visits',points,'k1 source bkjd G flux err BP RP NG d1 d2 template within'),
         ('ztf',ztf,'k1 oid filter sep raw n inside mean_loss_mag nights r shift rank_shift delete_shift'),('ztf_fold',st,'k1 oid bin phase n mag baseline')]:
        a=pd.DataFrame(data,columns=cols.split())
        a.to_csv(f+'.csv',index=False,float_format='%.11g')
        if f=='gaia':print(a.query('sample=="clean"').drop(columns=['source','sample','BKJD','H','BKJD2','H2']).round(4).to_string(index=False))
        if f=='ztf':print(a.round(3).to_string(index=False,max_rows=8))
if __name__=='__main__':main()
