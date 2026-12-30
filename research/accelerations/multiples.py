"""Disentangle two waveform profiles. Test on the final I data without changing phase."""
from pairs import *
from secondary import near
def rows():
    a=pd.read_csv('waveforms.csv')
    ok=a[(a.lateextra_sn>3)&(a.latewave_sn>5)&(a.lateextra_worst>0)]
    return ok[(ok.lateodd_sn>5)&(ok.lateodd_worst>0)&(ok.lateextra_blocks>3)&(ok.lateodd_blocks>3)&((ok['3Iodd_sn']>3)|(ok['4Vodd_sn']>3))&~ok.text].sort_values('lateodd_sn',ascending=False)
def verify(r):
    v=r['name'];R=catalog().loc[v];tr=dataset(v,'train',r.f)
    b,_=fit(tr,r.f)
    t,y,w,N=dataset(v,'late',r.f)
    X=basis(t-7300,r.f/2,np.arange(1,13))
    P=np.arange(512)/512
    m=basis(P,1,np.arange(1,13))@b
    i=m.argmax();phase=P[i];second=P[(m-2*np.ptp(m)*(abs(delta(P,phase))<.31)).argmax()]
    x=delta((t-7300)*r.f/2,phase);y-=N@np.linalg.lstsq(N*np.sqrt(w[:,None]),np.sqrt(w)*y,rcond=1e-8)[0]
    center=delta(second,phase)%1
    bins=np.arange(48)/48.
    counts=[sum(abs(delta(x,z))<1/96) for z in bins]
    med=np.array([np.median(y[abs(delta(x,z))<1/96]) if k else np.nan for z,k in zip(bins,counts)])
    # estimate relative depths in two prespecified core windows vs adjacent shoulders
    info={}
    for k,c in enumerate([0,center]):
        a=abs(delta(x,c))
        j=a<.04;h=(a>.14)&(a<.21)
        if sum(j)<3 or sum(h)<3:continue
        info['core'+str(k+1)]=np.median(y[j])-np.median(y[h])
        info['n'+str(k+1)]=sum(j)
    raw=dataset(v,'late',r.f)
    high=score(raw,r.f,b,[0,1,2,12,13,14])
    c=near(v,120)
    dmin=c.dist.min() if len(c)else np.nan
    # Include aliases of other binaries within two arcminutes at daily and sidereal cadence.
    if len(c):
        H=np.arange(1.,13.)/c.P.to_numpy()[:,None]
        dif=np.array([abs(r.f-abs(H+day*alias)) for alias in [1.,1.0027379] for day in range(-3,4)])
        nearmin=dif.min()
    else:nearmin=np.nan
    meta=dict(name=v,ra=R.ra,dec=R.dec,primary=R.P,trialP=r.trial,ref=7300+phase*r.trial,second=center,**info,
              shape_scale=high[0],shape_sn=high[1],shape_blocks=high[2],shape_worst=high[3],closest=dmin,alias=nearmin,
              first=t.min(),last=t.max(),late_n=len(t))
    # Compare secondary phases using late residuals after a carrier-only fit
    P0=np.arange(96)/96
    pred=basis(P0+phase,1,np.arange(1,13))@b
    return meta,dict(pred=pred,med=med,counts=counts)
if __name__=='__main__':
    data=[];traces={}
    for _,r in rows().iterrows():
        m,b=verify(r);data.append(m);traces[m['name']]=b
    a=pd.DataFrame(data);a.to_csv('secondaries.csv',index=False,float_format='%.10g')
    pd.DataFrame([dict(name=k,phase=i/96,early=x,late=b['med'][i//2] if i%2==0 else np.nan,
                  n=b['counts'][i//2] if i%2==0 else 0) for k,b in traces.items() for i,x in enumerate(b['pred'])]).to_csv('profiles.csv',index=False,float_format='%.8g')
    print(a['name primary trialP second core1 core2 shape_sn shape_blocks closest alias'.split()].round(5).to_string(index=False))
