"""Predict TESS/Gaia variability from the 2024 reconstruction and independent OGLE updates."""
from validate import *
from independent import light
def check(n,t,y,phase,v,ap,M=None):
    u=np.arange(4097)/4096
    y=(y-y.mean(0))
    x=np.interp(phase%1,u,v)
    x=x-x.mean()
    R=x@y/np.linalg.norm(x)/np.linalg.norm(y,axis=0)
    if M is not None:
        k=x@M['M']/(x@x)
        a,b=M['x'].ravel(),M['y'].ravel()
        w=np.maximum(k,0)*(np.hypot(a,b)<42)
        xy=[np.hypot(a,b)[np.argmax(k)],np.hypot(w@a,w@b)/max(1.e-10,w.sum())]
        off=np.r_[-np.arange(1,51),np.arange(1,51)]*.031
    else:
        xy=[np.nan,np.nan];off=np.r_[-np.arange(1,51),np.arange(1,51)]*.001
    D=np.interp((phase[:,None]+(t-t.mean())[:,None]*off)%1,u,v)
    D-=D.mean(0)
    rr=(D.T@y[:,0])/np.linalg.norm(D,axis=0)/np.linalg.norm(y[:,0])
    return [len(t),t.mean(),*R,sum(rr>=R[0]),*xy]
def run():
    rows=[];N=pd.read_csv('follow_near.csv',dtype={'id':str})
    U=pd.read_csv('stress.csv',index_col=0)
    ids=pd.read_csv('deep.csv').name
    for n,P,clock in models():
        if n not in set(ids):continue
        t,y,s,p,w=design(n,'I',clock)
        a=t<7400
        v=template(p[a],light(y[a]),w[a],8)
        r=U.loc[n]
        pairs=[]
        for f in sorted((X/'follow').glob('G'+n[-6:]+'-s*.npz')):
            M=dict(np.load(f))
            pairs.append([f.stem.split('-')[1],M['t'],M['Y'],M])
        for x in N[N.name==n].itertuples():
            f=X/(x.id+'-epoch')
            if x.sep>.7 or not f.exists():continue
            q=pd.read_csv(f,dtype={'source_id':str});assert (q.source_id==x.id).all()
            for k in ['g','bp','rp']:
                z=q['g_transit_flux' if k=='g' else k+'_flux'].values
                d=q['g_transit_time' if k=='g' else k+'_obs_time'].values+5197.5-67.184/86400
                ok=np.isfinite(z+d)&(z>0)&~(q['variability_flag_'+k+'_reject'].eq(True)|q.rejected_by_photometry.eq(True)).values
                if ok.sum()>=12:pairs.append([k,d[ok],np.tile((1-z[ok]/np.median(z[ok]))[:,None],(1,4)),None])
        for band,t,Y,M in pairs:
            delay=(r['last']+(t-r.day2)*(r['last']-r['first'])/(r.day2-r.day1))/(P*86400)
            for label,q in [('old',clock(t)),('recent',clock(t)-delay)]:
                if label=='recent' and np.mean(t)<9600:continue
                rows.append([n,band,label,*check(n,t,Y,q,v,0,M)])
    a=pd.DataFrame(rows,columns='name band clock n day corr wide few many offsets_better peak centre'.split())
    a.to_csv('forced.csv',index=False,float_format='%.8g')
    print(a[a.clock=='recent'].round(3).to_string(index=False))
    print(a[a.band.isin(['g','bp','rp'])][['name','band','n','corr','offsets_better']].round(3).to_string(index=False))
if __name__=='__main__':run()
