"""Apply the earlier geometric models without changing orbital parameters to Gaia DR3."""
from pathlib import Path
import os,numpy as np,pandas as pd
from disks import visible,get
from blgmodel import data
W=Path(os.environ['W'])
def models(name):
    if 'BLG' in name:
        a=pd.read_csv('../next/blgmodel.csv')
        tag=name[-6:];a=a[a.tag==int(tag)]
        t,p,y,s,c=data(tag)
        for k in ['prior','all','fixed']:
            q=a[a['mode']==k].iloc[0]
            z=q['b a e w U i R A B quad'.split()].to_numpy(float)
            j=(c<=1)&((t<8400) if k=='prior' else True)
            yield ('early' if k=='prior' else 'all',k=='fixed',z,q.ratio,q.limb,t,p,y,s,c,j,.007)
    else:
        n=name[5]+name[-5:]
        a=pd.read_csv('../next/disks.csv')
        t,p,y,s,c=get(n)
        for q in a[(a.name==n)&(a.variant=='default')].itertuples():
            z=np.array([q.b,q.a,q.e,q.w,q.U,q.i,q.sumR,q.A,q.B,q.curve])
            j=(c<2)&((t<9000) if q.stage=='early' else True)
            yield q.stage,q.fixed>0,z,q.ratio,q.limb,t,p,y,np.maximum(s,.004),c,j,.010
def baseline(p):
    return np.column_stack([np.cos(4*np.pi*p),np.sin(4*np.pi*p),np.cos(2*np.pi*p),np.sin(2*np.pi*p)])
def predictor(n):
    for stage,fixed,z,ratio,limb,t,p,y,s,c,j,floor in models(n):
        w=1/np.hypot(floor,s[j]);D=np.column_stack([c==0,c==1,baseline(p)])[j]
        err=y[j]-visible(t[j],p[j],z,ratio,limb)
        b=np.linalg.lstsq(w[:,None]*D,w*err,rcond=None)[0][2:]
        def pred(u,a):
            return visible(u,a,z,ratio,limb)+baseline(a)@b
        yield stage,fixed,z[4],pred
def score(t,y,g,ref):
    idx=np.unique(np.floor(t/2),return_inverse=True)[1]
    def prediction(j):
        x=g[j]-g[j].mean()
        slope=max(0.,x@y[j]/max(x@x,1.e-12))
        return y[j].mean()+slope*(g-g[j].mean()),slope
    h,amp=prediction(idx>=0)
    cv=np.zeros(len(t));dummy=cv.copy()
    for k in np.unique(idx):
        cv[idx==k]=prediction(idx!=k)[0][idx==k]
        dummy[idx==k]=y[idx!=k].mean()
    rms=lambda r:np.mean(r*r)**.5
    return [len(t),len(set(idx)),amp,np.corrcoef(y,g)[0,1],rms(y-cv),rms(y-dummy),rms(y-h)],cv
def run():
    from common import catalog
    papers=pd.read_csv('neighbours.csv',dtype={'id':str}).sort_values('sep').drop_duplicates('name')
    scores=[];preds=[]
    for r in papers.itertuples():
        f=W/(r.id+'-epoch')
        if not f.exists() or r.sep>.8:continue
        n=r.name
        if 'BLG' in n:E,P=10001.4847,1.6273819
        else:
            a=catalog().loc[n];E,P=a.E,a.P
        raw=pd.read_csv(f,dtype={'source_id':str})
        assert (raw.source_id==r.id).all()
        for stage,fixed,U,pred in predictor(n):
            for band in ['g','bp','rp']:
                t=raw['g_transit_time' if band=='g' else band+'_obs_time'].values+5197.5-67.184/86400.
                y=raw['g_transit_flux' if band=='g' else band+'_flux'].values
                k=np.isfinite(t+y)&(y>0)&(~raw['variability_flag_'+band+'_reject'].eq(True).values)&(~raw.rejected_by_photometry.eq(True).values)
                if k.sum()<12:continue
                t=t[k];y=1-y[k]/np.median(y[k])
                p=((t-E)/P)%1
                g=pred(t,p)
                row,cross=score(t,y,g,None)
                scores.append([n,r.id,band,stage,fixed,U,*row])
                if band=='g':
                    for ti,pi,yi,gi,ci in zip(t,p,y,g,cross):preds.append([n,stage,fixed,ti,pi,yi,gi,ci])
    q=pd.DataFrame(scores,columns='name id band stage fixed U n blocks scale corr cv_rms constant fit_rms'.split())
    q.to_csv('gaia_scores.csv',index=False,float_format='%.10g')
    pd.DataFrame(preds,columns='name stage fixed t phase loss model held_out'.split()).to_csv('gaia_predictions.csv',index=False,float_format='%.10g')
    print(q[q.band=='g'].round(5).to_string(index=False))
if __name__=='__main__':run()
