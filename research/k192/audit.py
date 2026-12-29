"""Evaluate the Kepler-192 clocks against public survey catalogs and basic transit geometry."""
from fetch import *
import pandas as pd, numpy as np
import sys
from astropy.io import fits
from astropy.constants import R_earth,R_sun,au,M_sun,M_earth
def signals():
    return pd.read_csv('../newplanets/fits192.csv').query('fit=="profile"').sort_values('signal').reset_index(drop=True)
def scan(cache):
    ko=pd.read_csv(cache/'koi.csv',low_memory=False)
    tc=pd.read_csv(cache/'tce.csv',low_memory=False)
    import io
    eb=pd.read_csv(io.StringIO((cache/'variables').read_text().split('#Table')[1]),skiprows=1,comment='#',sep='\t',dtype=str).iloc[2:]
    ps=pd.read_csv(cache/'ps')
    toi=pd.read_csv(cache/'toi')
    st=pd.read_csv(cache/'stellar',low_memory=False)
    kp=ko.query('kepid==9146018')[['kepler_name','koi_period','koi_time0bk','koi_duration','koi_depth','koi_prad','koi_srad','koi_smass']]
    print(kp.to_string(index=False))
    kp.to_csv('known.csv',index=False)
    def cn(d,field):return pd.to_numeric(d[field],errors='coerce').to_numpy()
    frames=[('KOI',ko,'kepoi_name','koi_period','koi_time0bk','ra','dec',0),('TCE',tc,'kepid','tce_period','tce_time0bk','ra','dec',0),
            ('Kirk',eb,'KIC','Per','BJD0','_RA','_DE',54833),
            ('NASA PS',ps,'pl_name','pl_orbper','pl_tranmid','ra','dec',2454833),
            ('TOI',toi,'toi','pl_orbper',None,'ra','dec',0),('DR25 targets',st,'kepid',None,None,'ra','dec',0)]
    signals0=signals()
    data=[];near=[];out=[]
    for n,d,idcol,pcol,ecol,rcol,dcol,off in frames:
        RA,DE=cn(d,rcol),cn(d,dcol)
        # Great-circle distance for the distant electronic/optical search.
        h=np.sin(np.radians(DE-45.592869)/2)**2+np.cos(np.radians(DE))*np.cos(np.radians(45.592869))*np.sin(np.radians(RA-287.91791)/2)**2
        dist=np.degrees(2*np.arcsin(np.minimum(1,np.sqrt(h))))*3600
        for j in np.argsort(dist)[:10]:
            if dist[j]>600:break
            near.append([n,d.iloc[j][idcol],RA[j],DE[j],dist[j],d.iloc[j][pcol] if pcol else None])
        if not pcol:continue
        p=cn(d,pcol);epoch=cn(d,ecol)-off if ecol else p*0+np.nan
        for c in signals0.itertuples():
            trial=c.epoch+c.days*np.arange(44);trial=trial[(trial>=131)&(trial<1592)]
            close=np.abs(p-c.days)<.002*c.days
            for mult in [.25,1/3,.5,2/3,1,1.5,2,3,4]:
                delta=np.abs(p-mult*c.days)
                ok=np.where((delta<.002*c.days*mult)&np.isfinite(epoch))[0]
                if not len(ok):continue
                dx=(trial[None,:]-epoch[ok,None]+p[ok,None]/2)%p[ok,None]-p[ok,None]/2
                hits=(np.abs(dx)<c.hours/48).sum(1)
                middle=np.argmin(np.abs(trial-850))
                for k,j in enumerate(ok):
                    if hits[k]>3 or dist[j]<3600 or (mult==1 and delta[j]<.02):
                        data.append([c.signal,n,str(d.iloc[j][idcol]).strip(),dist[j],mult,p[j],epoch[j],dx[k,middle],hits[k],len(trial)])
            out.append([c.signal,n,len(d),sum(dist<120),sum(close),sum(close&(dist<3600))])
    df=pd.DataFrame(data,columns=['signal','catalog','key','sep_arcsec','multiple','period','epoch','delta_mid_d','in_window','n_trial'])
    df.sort_values('in_window',ascending=False).to_csv('clock_matches.csv',index=False,float_format='%.10g')
    pd.DataFrame(out,columns=['signal','catalog','rows','within_120s','within_0p2pct','within_0p2pct_and_1deg']).to_csv('totals.csv',index=False)
    pd.DataFrame(near,columns=['catalog','key','ra','dec','sep_arcsec','period']).to_csv('neighbors.csv',index=False,float_format='%.10g')
    print(df.nlargest(6,'in_window').to_string(index=False))
    print(pd.DataFrame(near).sort_values(4).head(13))
    rows=[]
    for c in signals0.itertuples():
        for m,r in [(1.028,1.007),(.94,.94)]:
            ratio=np.sqrt(c.depth/1e6)
            radius=ratio*r*(R_sun/R_earth).value
            major=m**(1/3)*(c.days/365.25)**(2/3)
            dur=c.days*24/np.pi*np.arcsin((R_sun/au).value*r*(1+ratio)/major)
            rows.append([c.signal,m,r,c.days,c.depth,c.hours,major,ratio,radius,dur,c.hours/dur])
    z=pd.DataFrame(rows,columns=['signal','assumed_mass_sun','assumed_radius_sun','days','depth_ppm','fit_hours','a_au','ratio','radius_earth','max_circular_hours','duration_ratio'])
    print(z.round(5).to_string(index=False))
    z.to_csv('conditional.csv',index=False,float_format='%.9g')
if __name__=='__main__':scan(Path(sys.argv[1]))
