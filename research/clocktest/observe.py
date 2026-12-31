"""Illustrative UTC windows near opposite quadratures, from a southern observatory."""
import numpy as np,pandas as pd,warnings
from astropy.coordinates import EarthLocation,SkyCoord,AltAz,get_sun,get_body
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
iers.conf.auto_download=False
iers.conf.auto_max_age=None
site=EarthLocation.from_geodetic(-70.404*u.deg,-24.627*u.deg,2635*u.m)
d=pd.read_csv('fields.csv',index_col=0)
g=pd.read_csv('cloud_models.csv').query("model=='cycle'").set_index('name')
rows=[]
for year,month in [(2027,1),(2028,1),(2029,1),(2030,1),(2027,10)]:
    t=Time(f'{year}-{month:02}-01 00:00:00',scale='utc',location=site)+np.arange(0,31*1440,15)*u.min
    sec=AltAz(obstime=t,location=site)
    ix=get_sun(t).transform_to(sec).alt.deg<-18
    t=t[ix];sec=AltAz(obstime=t,location=site)
    moon=get_body('moon',t,location=site).transform_to(sec)
    for n in g.index:
        if n.endswith('03437'):
            if year!=2027:continue
        elif month!=1 or n[-5:] not in ('20642','05057','02828'):continue
        f=d.loc[n];r=g.loc[n]
        coord=SkyCoord(f.ra_deg*u.deg,f.dec_deg*u.deg)
        app=coord.transform_to(sec)
        alt=app.alt.deg
        sep=app.separation(moon).deg
        x=(t+t.light_travel_time(coord,kind='heliocentric')).jd-2450000
        phi=2*np.pi*(x-6500)/r['T']
        corr=r.const+r.slope*(x-6500)/3652.5+r.cos*np.cos(phi)+r.sin*np.sin(phi)
        phase=((x-r.E)/r.P-corr)%1
        used=[]
        for desired in [.25,.75,.25,.75]:
            valid=(alt>32)&(sep>45)
            for i in used:valid&=abs(t.jd-t.jd[i])>1.
            score=abs(phase-desired)+.0008*(55-alt)
            if n.endswith('03437'):score+=.005*abs(t.jd-Time(f'{year}-{month:02}-15').jd)
            if not valid.any():continue
            i=np.argmin(np.where(valid,score,np.inf))
            used.append(i)
            rows.append([n,year,t[i].isot[:16],desired,phase[i],alt[i],sep[i],x[i]+2450000])
z=pd.DataFrame(rows,columns='name year UTC goal predicted_phase elevation_deg moon_sep_deg HJD'.split())
k=z.name.str.endswith('03437')
z[~k].to_csv('windows.csv',index=False,float_format='%.12g')
z[k].to_csv('quick_windows.csv',index=False,float_format='%.12g')
print(len(z),abs(z.goal-z.predicted_phase).max(),z.elevation_deg.min())
