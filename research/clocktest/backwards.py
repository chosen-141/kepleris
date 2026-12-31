"""Apply frozen OGLE III+IV I-band ephemerides to historical and Gaia series."""
from cloud_fit import *
from vault import H
from astropy import units as u
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
from independent import light
from pathlib import Path
def external(n,manifest='vault.csv'):
    r=catalog().loc[n]
    if Path(manifest).exists():
        d=pd.read_csv(manifest)
        for m in d[(d.name==n)&(d.status=='ok')].itertuples():
            p=H/m.file
            if m.file.endswith('.txt'):
                z=pd.read_csv(p,sep=';',header=None)
                t=z[4].to_numpy()-49999.5
                clock=Time(t+2450000,format='jd',scale='utc',location=EarthLocation.from_geocentric(0,0,0,u.m))
                t+=clock.light_travel_time(SkyCoord(r.ra*u.deg,r.dec*u.deg),kind='heliocentric').to_value(u.day)
                for band,j in [('red',9),('blue',24)]:
                    a=(z[j+14]==1).values
                    yield band,t[a],z[j][a].values,z[j+1][a].values
            else:
                t,y,e=np.loadtxt(p,usecols=(0,1,2)).T
                yield m.file[5:].split('.')[0],t-2450000,y,e
    if manifest!='vault.csv':return
    if Path('mc_near.csv').exists():
        D=pd.read_csv('mc_near.csv',dtype={'id':str})
        for m in D[(D.name==n)&(D.sep<.7)].itertuples():
            f=X/(m.id+'-epoch')
            if not f.exists():continue
            a=pd.read_csv(f,dtype={'source_id':str})
            assert (a.source_id==m.id).all()
            for k in ['g','bp','rp']:
                key='g_transit_flux' if k=='g' else k+'_flux'
                y=a[key].values;e=a[key+'_error'].values
                t=a['g_transit_time' if k=='g' else k+'_obs_time'].values+5197.5-67.184/86400
                j=np.isfinite(y+t+e)&(y>0)&~(a['variability_flag_'+k+'_reject'].eq(True)|a.rejected_by_photometry.eq(True)).values
                yield k,t[j],-2.5*np.log10(y[j]),1.086*e[j]/y[j]
    yield '3V',*series(n,'3V')
def main(manifest='vault.csv',output='external.csv'):
    a=pd.read_csv('cloud_models.csv')
    data=[]
    for n in targets():
        t,m,e,w=get(n)
        g=a[a.name==n]
        r=catalog().loc[n]
        cyc=g[g.model=='cycle'].iloc[0]
        c=cyc[['const','slope','cos','sin']].values.astype(float)
        v=template(((t-r.E)/r.P-design(t,cyc['T'])@c)%1,light(m),w,8)
        for band,t,y,s in external(n,manifest):
            j=(s>0)&(s<.15)&np.isfinite(t+y+s)
            if not sum(j):continue
            j&=abs(y-np.median(y[j]))<1.
            if j.sum()<12:continue
            t,y,s=t[j],light(y[j]),s[j]
            w=np.ones(len(y))
            # Fit only one offset and a nonnegative flux amplitude on other time blocks.
            ids=np.unique(np.floor(t/30),return_inverse=True)[1]
            def loss(phase):
                x=np.interp(phase%1,np.arange(4097)/4096,v)
                x=x-x.mean();z=y-y.mean()
                norm=len(y)-np.bincount(ids)
                xb=-np.bincount(ids,x)/norm
                yb=-np.bincount(ids,z)/norm
                b=np.maximum(0.,(x@z-np.bincount(ids,x*z)-norm*xb*yb)/(x@x-np.bincount(ids,x*x)-norm*xb**2+1.e-12))
                residual=z-yb[ids]-b[ids]*(x-xb[ids])
                return np.mean(residual**2)**.5,np.corrcoef(x,y)[0,1]
            u=((t-r.E)/r.P)%1
            scores=[]
            for row in g.itertuples():
                B=design(t,row.T);beta=np.array([row.const,row.slope,row.cos,row.sin])[:B.shape[1]]
                scores.append(loss(u-B@beta)[0])
            p=u-design(t,cyc['T'])@c
            h,amp,sc,se=measure(p,y,s,w,v,.15)
            losses=[loss(u-design(t+k*cyc['T']/100,cyc['T'])[:,2:]@c[2:]-design(t,0)@c[:2])[0] for k in range(1,100)]
            data.append([n,band,len(t),min(t),max(t),len(set(ids)),*scores,loss(p)[1],sum(np.array(losses)<=scores[-1]),h,se])
    z=pd.DataFrame(data,columns='name band n start end blocks line quad cycle corr offsets phase error'.split())
    z.to_csv(output,index=False,float_format='%.8g')
    print(z[~z.band.isin(['bp','rp','3V'])][['name','band','n','line','quad','cycle','corr','offsets','phase']].round(4).to_string(index=False))
if __name__=='__main__':main()
