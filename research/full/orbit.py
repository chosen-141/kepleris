"""Quarter-level out-of-transit Fourier tests of the disputed KOI-3728.01."""
import sys,numpy as np,pandas as pd
from pathlib import Path
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.optimize import brentq
from astropy.constants import G,M_sun,M_jup,au,R_sun,c
import json
root=Path(sys.argv[1])
out=Path(__file__).parent
P=5.546083089
t0=133.50348
EB=5.5904352
def series(t,f):
    return np.column_stack([np.cos(2*np.pi*(t-t0)*f),np.sin(2*np.pi*(t-t0)*f)])
def fit(w,y,m):return np.linalg.lstsq(w[m],y[m],rcond=None)[0]
def prepare(path):
    with fits.open(path,memmap=False) as h:
        d=h[1].data
        t=d['TIME'].astype(float)
        y=np.column_stack([d[col].astype(float) for col in ('PDCSAP_FLUX','SAP_FLUX')])
        m=np.isfinite(t+y.sum(1))&(d['SAP_QUALITY']==0)
        return h[0].header['QUARTER'],t[m],1e6*(y[m]/np.median(y[m],axis=0)-1)
def run():
    rows=[]; res=[]; counts=[]
    for fn in sorted(root.glob('kplr007515679-*llc.fits')):
        q,t,y=prepare(fn)
        phase=(t-t0)/P
        clean=abs(phase-np.rint(phase))*P>.12
        counts.append([q,len(t),clean.sum()])
        if np.ptp(t)<25: continue
        for both in [0,1]:
            m=clean.copy()
            if both:m &= abs((phase%1)-.5)*P>.12
            w=np.column_stack([np.vander((t-t.mean())/np.ptp(t),4),*[series(t,i/P) for i in range(1,4)]])
            for i in range(19):
                b=fit(w,y,m)
                r=y-w@b
                if i in (0,8,18):
                    for j,kind in enumerate(['PDC','SAP']):
                        rows.append([q,kind,both,i,*b[4:10,j],np.std(r[m,j])])
                if i==18:break
                freq=np.arange(.41,3.0,1/(12*np.ptp(t)))
                power=LombScargle(t[m],r[m,0]).power(freq,method='fast')
                power[abs(freq-3/P)<1/np.ptp(t)]=-np.inf
                w=np.column_stack([w,series(t,freq[power.argmax()])])
            if both==0:
                res.append(np.column_stack([t,np.full(len(t),q),r[:,0]+w[:,4:10]@b[4:10,0],r[:,1]+w[:,4:10]@b[4:10,1]]))
    cols='quarter flux mask_half modes c1 s1 c2 s2 c3 s3 rms'.split()
    df=pd.DataFrame(rows,columns=cols)
    df.to_csv(out/'fourier.csv',index=False,float_format='%.8f')
    pd.DataFrame(counts,columns=['quarter','n','outside']).to_csv(out/'coverage.csv',index=False)
    data=np.vstack(res)
    np.save(root/'residual.npy',data)
    return data
def summarize(data):
    rng=np.random.default_rng(8831)
    t,q,y,a=data.T
    ph=(t-t0)/P
    m=abs(ph-np.rint(ph))*P>.12
    # Inspect the nearby frequency that biases the apparent second harmonic.
    f=np.linspace(2/P-.012,2/P+.012,1201)
    known=np.column_stack([series(t,i/P) for i in range(1,4)])
    r=y-known@fit(known,y,m)
    power=LombScargle(t[m],r[m]).power(f,method='fast')
    g=f[np.argmax(power)]
    pd.DataFrame(dict(f=f,power=power)).to_csv(out/'vicinity.csv',index=False,float_format='%.9g')
    report=dict(neighbor=g,beat_days=1/abs(g-2/P),orbital=1/P,twice=2/P,binary_twice=2/EB)
    design=np.column_stack([known,series(t,g),series(t,1/EB),series(t,2/EB),np.ones(len(t))])
    h=[]
    for seg in sorted(np.unique(q)):
        use=(q==seg)&m
        h.append(np.column_stack([design[use].T@design[use],design[use].T@y[use],design[use].T@a[use]]))
    h=np.asarray(h)
    def solve(h):return np.linalg.solve(h[...,:-2],h[...,-2:])
    values=solve(h.sum(axis=0))
    boot=solve((rng.multinomial(len(h),np.ones(len(h))/len(h),size=10000)@h.reshape(len(h),-1)).reshape(-1,*h.shape[1:]))
    core=solve(h.sum(0)-h)
    for j,kind in enumerate(['pdc','sap']):
        report[kind]=dict(fit=values[:,j].tolist(),interval=np.percentile(boot[:,:,j],[2.5,97.5],axis=0).tolist(),
            omit_one_s1=[float(core[:,1,j].min()),float(core[:,1,j].max())])
    # Individual local depth estimates at fixed ephemerides. Refit local trend to cleaned residuals.
    tests=[]
    for label,p,epoch,width in [('transit',P,t0,.042),('opposite',P,t0+P/2,.042),('Kirk',EB,54998.132442-54833,.042),('TCE2',5.54739,131.921,.018)]:
        depth=[]
        for j in np.unique(np.rint((t-epoch)/p)):
            dt=t-(epoch+j*p)
            z=(abs(dt)<.185)
            if label!='transit':z &= m
            x=dt[z]
            if (abs(x)<width).sum()<1 or min((x<-.08).sum(),(x>.08).sum())<3:continue
            base=abs(x)>.08
            for kind,flux in [('pdc',y),('sap',a)]:
                b=np.polyfit(x[base],flux[z][base],2)
                d=(np.polyval(b,x)-flux[z])[abs(x)<width].mean()
                tests.append([label,kind,j,q[z][0],epoch+j*p,d])
                if kind=='pdc':depth.append(d)
        dep=np.array(depth)
        report[label]=[len(dep),dep.mean(),dep.std(ddof=1)/np.sqrt(len(dep)),np.median(dep)]
    pd.DataFrame(tests,columns='test flux cycle quarter predicted_bkjd depth_ppm'.split()).to_csv(out/'local.csv',index=False,float_format='%.9g')
    # Conditional physics only, circular edge-on and all sine attributed to beaming.
    for mass,radius,key in [(1.53,1.88937,'recent'),(2.10,4.36,'old')]:
        def axis(m):
            return (G.value*(mass*M_sun.value+m*M_jup.value)*(P*86400/2/np.pi)**2)**(1/3)
        def K(m):
            return 2*np.pi*axis(m)/(P*86400)*m*M_jup.value/(mass*M_sun.value+m*M_jup.value)
        amps=[values[1,0],*np.percentile(boot[:,1,0],[2.5,97.5])]
        mm=[brentq(lambda x:1e6*3.14*K(x)/c.value-v,0,500) for v in amps]
        report[key]=dict(beaming_mass_Mj=mm,K_kms=K(mm[0])/1000,a_au=axis(mm[0])/au.value,
            ellip_ppm_for_alpha_1p5=1.5e6*(mm[0]*M_jup.value/(mass*M_sun.value))*(radius*R_sun.value/axis(mm[0]))**3,
            a_for_83=axis(83)/au.value)
    report['inferred_Mtotal_from_0p137']=4*np.pi**2*(.137*au.value)**3/(P*86400)**2/G.value/M_sun.value
    (out/'phase.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':summarize(run())
