"""Follow-up of a Sector 1 positive excursion with time-matched comparisons."""
from pathlib import Path
import argparse,json,tarfile
import numpy as np
import pandas as pd
from astropy.io import fits
from kepleris.validation.focus import good,pulse_scan,relative
from kepleris.preprocessing.curves import mad

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    root=p.parse_args().root
    event=1329.7056918
    comparisons=[]
    pulses=[]
    with tarfile.open(root/'focus/flare3.tar.gz') as f:
        lines=f.extractfile('datafile.txt').readlines()
    for file in sorted((root/'data').glob('*lc.fits')):
        with fits.open(file) as h:
            head=h[0].header
            tic=head['TICID']
            d=h[1].data
            m=good(d)
            t=d['TIME'][m]
            y=relative(d['PDCSAP_FLUX'][m])
            s=relative(d['SAP_FLUX'][m])
            for pulse in pulse_scan(t,y,s,1):
                hits=[float(l[14:23]) for l in lines if l[:10].strip()==str(tic).encode() and l[11:13].strip()==b'1']
                pulses.append(dict(tic=tic,**pulse,prior_10min=any(abs(u-pulse['btjd'])<10/1440 for u in hits)))
            dt=t-event
            on=(abs(dt)<.013)
            side=(abs(dt)>.07)&(abs(dt)<.13)
            if not on.any() or not side.any():
                continue
            r=dict(tic=tic,camera=head['CAMERA'],ccd=head['CCD'],n=on.sum())
            for col in ['SAP_FLUX','PDCSAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2']:
                a=d[col][m].astype(float)
                b=np.nanmedian(a[side])
                delta=np.nanmedian(a[on])-b
                r[col]=100*delta/b if col.endswith('FLUX') else delta
            comparisons.append(r)
            if tic!=271891181:
                continue
            detail={'time':event}
            affected=(abs(d['TIME']-event)<.04)&(d['QUALITY']!=0)
            detail['flags']=d['QUALITY'][affected].tolist()
            detail['times']=d['TIME'][affected].tolist()
            for col in ('SAP_FLUX','PDCSAP_FLUX'):
                a=d[col][m].astype(float)
                tests=[]
                for width in [.05,.07,.10]:
                    shoulders=(abs(dt)>width)&(abs(dt)<width+.06)
                    z=a/np.polyval(np.polyfit(dt[shoulders],a[shoulders],1),dt)-1
                    use=(dt>-.022)&(dt<.046)
                    tests.append(dict(shoulder_d=width,peak_pct=z[on].max()*100,
                                      ed_sec=np.trapezoid(z[use],dt[use])*86400,noise_pct=100*mad(z[shoulders])))
                detail[col]=tests
            Path('results/brightening.json').write_text(json.dumps(detail,indent=2)+'\n')
    pd.DataFrame(comparisons).to_csv('results/comparisons.csv',index=False,float_format='%.7g')
    pd.DataFrame(pulses).to_csv('results/pulses.csv',index=False,float_format='%.11g')
if __name__=='__main__':
    main()
