"""Test all close, short-period, 1:1 unmatched pairs passing a selected S/N cut."""
from acquire import *
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from kepleris.anomalies.catalog_light import product,DATES
DATES.update({9:'2011177032512',10:'2011271113734'})
quarters=[2,9,10,11,12]
out=Path(__file__).parent
sel=pd.read_csv(out/'neighbours.csv').query('disposition.isnull() and ratio==1 and snr>10 and arcsec<18 and trial_days<4')
cat=(root.parent/'catalog'/'check1').read_text().split('#Table',2)[1].splitlines()
eb={}
for l in cat:
    row=l.split('\t')
    if len(row)==22 and row[4].strip().isdigit() and int(row[4]) in set(sel.binary):
        eb[int(row[4])]=[float(row[7]),float(row[9])-54833,float(row[20]),float(row[21])]
tce=pd.read_csv(root/'tce.csv',low_memory=False)
jobs={}
for k in list(sel.target)+list(sel.binary):
    for q in quarters:
        fn=product(k,q).replace('lightcurves','target_pixel_files').replace('_llc.fits','_lpd-targ.fits.gz')
        jobs[Path(fn).name]=base+fn
pool(jobs,'pairs_files.csv')
rows=[]
for r in sel.itertuples():
    p,epoch,ra,dec=eb[r.binary]
    target=tce[tce.kepid==r.target].iloc[0]
    for k in [r.target,r.binary]:
        for q in quarters:
            fn=Path(product(k,q)).name.replace('_llc.fits','_lpd-targ.fits.gz')
            if not (root/fn).exists():continue
            with fits.open(root/fn,memmap=False) as h:
                assert h[0].header['KEPLERID']==k and h[0].header['QUARTER']==q
                w=WCS(h[2].header)
                xy=w.all_world2pix([[target.ra,target.dec],[ra,dec]],0)
                m=h[2].data>0
                data=h[1].data
                ok=(data['QUALITY']==0)&np.isfinite(data['TIME'])&np.isfinite(data['FLUX'][:,m]).all(axis=1)
                fl=data['FLUX'][ok][:,m].astype(float)
                phase=(data['TIME'][ok]-epoch)/p
                n=np.rint(phase)
                diffs=[]
                for cycle in np.unique(n):
                    x=phase-cycle
                    inside=abs(x)<.045
                    base1=(x>-.21)&(x<-.11)
                    base2=(x>.11)&(x<.21)
                    if inside.sum()<2 or min(base1.sum(),base2.sum())<2:continue
                    diffs.append(.5*(fl[base1].mean(0)+fl[base2].mean(0))-fl[inside].mean(0))
                if len(diffs)<4:continue
                d=np.asarray(diffs)
                typical=np.median(fl,axis=0)
                for limit in [.001,.01]:
                    useful=typical>limit*max(typical)
                    z=d[:,useful]
                    template=z.mean(0)
                    points=np.argwhere(m)[:,::-1][useful]
                    loc=template@points/template.sum()
                    direct=np.linalg.norm(loc-xy,axis=1)
                    rng=np.random.default_rng(977)
                    repl=rng.multinomial(len(z),np.ones(len(z))/len(z),size=1000)@z
                    centers=(repl@points)/repl.sum(axis=1,keepdims=True)
                    sky=w.all_pix2world([loc],0)[0]
                    rows.append([r.target,r.binary,k,q,p,epoch,limit,len(z),template.sum(),z.sum(1).std(ddof=1)/np.sqrt(len(z)),*direct,np.percentile(np.linalg.norm(centers-loc,axis=1),95),*sky])
df=pd.DataFrame(rows,columns='target binary stamp quarter period epoch cut cycles deficit se to_target_px to_eb_px radius95 ra dec'.split())
df.to_csv(out/'pair_pixels.csv',index=False,float_format='%.11g')
print(df[df.cut==.001].round(3).to_string(index=False))
