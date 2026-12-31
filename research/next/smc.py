"""Stream and reduce extra fields one file at a time, keeping hashes and compressed light curves."""
from reduce import *
from obtain import fetch,urls,cuts,ThreadPoolExecutor
targets='S02454 S04686 S05247'.split()
def process(pair):
    f=V/pair[0]
    stat=V/(f.stem+'.summary')
    if stat.exists():return
    if not fetch(pair):return
    with fits.open(f)as h:
        y=h[1].data['FLUX']
        z=(len(y),np.nanmedian(y[:,4,4]),np.nanmedian(y),np.nanmedian(h[1].data['FLUX_ERR']))
    if z[1]>1 and z[2]>1 and z[3]>.1:
        g=prep(f)
        if g is not None:
            t,Y,s,M,Z,x,y=g
            np.savez_compressed(V/(f.stem+'.npz'),t=t,Y=Y.astype('f4'),s=s)
    stat.write_text(','.join(map(str,z)))
    f.unlink() # drop this script's temporary FITS after compression
if __name__=='__main__':
    for n in targets:fetch(next(urls(n)))
    jobs=[list(cuts(n))for n in targets]
    with ThreadPoolExecutor(2)as pool:
        list(pool.map(process,[a[j] for j in range(150)for a in jobs if j<len(a)]))
