"""Rotate Kepler flux-weighted centroid excursions into a common sky frame."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from data import ROOT, BANDS, cli, ensure, mask
from fixed import Window, fixed

# I/355/gaiadr3, cone of 10 arcsec around (289.086060, +41.562958).
# Gaia DR3 2102224661326132864 and 2102224661321716864, epoch 2016.
HOST = (289.08606069570,41.56302440253,11.739444)
OTHER = (289.08295848151,41.56146013432,20.560915)


def run(paths):
    delta = (np.array(OTHER[:2])-HOST[:2])*3600
    delta[0] *= np.cos(np.deg2rad(HOST[1]))
    separation = np.linalg.norm(delta)
    fraction = 1/(1+10**(.4*(OTHER[2]-HOST[2])))
    unit = delta/separation
    basis = np.array([unit,[-unit[1],unit[0]]])
    rows = []
    for label,path in paths:
        if label!='LC':
            continue
        with fits.open(path) as h:
            d = h[1].data
            t = d['TIME'].astype(float)
            sky = WCS(h[2].header).pixel_scale_matrix*3600
            step = np.nanmedian(np.diff(t))
            mom = np.column_stack([d['MOM_CENTR1'],d['MOM_CENTR2']]).astype(float)
            pos = np.column_stack([d['POS_CORR1'],d['POS_CORR2']]).astype(float)
            ok = (d['SAP_QUALITY']==0)&np.isfinite(t+d['PDCSAP_FLUX']+d['SAP_FLUX'])
            ok &= np.isfinite(mom+pos).all(1)
            for corrected in (False,True):
                v = mom-pos if corrected else mom
                y = 1e6*(v-np.median(v[ok],axis=0))@sky.T@basis.T
                for key,params in BANDS.items():
                    m = mask(t,key)&ok
                    win = Window(h[0].header['QUARTER'],t[m],y[m],step)
                    for ev in fixed([win],params).dropna().itertuples():
                        rows.append((key,corrected,ev.depth,ev.sap))
    a = pd.DataFrame(rows,columns=['signal','corrected','parallel','perpendicular'])
    out = a.groupby(['signal','corrected']).agg(n=('parallel','size'),along_uas=('parallel','mean'),
            along_se=('parallel','sem'),cross_uas=('perpendicular','mean'),cross_se=('perpendicular','sem'))
    out['sep_arcsec'] = separation
    out['fraction_G'] = fraction
    out['trial_ideal_uas'] = separation*BANDS['trial'][3]*(1-fraction)
    out.to_csv(ROOT/'location.csv',float_format='%.9g')
    print(out.round(3).to_string())


if __name__=='__main__':
    args = cli()
    run(ensure(args.cache,args.full))
