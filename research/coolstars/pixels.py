"""Difference images and sensitivity to aperture radius for the strongest events."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from acquire import fetch
from diagnostics import LARGE, PAIR, ROOT, TIMES, save


def inspect(path, lc, stamp, tic, neighbours):
    with fits.open(path) as h, fits.open(lc) as curve:
        d = h[1].data
        a = curve[1].data
        np.testing.assert_array_equal(a['CADENCENO'], d['CADENCENO'])
        m = (d['QUALITY'] == 0) & (a['QUALITY'] == 0) & np.isfinite(a['PDCSAP_FLUX'])
        t = (a['TIME']-stamp)*1440
        m &= (abs(t)<100) & np.isfinite(a['POS_CORR1']+a['POS_CORR2'])
        pos = np.column_stack([a[k][m] for k in ['POS_CORR1','POS_CORR2']]).astype(float)
        v = d['FLUX'][m].astype(float)
        t = t[m]
        mask = (h[2].data & 2)>0
        wcs = WCS(h[2].header)
        np.testing.assert_allclose(v[:,mask].sum(1), a['SAP_FLUX'][m], rtol=1e-5)
        stars = neighbours[neighbours.centre == (PAIR[0] if tic in PAIR else tic)].copy()
        # TIC positions at J2000, linear proper-motion approximation for June 2026.
        ra = stars.ra + 26.4*stars.pmRA.fillna(0)/(3600000*np.cos(np.deg2rad(stars.dec)))
        dec = stars.dec + 26.4*stars.pmDEC.fillna(0)/3600000
        xy = wcs.all_world2pix(np.column_stack([ra,dec]),0)
        positions = dict(zip(stars.ID,xy))
    origin = np.rint(positions[tic]).astype(int)
    y, x = np.indices(mask.shape)
    on = (t >= -4.1) & (t <= 10.1)
    rows = []
    for start in (40,60,90):
        pre = (t>=-start-.1)&(t<=-11.9)
        X = np.column_stack((np.ones(len(t)),pos))
        fit = np.linalg.lstsq(X[pre],v[pre].reshape(pre.sum(),-1),rcond=None)[0]
        ref = (X[on]@fit).mean(0).reshape(mask.shape)
        diff = v[on].mean(0)-ref
        peak = np.unravel_index(np.nanargmax(diff),diff.shape)
        if start==60:
            show = diff.copy()
        for radius in [1,2,3]:
            inside = (abs(x-origin[0])<=radius)&(abs(y-origin[1])<=radius)
            center = np.array([np.average(k[inside],weights=diff[inside]) for k in [x,y]])
            closest = sorted((np.linalg.norm(q-center),idx) for idx,q in positions.items())
            rows.append(dict(tic=tic,btjd=stamp,pre_minutes=start,width=2*radius+1,n=on.sum(),
                             x=center[0],y=center[1],target_dx=center[0]-positions[tic][0],
                             target_dy=center[1]-positions[tic][1], nearest=closest[0][1],
                             offset=closest[0][0], next_tic=closest[1][1], next_offset=closest[1][0],
                             positive=int((diff[mask]>0).sum()),pixels=int(mask.sum()),
                             extra=diff[mask].sum(),peak_fraction=diff[peak]/diff[mask].sum()))
    return rows, (stamp,show,positions,mask,origin)


def maps(panels,path):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1050 314" font-family="sans-serif" font-size="14" fill="#1e3853">',
           '<title>Sector 104 pulse difference maps in detector pixels</title>',
           '<rect width="100%" height="100%" fill="#f5f8fb"/>']
    for i,(stamp,diff,pos,mask,origin) in enumerate(panels):
        x0,y0 = origin
        def place(x,y):
            return 105+210*i+27*(x-x0),151-27*(y-y0)
        svg.append(f'<text x="{105+210*i}" y="23" text-anchor="middle">{list(pos)[0]}</text>')
        svg.append(f'<text x="{105+210*i}" y="43" text-anchor="middle">{stamp:.5f}</text>')
        for x in range(x0-3,x0+4):
            for y in range(y0-3,y0+4):
                X,Y=place(x,y)
                v=diff[y,x]/np.max(abs(diff))
                rgb=np.array([13,30,57])+np.sqrt(abs(v))*np.array([231,156,51] if v>=0 else [44,130,180])
                color='#%02x%02x%02x'%tuple(rgb.astype(int))
                edge='#c5cdd6' if mask[y,x] else '#233045'
                svg.append(f'<rect x="{X-13.5}" y="{Y-13.5}" width="27" height="27" fill="{color}" stroke="{edge}"/>')
        for tic,(x,y) in pos.items():
            if max(abs(x-x0),abs(y-y0))>3.2:
                continue
            X,Y=place(x,y)
            edge='white' if tic in LARGE or tic==PAIR[0] else '#50fdf3' if tic==PAIR[1] else '#f690bd'
            svg.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="6" stroke="{edge}" stroke-width="2" fill="none"/>')
    svg+=['<text x="12" y="275">TIC and BTJD above each panel. White = target. Cyan = TIC 117874959. Pink = other TIC entries. Outlined cells = aperture.</text>',
          '<text x="12" y="298">Orange = excess. Blue = deficit. Each 7 × 7 crop uses a separate square-root stretch. Detector x increases right and y upward.</text>','</svg>']
    path.write_text('\n'.join(svg)+'\n')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('cache',type=Path)
    p.add_argument('--output',type=Path,default=ROOT)
    args=p.parse_args()
    table=pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    neighbours=pd.read_csv(ROOT/'neighbours.csv')
    rows, panels=[],[]
    later = {7129303:[4218.2442329],62301042:[4214.5020436],
             PAIR[0]:[4207.6900885],PAIR[1]:[4207.6900885]}
    early = {**{k:[v] for k,v in LARGE.items()}, **{k:TIMES for k in PAIR}}
    hashes = pd.read_csv(ROOT/'receipts.csv').set_index('filename').sha256
    for sector,tic,times in [(s,k,v) for s,group in [(104,early),(105,later)] for k,v in group.items()]:
        lc=args.cache/table.loc[tic,'search' if sector==104 else 'check']
        path=lc.with_name(lc.name.replace('_lc.fits','_tp.fits'))
        name,digest=fetch(path)
        if digest.startswith("ERROR"):
            raise RuntimeError(digest)
        if hashes[name]!=digest:
            raise ValueError(f"Changed file: {name}")
        for time in times:
            measurements,panel=inspect(path,lc,time,tic,neighbours)
            rows.extend(dict(sector=sector,**r) for r in measurements)
            if tic!=PAIR[1] and sector==104:
                panels.append(panel)
    save(rows,args.output/'pixel_checks.csv')
    maps(panels,args.output/'maps.svg')


if __name__=='__main__':
    main()
