"""Render a compact vector plate of the Sector 97 pixel and phase tests."""
import argparse
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
import numpy as np
import pandas as pd
from run import HERE, pixel_audit


def main(cache):
    events = pd.read_csv(HERE/'phases.csv')
    subset = events[events.sector==97]
    positions, images = pixel_audit(cache, subset.btjd)
    pixels = pd.read_csv(HERE/'pixels.csv')
    ink, cyan, orange = '#173650','#047d84','#bc4d2e'
    style = {'font.size':9, 'svg.fonttype':'none', 'svg.hashsalt':'sector97',
             'axes.spines.top':False, 'axes.spines.right':False,
             'text.color':ink, 'xtick.color':ink, 'ytick.color':ink,
             'axes.labelcolor':ink, 'axes.edgecolor':ink}
    with mpl.rc_context(style):
        fig = Figure(figsize=(9.5,4.7),layout='constrained')
        grid = fig.add_gridspec(2,4,height_ratios=[1,.7])
        for i,(d,r) in enumerate(zip(images,pixels.itertuples())):
            a = fig.add_subplot(grid[0,i])
            stamp = d[3:8,3:8]
            a.pcolormesh(np.arange(2.5,8), np.arange(2.5,8), stamp,
                         cmap='magma', vmin=0, vmax=stamp.max())
            a.set_aspect('equal')
            a.set_xticks(range(3,8))
            a.set_yticks(range(3,8))
            a.set_title(f'BTJD {r.btjd:.4f}',weight='bold',loc='left')
            a.plot(*positions[0], 'o', ms=15,mfc='none',mec='#00bfef',mew=2)
            a.plot(*positions[1], 'x',ms=8,color='white',mew=1.6)
            a.plot(r.center_x, r.center_y, '+',ms=9,color=ink,mew=1.8)
            a.set_xlabel(f'Peak pixel {stamp.max():.1f} electrons/s')
            if i==0:
                a.set_ylabel('Stamp row')
        a = fig.add_subplot(grid[1,:])
        a.set_xlim(-.01,1.01)
        a.set_ylim(-.65,2.45)
        a.set_xticks(np.arange(0,1.01,.1))
        a.set_yticks([0,1,2],['Sector 97','Sectors 87–95','Sectors 1–13'])
        a.axvline(.5, color='#b1bfc9',lw=1,ls='--')
        for i,group in enumerate([subset, events.query('87<=sector<=95'), events.query('sector<=13')]):
            a.plot(group.phase_pdc,np.full(len(group),i),'|',ms=14,mew=2.5,color=orange if i==0 else cyan)
        for n, phase in enumerate(subset.phase_pdc[:3]):
            a.text(phase,.28,str(n+1),ha='center',fontsize=8,color=orange)
        a.set_xlabel('Sector-specific rotation phase   /   minimum at 0, maximum at 0.5')
        fig.suptitle('TIC 231090784   /   Four Sector 97 brightenings and the distribution of pulse phases',weight='bold')
        fig.savefig(HERE/'localization.svg',metadata={'Date':None})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--cache',type=Path,default=Path('.cache/rotation'))
    main(parser.parse_args().cache)
