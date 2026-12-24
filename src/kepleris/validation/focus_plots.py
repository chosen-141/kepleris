"""Compact, deterministic vector figures for the TESS follow-up."""
import numpy as np
import matplotlib as mpl
from matplotlib.figure import Figure
from astropy.io import fits


def plot(images, spectra, files, out, null_q95):
    from .focus import ACTIVE, EPOCHS, FOCUS, HOT, good, windows
    navy, blue, red = '#132a40', '#14758a', '#c44d2a'
    style = {'svg.fonttype': 'none', 'svg.hashsalt': 'kepleris', 'font.size': 9,
             'axes.spines.top': False, 'axes.spines.right': False,
             'axes.edgecolor': navy, 'text.color': navy, 'axes.labelcolor': navy,
             'xtick.color': navy, 'ytick.color': navy}
    with mpl.rc_context(style):
        fig = Figure(figsize=(10, 6), layout='constrained')
        axes = fig.subplots(2, 3)
        for col, (sector, (d, diff, positions, cen, mask)) in enumerate(sorted(images.items())):
            ax, px = axes[:, col]
            epoch = EPOCHS[sector]
            dt = (d['TIME'] - epoch)*1440
            sel = (dt > -30) & (dt < 75)
            clean = good(d)
            _, base = windows(d, epoch)
            for key, color in [('SAP', blue), ('PDCSAP', navy)]:
                y = d[key+'_FLUX']
                pct = 100*(y/base(y)-1)
                k = sel & clean
                ax.plot(dt[k], pct[k], '.-', color=color, markersize=4, lw=1, label=key)
            k = sel & ~clean
            if k.any():
                ax.plot(dt[k], pct[k], 'x', color=red, label='Flagged PDC', ms=6)
            ax.set_title(f'Sector {sector}    |    BTJD {epoch:.3f}', loc='left', weight='bold')
            ax.axhline(0, color='#a0afb7', lw=.6)
            ax.set_xlabel('Minutes from reference time')
            if col == 0:
                ax.set_ylabel('Flux above baseline (%)')
                ax.legend(frameon=False, loc='upper right', fontsize=8)
            x, y = np.rint(positions[0]).astype(int)
            panel = diff[y-2:y+3, x-2:x+3]
            img = px.pcolormesh(np.arange(x-2.5, x+3), np.arange(y-2.5, y+3),
                                panel, cmap='magma', vmin=0)
            cb = fig.colorbar(img, ax=px, shrink=.75)
            cb.set_label('Excess (electrons/s)')
            px.set_aspect('equal')
            px.set_xticks(np.arange(x-2, x+3))
            px.set_yticks(np.arange(y-2, y+3))
            px.set_xlabel('Column (stamp pixels)')
            if col == 0:
                px.set_ylabel('Row (stamp pixels)')
            px.plot(*positions[0], 'o', ms=13, mfc='none', mec='#01e8fc', mew=1.7)
            px.plot(*positions[1], 'x', ms=7, color='white', mew=1.7)
            px.plot(*cen, '+', ms=9, color='black', mew=1.5)
        fig.suptitle('TIC 231090784   /   Pulse profiles and difference images', weight='bold')
        fig.savefig(out/'flare.svg', metadata={'Date': None})
        fig = Figure(figsize=(10, 6.5), layout='constrained')
        axes = fig.subplots(3, 2)
        for row, tic in enumerate(FOCUS):
            d = fits.getdata(files[tic, 1], 1)
            keep = good(d)
            y = d['PDCSAP_FLUX'][keep]
            y = 100*(y/np.median(y)-1)
            t = d['TIME'][keep]
            bins = np.arange(1325, 1353.5, 1/12)
            ids = np.digitize(t, bins)
            means = [np.median(y[ids == k]) if (ids == k).any() else np.nan
                     for k in range(1, len(bins))]
            a, b = axes[row]
            a.plot(bins[:-1]+1/24, means, color=blue, lw=1)
            a.set_title(f'TIC {tic}   /   Sector 1', loc='left', weight='bold')
            a.set_ylabel('Median flux offset (%)')
            a.set_xlabel('Time (BTJD)')
            fr, ps = spectra[tic]
            total = ps.sum(axis=0)
            if tic == HOT:
                total = total.reshape(-1, 50).max(axis=1)
                fr = fr.reshape(-1, 50).mean(axis=1)
                b.axhline(null_q95, ls='--', color=red, lw=.9)
            else:
                use = fr < .85
                total, fr = total[use], fr[use]
            b.plot(fr, total, color=navy, lw=.9)
            b.set_title(f'Summed periodogram   /   {len(ps)} sectors', loc='left', weight='bold')
            b.set_xlabel('Frequency (cycles per day)')
            b.set_ylabel('Weighted LS power')
            b.set_ylim(bottom=0)
        fig.savefig(out/'variability.svg', metadata={'Date': None})
