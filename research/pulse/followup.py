"""Recheck TIC 271891181 with independent sectors and pointing-corrected pixel maps."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy.wcs import WCS

from kepleris.validation.focus import collect, good, pulse_scan, relative, save

HERE = Path(__file__).resolve().parent
# Gaia DR3 positions at epoch 2016.0. Target, nearest faint neighbour, RS variable,
# then the G=13.38 neighbour on the other side of the aperture.
SKY = [[112.87500477678, -73.19934341049], [112.87524163239, -73.19753031939],
       [112.89330128803, -73.20628074382], [112.83533310997, -73.19634629708]]
TIC = 271891181


def image_test(lc, tp, event, sector):
    """Regress the quiet image against time and instrument position on two flanks."""
    with fits.open(tp) as h:
        d, pix = fits.getdata(lc, 1), h[1].data
        assert h[0].header["TICID"] == TIC and h[0].header["SECTOR"] == sector
        np.testing.assert_array_equal(d["CADENCENO"], pix["CADENCENO"])
        aperture = (h[2].data & 2) > 0
        sky = WCS(h[2].header).all_world2pix(SKY, 0)
        t = d["TIME"] - event
        pos = np.column_stack([d["POS_CORR1"], d["POS_CORR2"]]).astype(float)
        goodpix = good(d) & (pix["QUALITY"] == 0) & np.isfinite(pos).all(axis=1)
        window = goodpix & (abs(t) < .17)
        frames = pix["FLUX"][window].astype(float)
        pos, t = pos[window], t[window]
        observed = d["SAP_FLUX"][window]
    assert np.isfinite(frames[:, aperture]).all()
    sap = frames[:, aperture].sum(axis=1)
    if not np.allclose(sap, observed, rtol=1e-5):
        raise ValueError("Aperture reconstruction failed")
    yy, xx = np.indices(aperture.shape)
    xy = np.column_stack([xx[aperture], yy[aperture]])
    data = frames.reshape(len(t), -1)
    core = np.flatnonzero(abs(t) < .013)
    left = np.flatnonzero((t > -.13) & (t < -.07))
    right = np.flatnonzero((t > .07) & (t < .13))
    side = np.r_[left, right]
    pos -= np.median(pos[side], axis=0)
    X = np.column_stack([np.ones(len(t)), t, pos])
    if min(len(core), len(left), len(right)) < 6:
        raise ValueError("Insufficient local coverage")

    def fit(base, on, columns=4):
        beta = np.linalg.lstsq(X[base, :columns], data[base], rcond=None)[0]
        predicted = X[on, :columns] @ beta
        diff = (data[on] - predicted).mean(axis=0).reshape(aperture.shape)
        ref = predicted.mean(axis=0).reshape(aperture.shape)
        return diff, ref

    def centre(diff):
        return np.average(xy, axis=0, weights=diff[aperture])

    diff, ref = fit(side, core)
    center = centre(diff)
    alt = centre(fit(side, core, columns=2)[0])
    rng = np.random.default_rng(1000 + sector)

    def resample(idx):
        # Circular blocks of three successive retained samples in each region.
        starts = rng.integers(0, len(idx), (len(idx)+2)//3)
        return idx[((starts[:, None]+np.arange(3)) % len(idx)).ravel()[:len(idx)]]

    boot = np.array([centre(fit(np.r_[resample(left), resample(right)],
                                resample(core))[0]) for _ in range(500)])
    # Independent diagnostic: compare each exposure with five nearby pointings
    # on each flank, interpolating the two quiet flux levels in time.
    def matched(i):
        def nearest(bank):
            distance = np.linalg.norm(pos[bank] - pos[i], axis=1)
            use = bank[distance.argsort()[:5]]
            return np.mean(t[use]), np.mean(sap[use])
        lt, lf = nearest(left)
        rt, rf = nearest(right)
        return 100*(sap[i]/np.interp(t[i], [lt, rt], [lf, rf])-1)

    motion = np.linalg.norm(pos[core], axis=1)
    keep = core[motion <= np.median(motion)]
    med_excess = np.median([matched(i) for i in core])
    quiet = np.median([matched(i) for i in keep])
    dy, dx = np.unravel_index(np.nanargmax(diff), diff.shape)
    distances = np.linalg.norm(sky-center, axis=1)
    outside = np.ones_like(aperture)
    outside[dy, dx] = False
    result = dict(sector=sector, btjd=event, n=len(core), side_n=len(side), pixels=aperture.sum(),
                  motion_matched_pct=med_excess, lower_motion_pct=quiet,
                  image_r=np.corrcoef(ref[aperture], diff[aperture])[0, 1],
                  positive_pixels=np.count_nonzero(diff[aperture] > 0),
                  excess_e_per_s=diff[aperture].sum(),
                  ex_peak_fraction=diff[aperture & outside].sum()/diff[aperture].sum(),
                  brightest_x=dx, brightest_y=dy, x=center[0], y=center[1],
                  sky_x=sky[0, 0], sky_y=sky[0, 1], offset_px=distances[0],
                  faint_px=distances[1], rs_px=distances[2], bright_px=distances[3],
                  bootstrap_r95_px=np.quantile(np.linalg.norm(boot-center, axis=1), .95),
                  omit_motion_shift_px=np.linalg.norm(center-alt))
    return result, (sector, diff, aperture, sky, center)


def maps(panels, path):
    """A common pixel scale with each map normalized to its peak."""
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 357" '
           'font-family="sans-serif" fill="#203554" font-size="15">',
           '<title>TIC 271891181 pulse difference images, detector coordinates</title>',
           '<rect width="1000" height="357" fill="#f4f8fa"/>']
    for i, (sector, diff, mask, sky, center) in enumerate(panels):
        x0, y0 = np.rint(sky[0]).astype(int)
        def place(x, y):
            return 125+250*i+32*(x-x0), 149-32*(y-y0)
        svg.append(f'<text x="{125+250*i}" y="24" text-anchor="middle">Sector {sector}</text>')
        for y in range(y0-3, y0+4):
            for x in range(x0-3, x0+4):
                if not (0 <= y < len(diff) and 0 <= x < diff.shape[1]):
                    continue
                X, Y = place(x, y)
                v = diff[y, x]/np.nanmax(diff)
                rgb = np.array([13,30,57]) + np.sqrt(abs(v))*(
                    np.array([233,145,35]) if v >= 0 else np.array([44,130,180]))
                color = '#%02x%02x%02x' % tuple(rgb.astype(int))
                stroke = '#d5dde6' if mask[y, x] else '#233045'
                svg.append(f'<rect x="{X-16}" y="{Y-16}" width="32" height="32" '
                           f'fill="{color}" stroke="{stroke}"/>')
        for j, (x, y) in enumerate(sky):
            X, Y = place(x, y)
            col = ['white', '#f2a8ff', '#77ecdf', '#77ecdf'][j]
            svg.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="8" fill="none" stroke="{col}" stroke-width="2"/>')
        X, Y = place(*center)
        svg.append(f'<path d="M{X-5:.1f} {Y:.1f}h10m-5 -5v10" stroke="black" stroke-width="3"/>')
    svg += ['<text x="13" y="291">White ring = TIC position (Gaia)     Pink = nearest faint source     Teal = RS and brighter comparison     Cross = excess centroid</text>',
            '<text x="13" y="316">Outlined cells = aperture. Orange = positive difference. Blue = negative. Square-root scale normalized per panel.</text>',
            '<text x="13" y="341">Each cell is one pixel. Detector x increases right, y upward. Camera orientation changes between observations.</text>', '</svg>']
    path.write_text('\n'.join(svg)+'\n')



def literature(cache, series, events):
    """Compare the unchanged search to the precise Tu et al. first-year peak times."""
    import requests
    from scipy.ndimage import median_filter
    from kepleris.validation.focus import scatter

    path = cache / 'tab2'
    url = 'https://content.cld.iop.org/journals/0004-637X/890/1/46/revision1/apjab6606t2_mrt.txt'
    if not path.exists():
        response = requests.get(url, timeout=60)
        response.raise_for_status()
        path.write_bytes(response.content)
    if hashlib.sha256(path.read_bytes()).hexdigest() != '3fe55e3977a4cd896ef2d231eb6eb32d19dfb4bd87d277c64ea1a490d649f341':
        raise ValueError("Check Tu et al. table revision")
    peaks = [float(line[10:19]) for line in path.read_text().splitlines() if line[:9] == str(TIC)]
    results = []
    for peak in peaks:
        for sector, (t, y, s) in series.items():
            if min(abs(t-peak)) > 10/1440:
                continue
            for idx in np.split(np.arange(len(t)), np.flatnonzero(np.diff(t)>.01)+1):
                u = t[idx]
                if min(abs(u-peak)) > 10/1440:
                    continue
                a, b = [x[idx]-median_filter(x[idx], size=121, mode='nearest') for x in (y, s)]
                j = np.argmax(np.where(abs(u-peak) < 10/1440, a, -np.inf))
                hit = any(abs(e["btjd"]-peak) < 10/1440 for e in events)
                results.append(dict(sector=sector, Tu_peak=peak, nearby_max=u[j],
                                    offset_s=(u[j]-peak)*86400, pdc_scales=a[j]/scatter(a),
                                    sap_scales=b[j]/scatter(b), recovered=hit))
    return results


def aliases(series, detections):
    """Test the first two predicted long-period events against both adjacent sides."""
    checks = []
    for d in detections:
        if d['period'] < 5:
            continue
        for n in range(2):
            c = d['epoch'] + n*d['period']
            for sector, (t, y, _) in series.items():
                z = 24*(t-c)/d['duration_h']
                if (abs(z) < .5).sum() < 3:
                    continue
                a,b,h = [np.median(1+y[abs(z-off)<.5]) for off in [-1,0,1]]
                checks.append(dict(period=d['period'], sector=sector, midpoint=c,
                                   versus_before_pct=100*(b/a-1), versus_after_pct=100*(b/h-1),
                                   highest_pct=100*((1+max(y[abs(z)<1.5]))/b-1)))
    return checks


def shortwave(series):
    """Descriptive window search, chosen after inspecting the TCE ephemerides."""
    from scipy.ndimage import median_filter
    blocks = []
    for sector, (t, y, _) in series.items():
        blocks.append((sector, t, y-median_filter(y, 241)))
    result = []
    for name, blocks_use in [('1-13', [b for b in blocks if b[0] <= 13]),
                             ('87-97', [b for b in blocks if b[0] >= 87])]:
        t, f = [np.concatenate(values) for values in zip(*(b[1:] for b in blocks_use))]
        good_mask = abs(f) < .006
        freq = np.linspace(1.844, 1.852, 501)
        model = LombScargle(t[good_mask], f[good_mask])
        power = model.power(freq, method='fast')
        best = freq[power.argmax()]
        result.append(dict(sectors=name, period=1/best, power=power.max(),
                           semiamplitude_ppm=1e6*np.hypot(*model.model_parameters(best)[1:])))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    series = {}
    files = collect(args.cache, HERE/"products.csv")
    curves, events, detections, panels = [], [], [], []
    for f in sorted(files):
        if f.name.endswith("dvt.fits"):
            with fits.open(f) as product:
                for hdu in product[1:]:
                    h = hdu.header
                    if "TPERIOD" in h:
                        detections.append(dict(product=f.name, extension=hdu.name,
                                               period=h["TPERIOD"], epoch=h["TEPOCH"],
                                               depth_ppm=h["TDEPTH"], duration_h=h["TDUR"],
                                               snr=h["TSNR"]))
            continue
        if not f.name.endswith("lc.fits"):
            continue
        h = fits.getheader(f)
        assert h['TICID'] == TIC
        sector = h["SECTOR"]
        d = fits.getdata(f, 1)
        m = good(d)
        t = d["TIME"][m]
        y, s = (relative(d[key][m]) for key in ["PDCSAP_FLUX", "SAP_FLUX"])
        freq, power = LombScargle(t, y).autopower(minimum_frequency=.1, maximum_frequency=1.,
                                                  samples_per_peak=20)
        series[sector] = (t, y, s)
        found = pulse_scan(t, y, s, sector)
        curves.append(dict(sector=sector, clean=len(t), start=t.min(), stop=t.max(),
                           period_d=1/freq[power.argmax()], ls_power=power.max(), flags=len(found)))
        for pulse in found:
            row, panel = image_test(f, Path(str(f).replace('_lc.fits', '_tp.fits')), pulse["btjd"], sector)
            events.append({**pulse, **row})
            panels.append(panel)
    for name, table in [("sectors", curves), ("events", events), ("tce", detections),
                        ("published", literature(args.cache, series, events)),
                        ("long", aliases(series, detections)), ("short", shortwave(series))]:
        save(out/(name+'.csv'), [{k:round(float(v),8) if isinstance(v, (float,np.floating)) else v
                                  for k,v in row.items()} for row in table])
    maps(panels, out/'pixels.svg')


if __name__ == "__main__":
    main()
