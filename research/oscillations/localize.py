"""Independent diagnostics for KIC 5395645. No coordinate is a PRF fit."""
from pathlib import Path
import argparse
import hashlib
from urllib.request import urlopen
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from evaluate import BASE, DATES, TARGETS, read, retrieve, fit

K = 5395645
P = 1.992  # historical VSX value for the ROT entry
POINT = [299.56812, 40.543839]


def pixels(q, cache, fetch):
    name = f"kplr005395645-{DATES[q-1]}_lpd-targ.fits.gz"
    path = cache/name
    if fetch and not path.exists():
        url = BASE.replace("lightcurves", "target_pixel_files")+"0053/005395645/"+name
        with urlopen(url, timeout=120) as r:
            path.write_bytes(r.read())
    with fits.open(path, memmap=False) as hdus:
        assert hdus[0].header["KEPLERID"] == K and hdus[0].header["QUARTER"] == q
        d = hdus[1].data
        t = d["TIME"]
        cube = np.asarray(d["FLUX"], float)
        available = (hdus[2].data & 1) > 0
        pipeline = (hdus[2].data[available] & 2) > 0
        y, x = np.where(available)
        values = cube[:, available]
        good = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(values).all(axis=1)
        t, values = t[good], values[good]
        tx, ty = WCS(hdus[2].header).all_world2pix([POINT],0)[0]
        channel = hdus[0].header["CHANNEL"]
    z, _, _, _ = fit(t, values, TARGETS[K])
    records = []
    loc = []
    for label, coeff in zip(["A", "B", "A+B"], z[[0,1,5]]):
        amp = coeff[pipeline].sum()
        component = np.real(coeff * np.conj(amp) / abs(amp))
        weight = np.maximum(component, 0)
        center = np.array([np.average(z, weights=weight) for z in [x, y]])
        loc.append(center)
        records.append(dict(q=q, channel=channel, component=label, n=len(t),
                            x=center[0], y=center[1], target_x=tx, target_y=ty,
                            offset_pix=np.linalg.norm(center-[tx,ty]),
                            in_aperture=weight[pipeline].sum()/weight.sum(),
                            sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    records[-1]["separation_from_A_pix"] = np.linalg.norm(loc[2]-loc[0])
    records[1]["separation_from_A_pix"] = np.linalg.norm(loc[1]-loc[0])
    return records


def spectrum(cache, existing):
    pieces = []
    dump = []
    for q in range(1,18):
        path = retrieve(K,q,cache,existing,False)
        t, Y, _ = read(K,q,path)
        # Remove only a per-quarter cubic, independent of the target frequencies.
        x = (t-t.mean())/np.ptp(t)
        y = Y[:,:2]
        y -= np.vander(x,4) @ np.linalg.lstsq(np.vander(x,4),y,rcond=None)[0]
        pieces.append(np.column_stack([t, y]))
        with fits.open(path,memmap=False) as hdus:
            data = hdus[1].data
            events = data["TIME"][(data["SAP_QUALITY"] & 32) > 0]
            dump.extend(events[np.isfinite(events)])
    t, pdc, sap = np.vstack(pieces).T
    # Scan 0.15 to 3 cycles/day. Refine each peak only in its own local window.
    a,b,c = TARGETS[K]
    rows = []
    for label, series in [("PDCSAP", pdc), ("SAP",sap)]:
        ls = LombScargle(t,series)
        f,power = ls.autopower(minimum_frequency=.15, maximum_frequency=3, samples_per_peak=10)
        for key, center in [("global",f[power.argmax()]),("A",a),("B",b),("C",c),("A+B",a+b),("VSX",1/P)]:
            if key == "VSX":
                peak = center
            else:
                eligible = np.flatnonzero(abs(f-center)<.002)
                seed = f[eligible[np.argmax(power[eligible])]]
                peak = minimize_scalar(lambda u:-ls.power(u,method="cython"),
                                       bounds=(seed-.0001,seed+.0001),method="bounded",
                                       options={"xatol":1e-10}).x
            rows.append(dict(series=label, feature=key, frequency=peak, period=1/peak,
                             power=ls.power(peak,method="cython"), span=np.ptp(t),
                             desat_count=len(dump),
                             desat_R=abs(np.mean(np.exp(2j*np.pi*peak*np.array(dump))))))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--existing",type=Path)
    parser.add_argument("--output",type=Path,default=Path(__file__).parent)
    parser.add_argument("--fetch",action="store_true")
    a = parser.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    image = pd.DataFrame([r for q in [3,6,8,12,17] for r in pixels(q,a.cache,a.fetch)])
    image.round(5).to_csv(a.output/"pixels.csv",index=False)
    print(image.drop(columns="sha256").round(3).to_string(index=False))
    spec = spectrum(a.cache, a.existing or a.cache)
    spec.round(10).to_csv(a.output/"spectrum.csv",index=False)
    print(spec.to_string(index=False))
