"""NIR scale, velocity amplitude and conditional tidal checks for KOI-3728."""
from pathlib import Path
from xml.etree import ElementTree as ET
import argparse
import hashlib
import urllib.request

import numpy as np
import pandas as pd
from astropy import constants as C
from astropy.io import fits
from scipy.optimize import brentq

from modes import P, ROOT

BANDS = ("J","H","Ks")
MAG = np.array([11.505,11.346,11.303])
ERR = np.array([.021,.017,.014])
PARALLAX, EPAR = 1.1102026447124635,.010921904
MODELS = [(7000,"p00",40,.155,0),(6750,"p00",40,.155,0),
          (7250,"p00",40,.155,0),(7500,"p00",40,.155,0),
          (7000,"m05",40,.155,0),(7000,"p00",35,.155,0),(7000,"p00",45,.155,0),
          (7000,"p00",40,.08,0),(7000,"p00",40,.25,0),
          (7000,"p00",40,.155,.025),(7000,"p00",40,.155,-.025)]


def inputs(cache, fetch):
    base = "https://ssb.stsci.edu/trds/"
    urls = {"vega":base+"calspec/alpha_lyr_stis_011.fits"}
    for t,m,*_ in MODELS:
        key = f"ck{m}_{t}.fits"
        urls[key] = base+f"grid/ck04models/ck{m}/"+key
    for band in BANDS:
        urls[band] = "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS."+band
    rows = []
    for key, url in urls.items():
        path = cache/key
        if fetch and not path.exists():
            with urllib.request.urlopen(url,timeout=30) as f:
                path.write_bytes(f.read())
        rows.append(dict(file=key,url=url,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return pd.DataFrame(rows)


def passband(path):
    root = ET.parse(path).getroot()
    p = {e.attrib["name"]:e.attrib["value"] for e in root.iter() if e.tag.endswith("PARAM")}
    tr = np.array([[float(x.text) for x in row] for row in root.iter() if row.tag.endswith("TR")])
    return tr[:,0],tr[:,1],float(p["ZeroPoint"])


def integrate(spectrum, column, response, av=0):
    """Approximate synthetic mean F_nu in Jy with a photon detector."""
    d = fits.getdata(spectrum)
    x = d["WAVELENGTH"].astype(float)
    flux = d[column].astype(float)
    w,r,_ = response
    grid = np.unique(np.r_[w,x[(x>=w.min())&(x<=w.max())]])
    f = np.interp(grid,x,flux)
    r = np.interp(grid,w,r)
    A = av*(.574-.527/3.1)*(1e4/grid)**1.61
    return np.trapezoid(f*grid*r*10**(-.4*A),grid)/np.trapezoid(r/grid,grid)/2.99792458e18*1e23


def radii(cache):
    profiles = [passband(cache/band) for band in BANDS]
    vega = np.array([integrate(cache/"vega","FLUX",r) for r in profiles])
    zp = np.array([r[2] for r in profiles])
    rows = []
    for t,m,g,av,shift in MODELS:
        star = cache/f"ck{m}_{t}.fits"
        surface = np.array([integrate(star,f"g{g}",r,av) for r in profiles])
        distance = 1000/(PARALLAX+shift)*C.pc.value/C.R_sun.value
        radius = distance*np.sqrt(vega*10**(-.4*MAG)/surface)
        err = np.hypot(np.linalg.norm(radius*.2*np.log(10)*ERR)/3,
                       radius.mean()*EPAR/(PARALLAX+shift))
        rows.append(dict(teff=t,met=m,logg=g/10,av=av,plx_shift=shift,
                         J=radius[0],H=radius[1],Ks=radius[2],mean=radius.mean(),
                         formal_se=err,alt_zp=(radius*np.sqrt(zp/vega)).mean()))
    return pd.DataFrame(rows)


def orbit(mass, companion):
    """Return a in solar radii and primary circular speed in m/s."""
    m1 = mass*C.M_sun.value
    m2 = companion*C.M_jup.value
    axis = (C.G.value*(m1+m2)*(P*86400/(2*np.pi))**2)**(1/3)
    return axis/C.R_sun.value, 2*np.pi*axis/(P*86400)*m2/(m1+m2)


def dynamics(lines, geometry, radius):
    beam = -lines.kepler_amp[0]*np.sin(lines.kepler_phase[0])
    tidal = -lines.kepler_amp[1]*np.cos(lines.kepler_phase[1])
    u,y = .490,.150
    alpha = .15*(15+u)*(1+y)/(3-u)
    alpha_alt = alpha*(3-u)/(3+u)
    rows=[]
    for name,mass,r in [("TIC",1.530,1.88937),("Berger20",1.556,1.911),
                        ("NIR",1.556,radius),("DR25",2.054,4.037)]:
        for dilution in [0,.1]:
            for B in [2.99,3.14,3.29]:
                geo = geometry.loc["dilution10" if dilution else "reference"]
                sini = np.sqrt(1-(geo.b/geo.a_over_R)**2)
                K = beam*1e-6*C.c.value/B/(1-dilution)
                m2 = brentq(lambda m: orbit(mass,m)[1]*sini-K,.001,900)
                axis,_ = orbit(mass,m2)
                q = m2*C.M_jup.value/(mass*C.M_sun.value)
                factor = 1e6*q*sini**2*(1-dilution)
                tidal_geo = alpha*factor/geo.a_over_R**3
                alpha_req = tidal*geo.a_over_R**3/factor
                # e_min if the entire density discrepancy is from velocity at conjunction.
                speed_ratio = geo.a_over_R*r/axis
                rows.append(dict(star=name,host_mass=mass,host_radius=r,
                                 dilution=dilution,B=B,beam_ppm=beam,tidal_ppm=tidal,
                                 K_kms=K/1e3,M2_Mj=m2,a_Rsun=axis,R_from_transit=axis/geo.a_over_R,
                                 R_from_ratio=axis*(tidal/(alpha*factor))**(1/3),
                                 R2_Rj=geo.k*r*C.R_sun.value/C.R_jup.value,
                                 emin_velocity=abs(speed_ratio**2-1)/(speed_ratio**2+1),
                                 alpha=alpha,alpha_req=alpha_req,alpha_alt=alpha_alt,
                                 tide_at_host_R=alpha*factor*(r/axis)**3,
                                 tide_at_transit=tidal_geo,tide_alt=tidal_geo*alpha_alt/alpha))
    return pd.DataFrame(rows)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache",type=Path)
    ap.add_argument("--fetch",action="store_true")
    ap.add_argument("--output",type=Path,default=ROOT)
    a = ap.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    manifest = inputs(a.cache,a.fetch)
    manifest.to_csv(a.output/"calibration.csv",index=False)
    sed = radii(a.cache)
    sed.to_csv(a.output/"radii.csv",index=False,float_format="%.8g")
    lines = pd.read_csv(a.output/"lines.csv")
    geometry = pd.read_csv(a.output/"geometry.csv",index_col=0)
    dyn = dynamics(lines,geometry,sed["mean"][0])
    dyn.to_csv(a.output/"dynamics.csv",index=False,float_format="%.8g")
    print(sed.round(4).to_string(index=False))
    print(dyn[dyn.B==3.14].round(4).to_string(index=False))
