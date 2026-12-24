"""Exposure-integrated circular transit geometry. Excludes eccentricity and star spots."""
from __future__ import annotations

import argparse
from pathlib import Path

from astropy import constants as C
from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares

from modes import P, EPOCH, ROOT, basis, data, projection

EXPOSURE = 1765.5/86400
NODES, WEIGHTS = np.polynomial.legendre.leggauss(32)
GRID = np.linspace(0,.25,3001)


def occult(sep,k,u,v):
    """Fractional quadratic limb darkening loss. This study requires b>k."""
    out = np.zeros_like(sep)
    use = sep < 1+k
    z = sep[use,None]
    if np.any(z<=k):
        raise ValueError("Annular integrator assumes noncentral transit")
    lo,hi = z-k, np.minimum(1.,z+k)
    r = (hi-lo)/2*NODES + (hi+lo)/2
    theta = np.arccos(np.clip((r*r+z*z-k*k)/(2*z*r),-1,1))
    m = 1-np.sqrt(np.maximum(0,1-r*r))
    flux = np.sum(WEIGHTS*r*theta*(1-u*m-v*m*m),axis=1)*(hi-lo)[:,0]
    out[use]=flux/(np.pi*(1-u/3-v/6))
    return out


def light(dt,params,ld,dilution=0,exposure=EXPOSURE):
    a,b,k,shift = params
    sep = np.sqrt(b*b+(a*a-b*b)*np.sin(2*np.pi*GRID/P)**2)
    instantaneous = occult(sep,k,*ld)
    integral = cumulative_trapezoid(instantaneous,GRID,initial=0)
    def primitive(x):
        return np.sign(x)*np.interp(abs(x),GRID,integral)
    x = dt-shift
    return -1e6*(1-dilution)*(primitive(x+exposure/2)-primitive(x-exposure/2))/exposure


def windows(cache,freq,corrected=True,halfwidth=.19,tess=False):
    K = data(cache,tess)
    X = basis(K[:,0],freq)
    coeff = projection(X,K[:,1:3])
    rows = []
    for path in sorted(cache.glob("tess*158555987*lc.fits" if tess else "kplr007515679-*llc.fits")):
        with fits.open(path,memmap=False) as h:
            q = h[0].header["SECTOR" if tess else "QUARTER"]
            d = h[1].data
            time = d["TIME"].astype(float)-EPOCH+(2167 if tess else 0)
            y = np.column_stack([d["PDCSAP_FLUX"],d["SAP_FLUX"]]).astype(float)
            good = (d["QUALITY" if tess else "SAP_QUALITY"]==0) & np.isfinite(time+y.sum(axis=1))
            dt = (time+P/2)%P-P/2
            y = (y/np.median(y[good & (abs(dt)>.12)],axis=0)-1)*1e6
            use = good & (abs(dt)<halfwidth)
            cleaned = y[use] - basis(time[use],freq)@coeff
            y = cleaned if corrected else y[use]
            cycle = np.rint(time[use]/P).astype(int)
            rows.append(np.column_stack((cycle,dt[use],y,np.full(use.sum(),q))))
    cycle,dt,pdc,sap,q = np.vstack(rows).T
    use = np.zeros(len(cycle),bool)
    for n in np.unique(cycle):
        m = cycle==n
        t = dt[m]
        minimum = 25 if tess else 3
        if min((abs(t)<.05).sum(),(t<-.08).sum(),(t>.08).sum()) >= minimum:
            use |= m
    return cycle[use],dt[use],pdc[use],sap[use],q[use]


def baseline(cycle,dt,degree):
    ids = np.unique(cycle,return_inverse=True)[1]
    powers = np.vander(dt/.19,degree+1)
    def combine(x):
        return np.bincount(ids,weights=x)
    normal = np.array([[combine(a*b) for b in powers.T] for a in powers.T])
    inv = np.linalg.inv(np.moveaxis(normal,2,0))
    def remove(y):
        rhs = np.array([combine(x*y) for x in powers.T]).T
        coeff = np.einsum("ijk,ik->ij",inv,rhs)
        return y-np.sum(powers*coeff[ids],axis=1)
    return remove


def solve(W, label, ld=(.3221,.2457), degree=2, sap=False, dilution=0, fixed=None, exposure=EXPOSURE):
    n,t,p,s,q = W
    remove = baseline(n,t,degree)
    y = s if sap else p
    def expand(par):
        return np.r_[fixed,par] if fixed is not None else par
    def residual(par):
        return remove(y-light(t,expand(par),ld,dilution,exposure))
    start = [8.,.93,.051,0.]
    bounds = [[3,.25,.015,-.01],[17,1.1,.18,.01]]
    if fixed is not None:
        start = [min(1.02,np.sqrt(max(.12,1.051**2-(fixed*np.sin(np.pi*.105/P))**2))),.051,0.]
        bounds = [[.56,.015,-.01],[1.55,.55,.01]]
    result = least_squares(residual,start,bounds=bounds,x_scale="jac",diff_step=1e-5,max_nfev=200)
    if not result.success:
        raise RuntimeError(result.message)
    a,b,k,shift=expand(result.x)
    J = result.jac
    r = result.fun
    estimates=[]
    for sector in np.unique(q):
        good = q!=sector
        delta=np.linalg.lstsq(J[good],r[good],rcond=None)[0]
        estimates.append(expand(result.x-delta))
    sigma=np.std(estimates,axis=0)*np.sqrt(len(estimates)-1)
    total=P/np.pi*np.arcsin(np.sqrt(((1+k)**2-b**2)/(a*a-b*b)))
    flat=P/np.pi*np.arcsin(np.sqrt(max(0,(1-k)**2-b**2)/(a*a-b*b)))
    return dict(model=label,windows=len(np.unique(n)),samples=len(t),a_over_R=a,b=b,k=k,
                se_a=sigma[0],se_b=sigma[1],se_k=sigma[2],epoch_min=shift*1440,
                duration_h=total*24,full_h=flat*24,rms_ppm=np.sqrt(np.mean(r*r)),
                density_eff_gcc=3*np.pi*a**3/(C.G.value*(P*86400)**2)/1000)


def run(cache,out,tess):
    f=pd.read_csv(out/"lines.csv").freq.to_numpy()[:44]
    W=windows(cache,f)
    rows=[solve(W,"reference"),solve(W,"paper_ld",ld=(.256,.318)),
          solve(W,"sap",sap=True),solve(W,"dilution10",dilution=.10),
          solve(W,"linear",degree=1),solve(W,"cubic",degree=3),
          solve(windows(cache,f,False),"unwhitened"),solve(windows(cache,f,True,.16),"short")]
    for name,mass,radius in [("TIC",1.530,1.88937),("Berger20",1.556,1.911),
                              ("nearIR",1.556,2.02),("DR25",2.054,4.037)]:
        for m2 in [0,80]:
            axis=(C.G.value*(mass*C.M_sun.value+m2*C.M_jup.value)*(P*86400/2/np.pi)**2)**(1/3)
            rows.append(solve(W,name+"_"+str(m2),fixed=axis/(radius*C.R_sun.value)))
    T = windows(tess,f,tess=True)
    kwargs = dict(exposure=120/86400,ld=(.25,.28))
    rows.extend([solve(T,"TESS",**kwargs),solve(T,"TESS_linear",degree=1,**kwargs),
                 solve(T,"TESS_sap",sap=True,**kwargs),
                 solve(T,"TESS_ld",exposure=120/86400),
                 solve(windows(tess,f,False,tess=True),"TESS_unwhitened",**kwargs)])
    d=pd.DataFrame(rows)
    d.to_csv(out/"geometry.csv",index=False,float_format="%.8g")
    print(d.round(5).to_string(index=False))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache",type=Path)
    ap.add_argument("tess",type=Path)
    ap.add_argument("--output",type=Path,default=ROOT)
    a=ap.parse_args()
    run(a.cache,a.output,a.tess)
