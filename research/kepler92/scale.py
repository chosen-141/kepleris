"""Illustrative circular and uniform-disc scale checks only."""
import json
import numpy as np
import pandas as pd
from astropy.constants import G, M_earth, M_sun, R_earth, R_sun
from data import ROOT, TRIAL


def scale():
    period,_,hours,depth = TRIAL
    mass,radius = 1.142*M_sun.value,1.670*R_sun.value
    sec = period*86400.
    r = np.sqrt(depth*1e-6)
    a = (G.value*mass*(sec/(2*np.pi))**2)**(1/3)/radius
    sine2 = np.sin(np.pi*hours/24/period)**2
    b = np.sqrt(((1+r)**2-a*a*sine2)/(1-sine2))
    k = (2*np.pi*G.value/sec)**(1/3)*M_earth.value/mass**(2/3)
    rv = pd.read_csv(ROOT/'profiled.csv')
    scales = rv[(rv.selection=='all')&(rv.ratio==1)].K.to_numpy()/k
    df = pd.read_csv(ROOT/'events.csv')
    overlap = df[df.signal=='trial'].pivot(index='cycle',columns='group',values='depth')[['LC','SC']].dropna()
    report = dict(solar_mass=1.142,solar_radius=1.670,a_over_R=a,
                  central_hours=24*period/np.pi*np.arcsin((1+r)/a),b=b,
                  earth_radii=r*radius/R_earth.value,K_per_earth_ms=k,
                  nominal_mass_scales_earth=scales.tolist(),
                  shared_kepler_cycles=len(overlap),depth_corr=overlap.LC.corr(overlap.SC))
    (ROOT/'scale.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)


if __name__=='__main__':
    scale()
