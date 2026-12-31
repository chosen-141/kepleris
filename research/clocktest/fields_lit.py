"""Coordinate checks for external source identifiers. Empty/failed services are unknowns."""
from sources import run
from urllib.parse import urlencode
import pandas as pd
from common import catalog
jobs=[]
items=pd.concat([catalog().loc[['OGLE-LMC-ECL-20642','OGLE-LMC-ECL-05057','OGLE-SMC-ECL-02828'],['ra','dec']],pd.read_csv('deep.csv',index_col=0).loc[['OGLE-BLG-ECL-314826','OGLE-BLG-ECL-218952','OGLE-BLG-ECL-151250']]])
for n,r in items.iterrows():
    x,y=r.ra,r.dec
    for key,base,q in [('sim','https://simbad.cds.unistra.fr/simbad/sim-tap/sync',f"SELECT TOP 30 main_id,otype,ra,dec,nbref FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},0.0007))=1"),('ga','https://gea.esac.esa.int/tap-server/tap/sync',f"SELECT TOP 30 source_id,ra,dec,parallax,parallax_error,pmra,pmdec,radial_velocity,non_single_star,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},0.0007))")]:
        jobs.append((key+n,base+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))))
    jobs.append(('viz'+n,'https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode({'-c':f'{x} {y}','-c.rs':2.5,'-out.max':250,'-out.add':'_r'})))
run(jobs,'field_lit')
