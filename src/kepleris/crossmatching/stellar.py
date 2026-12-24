"""Supplement the partial cone matches with a frozen one-to-one Kepler crosswalk."""
from pathlib import Path
import argparse,hashlib,json
from astropy.io import fits
import numpy as np
import pandas as pd
from kepleris.anomalies.catalog import cached
from kepleris.acquisition.tess import TOI,SCRIPT
from kepleris.crossmatching.ephemerides import KOI
URL='https://users.flatironinstitute.org/~mbedell/gaia-kepler/kepler_dr3_1to1.fits'

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    root=p.parse_args().root
    files={'catalog/dr3':URL,'catalog/koi.csv':KOI,'data/toi.csv':TOI,'data/sector.sh':SCRIPT}
    records={}
    for filename,url in files.items():
        path=cached(url,root/filename)
        records[filename]=dict(url=url,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    Path('results/archives.json').write_text(json.dumps(records,indent=2)+'\n')
    ids=pd.read_csv('research/catalog_rank.csv').kepid.values
    with fits.open(root/'catalog/dr3') as hdul:
        d=hdul[1].data
        subset=d[np.isin(d['kepid'],ids)]
        columns='kepid source_id angdist ruwe phot_variable_flag non_single_star radius mass contamination'.split()
        frame=pd.DataFrame([{k:r[k] for k in columns} for r in subset])
        frame['source_id']=frame.source_id.astype(str)
    assert frame.kepid.is_unique
    print('Kepler counterparts',len(frame))
    frame.sort_values('kepid').to_csv('candidates/gaia.csv',index=False,float_format='%.6g')
if __name__=='__main__':
    main()
