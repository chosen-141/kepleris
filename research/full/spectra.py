"""Check optical spectroscopy and RV tables around the Kepler counterpart."""
import sys
from pathlib import Path
import requests
from urllib.parse import urlencode
import hashlib
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
root=Path(sys.argv[1])
base='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
urls={k:base+'-source='+v+'&-c=287.80722%20%2B43.188782&-c.rs=4&-out.all&-out.max=1000' for k,v in {
'lamost':'V/164','dr7':'V/156','apogee':'III/286','apogee2':'III/284','optical':'J/A+A/576/A88','medium':'V/178','dr9':'V/175','rvcomp':'III/290','kic':'J/ApJS/245/34','cfop':'J/AJ/158/75','other':'J/ApJS/256/34'}.items()}
urls['cafe']=base+'-source=J/A+A/576/A88&-out.all&-out.max=5000'
urls['gaiaRV0']='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY='select source_id,radial_velocity,radial_velocity_error,rv_method_used,rv_nb_transits,rv_chisq_pvalue,rv_renormalised_gof,rv_amplitude_robust,vbroad,non_single_star from gaiadr3.gaia_source where source_id=2102974833192340224'))
def go(k):
    dest=root/k
    try:
        if not dest.exists():
            r=requests.get(urls[k],timeout=30)
            r.raise_for_status()
            dest.write_bytes(r.content)
        lines=dest.read_text().splitlines()
        records=[l for l in lines if l and not l.startswith('#')]
        print(k,len(records),[l[:130] for l in lines if l.startswith('#Title')][:3],flush=True)
        return [k,urls[k],hashlib.sha256(dest.read_bytes()).hexdigest(),len(records)]
    except Exception as e: print(k,str(e)[:100]);return [k,urls[k],'failed',0]
with ThreadPoolExecutor(3) as ex:pd.DataFrame(ex.map(go,urls),columns=['query','source','sha256','noncomment_lines']).to_csv(Path(__file__).parent/'spectra.csv',index=False)
