"""Look for close neighbours of the 35 reserved targets in Gaia DR3."""
from db import V,lookup,ThreadPoolExecutor,urlencode
import pandas as pd
import numpy as np

def run():
    a=pd.read_csv('gdsplit.csv').iloc[16:].set_index('name')
    jobs=[]
    for n,r in a.iterrows():
        query=f"SELECT TOP 150 source_id,ra,dec,phot_g_mean_mag,phot_variable_flag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},0.006)) ORDER BY phot_g_mean_mag"
        jobs.append((n+'_gaia','https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))))
    jobs.sort(key=lambda item: '005881' not in item[0])
    with ThreadPoolExecutor(1) as workers:
        data=list(workers.map(lookup,jobs))
    pd.DataFrame(data,columns='key url status bytes sha256'.split()).to_csv('reserved_queries.csv',index=False)
    rows=[]
    for key,url,status,size,h in data:
        if not size:continue
        n=key.split('_')[0];r=a.loc[n]
        b=pd.read_csv(V/key,dtype={'source_id':str})
        b['name']=n
        b['sep']=3600*np.hypot((b.ra-r.ra)*np.cos(np.radians(r.dec)),b.dec-r.dec)
        rows.append(b.nsmallest(8,'sep'))
    if rows:
        x=pd.concat(rows)
        x.to_csv('reserved_gaia.csv',index=False,float_format='%.11g')
        print(x.name.nunique(),x[x.name.str.endswith('005881')].to_string())
if __name__=='__main__':run()
