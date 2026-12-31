"""Second cone using the Gaia archive at the original catalogue coordinates."""
from db import lookup,V,urlencode
import pandas as pd
import numpy as np
def run():
    r=pd.read_csv('gdsplit.csv',index_col='name').loc['OGLE-GD-ECL-005881']
    data=[]
    for tag,rad in [('core',.002),('field',.011)]:
        query=f"SELECT TOP 100 source_id,ra,dec,phot_g_mean_mag,phot_variable_flag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{rad})) ORDER BY phot_g_mean_mag"
        key='5881_'+tag
        url='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
        row=lookup((key,url))
        data.append(row)
        if not row[3]:continue
        a=pd.read_csv(V/key,dtype={'source_id':str})
        a['sep']=3600*np.hypot((a.ra-r.ra)*np.cos(np.deg2rad(r.dec)),a.dec-r.dec)
        a.nsmallest(12,'sep').to_csv('near_'+tag+'.csv',index=False,float_format='%.11g')
        print(a.nsmallest(5,'sep').to_string(),flush=True)
    pd.DataFrame(data,columns='key url status bytes sha256'.split()).to_csv('nearby_sources.csv',index=False)
if __name__=='__main__':run()
