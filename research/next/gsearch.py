from db import *
from urllib.parse import urlencode
def run():
    c=pd.read_csv('second.csv',index_col=0)
    tags=['001749','000259','007178','007443','004685','010263','010968']
    todo=[];neighbors=[]
    baseurl='https://gea.esac.esa.int/tap-server/tap/sync?'
    for tag in tags:
        p=V/(tag+'_dbgaia')
        row=c.loc['OGLE-GD-ECL-'+tag]
        if not p.exists():
            query=f"SELECT TOP 80 source_id,ra,dec,phot_g_mean_mag,phot_variable_flag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{row.ra},{row.dec},0.012)) ORDER BY phot_g_mean_mag"
            todo.append(lookup((tag+'_dbgaia',baseurl+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query)))))
        if not p.exists():continue
        a=pd.read_csv(p,dtype={'source_id':str})
        a['sep']=3600*np.hypot((a.ra-row.ra)*np.cos(np.radians(row.dec)),a.dec-row.dec)
        a['name']=row.name;neighbors.append(a.nsmallest(12,'sep'))
        sid=a.loc[a.sep.idxmin(),'source_id']
        for s,t in [('veb','vari_eclipsing_binary'),('nss','nss_two_body_orbit'),('class','vari_classifier_result'),('main','gaia_source')]:
            query=f"SELECT * FROM gaiadr3.{t} WHERE source_id={sid}"
            todo.append(lookup((tag+'_'+s,baseurl+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query)))))
    pd.concat(neighbors).to_csv('gaiafield.csv',index=False,float_format='%.10g')
    pd.DataFrame(todo,columns='key url status bytes hash'.split()).to_csv('gsearch.csv',index=False)
if __name__=='__main__':run()
