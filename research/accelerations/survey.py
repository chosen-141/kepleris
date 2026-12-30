from obtain import *
def others():
    for k,path in enumerate(['ogle2/','ogle2/photometry/','ogle2/photometry/smc/','ogle3/','ogle3/photometry/','ogle3/OIII-CVS/','ogle3/OIII-CVS/smc/lpv/','ogle3/OIII-CVS/lmc/lpv/','ogle4/OCVS/smc/lpv/','ogle4/OCVS/lmc/lpv/','ogle4/OCVS/smc/','ogle4/OCVS/lmc/','ogle3/maps/smc/']):
        yield f'ogle{k}','https://www.astrouw.edu.pl/ogle/'+path
    for k,url in enumerate(['https://ogledb.astrouw.edu.pl/ogle/','https://ogle.astrouw.edu.pl/ogle2/','https://ogledb.astrouw.edu.pl/~ogle/photdb/','https://ogle.astrouw.edu.pl/cont/4_main/photdb/photdb.html','https://cdsarc.cds.unistra.fr/ftp/J/A+A/630/A128/','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2bA/630/A128&-out.max=1000','https://arxiv.org/pdf/1907.06427','https://www.astrouw.edu.pl/ogle/ogle3/ews/','https://api.openalex.org/works/https://doi.org/10.1051/0004-6361/201936328']):
        yield f'p{k}',url
def probe(pair):
    n,url=pair
    if (D/n).exists():return
    try:
        r=requests.get(url,timeout=18)
        print(n,r.status_code,len(r.content),r.content[:30],flush=True)
        if r.ok:(D/n).write_bytes(r.content)
    except Exception as e:print(n,str(e)[:60],flush=True)
def gaia():
    for v in focus:
        a=catalog().loc[code(v)]
        ra,dec=round(a.ra,7),round(a.dec,7)
        query=f"SELECT TOP 100 source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,phot_variable_flag,has_epoch_photometry,non_single_star FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.0028)) ORDER BY phot_g_mean_mag"
        for k,host in enumerate(['https://gea.esac.esa.int/tap-server/tap','https://gaia.aip.de/tap']):
            yield v+'-n'+str(k),host+'/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
if __name__=='__main__':
    with ThreadPoolExecutor(3) as p:list(p.map(probe,others()))
    with ThreadPoolExecutor(2) as p:list(p.map(fetch,gaia()))
