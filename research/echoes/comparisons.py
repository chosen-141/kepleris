from epoch import *
def extra():
    u={}
    for r in collect().itertuples():
        if not np.isfinite(r.period):continue
        q=f"select * from gaiadr3.vari_eclipsing_binary where source_id={r.source}"
        u[f'model{r.source}']='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
        u[f'vsx{r.source}']='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':'B/vsx/vsx','-c':f'{r.ra} +{r.dec}','-c.rs':25,'-out.max':100})
        u[f'ztf{r.k1}']='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?'+urlencode(dict(POS=f'CIRCLE {r.ra:.7f} {r.dec:.7f} 0.001',FORMAT='csv'))
    for j,k in enumerate(['"5308419" Kepler','"KOI-3887" binary','"5308387" Kepler','"5866104" Kepler','"5866099" Kepler','"2075040507634500096"','"2102116462505150336"','"5467102" Kepler','"KOI-2724" eclipsing','"2076743238839505792"']):
        u[f'prior{j}']='https://api.openalex.org/works?'+urlencode({'search':k,'per-page':25,'select':'doi,title,publication_year'})
    return u
def request(it):
    n,u=it
    try:
        r=requests.get(u,timeout=32)
        print(n,r.status_code,len(r.content),r.content[:31],flush=True)
        if r.ok and (b'#RESOURCE' in r.content or r.content.startswith((b'soluti',b'source',b'oid,',b'{"meta',b'"oid"',b'freq'))):
            (C/n).write_bytes(r.content);return True
    except Exception as ex:print(str(ex)[:48])
    return False
if __name__=='__main__':
    for i in range(16):
        t=[x for x in extra().items() if not (C/x[0]).exists()]
        if not t:break
        with ThreadPoolExecutor(3) as pool:
            test=t[:2]+[t[(i*3+4)%len(t)]]
            if any(list(pool.map(request,dict(test).items()))):
                list(pool.map(request,[x for x in t if x not in test]))
        time.sleep(41)
