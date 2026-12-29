"""Legacy false positive and Gaia classification follow-up."""
from comparisons import *
def query():
    u={}
    for i,code in enumerate(['J/AJ/151/101','J/ApJS/238/25','J/ApJS/235/38']):
        u[f'old{i}']='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':code,'-out.max':30000})
    u['cross']='https://api.crossref.org/works/10.3847/0004-6256/151/4/101'
    u['paper']='https://api.openalex.org/works/https://doi.org/10.3847/0004-6256/151/4/101'
    for i,q in enumerate(['"5467113"','"5467126" eclipses','"5866104" Kepler','"5866099" Kepler','"5308419" Kepler','"5308387" Kepler','"5467102" "2.845"','"2076743238839505792"']):
        u[f'ref{i}']='https://api.openalex.org/works?'+urlencode({'search':q,'per-page':30,'select':'doi,title,publication_year'})
    u['side']='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?'+urlencode(dict(POS='CIRCLE 296.67807 40.64903 0.0008',FORMAT='csv'))
    u['grid']='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/151/101&-out.max=10000'
    return u
def read0(it):
    n,u=it
    try:
        r=requests.get(u,timeout=30)
        print(n,r.status_code,len(r.content),r.content[:42],flush=True)
        if r.ok and (b'#Table' in r.content or r.content.startswith((b'{',b'oid,'))):
            (C/n).write_bytes(r.content);return True
    except Exception as ex:print(str(ex)[:47])
    return False
if __name__=='__main__':
    for j in range(11):
        a=[x for x in query().items() if not (C/x[0]).exists()]
        if not a:break
        with ThreadPoolExecutor(3) as pool:
            t=[a[0],a[-1],a[(j+3)%len(a)]]
            if any(list(pool.map(read0,dict(t).items()))):list(pool.map(read0,[x for x in a if x not in t]))
        time.sleep(34)
