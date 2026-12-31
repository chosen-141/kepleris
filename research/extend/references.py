"""Search for prior timing solutions. Failed requests carry no information about novelty."""
from gaia import *
def query(job):
    n,url=job
    p=W/n
    try:
        if not p.exists():
            a=requests.get(url,timeout=50)
            if a.status_code!=200:return [n,url,a.status_code,0,'',0,0]
            p.write_bytes(a.content)
        b=p.read_bytes()
        return [n,url,200,len(b),hashlib.sha256(b).hexdigest(),b.count(b'194940'),b.count(b'280041')]
    except Exception as e:return [n,url,type(e).__name__,0,'',0,0]
def run(jobs,path):
    with ThreadPoolExecutor(3) as pool:res=list(pool.map(query,jobs))
    save(path,'key url status bytes sha256 hits194940 hits280041',res)
    print([(a[0],a[2],a[3],a[-2:])for a in res])
if __name__=='__main__':
    jobs=[]
    for i,q in enumerate(['OGLE-BLG-ECL-194940','Hajdu OGLE eclipsing binaries timing triples','OGLE binary eclipse timing variations bulge','OGLE-BLG-ECL-280041']):
        jobs.append(('cit'+str(i),'https://api.crossref.org/works?'+urlencode({'query.bibliographic':q,'rows':15,'select':'DOI,title,published,volume,page'})))
        jobs.append(('abs'+str(i),'https://export.arxiv.org/api/query?'+urlencode(dict(search_query=' AND '.join('all:'+z for z in q.split()[:3]),max_results=30))))
    for key,x,y in [('194940',269.067875,-31.1704167),('280041',270.9575,-29.693111)]:
        jobs.append((key+'simbad','https://simbad.cds.unistra.fr/simbad/sim-coo?'+urlencode({'Coord':f'{x} {y}','Radius':4,'Radius.unit':'arcsec','output.format':'ASCII'})))
        jobs.append((key+'viz','https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode({'-c':f'{x} {y}','-c.rs':3,'-out.max':300,'-out.add':'_r'})))
    run(jobs,'references')
