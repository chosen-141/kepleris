from bulge_targets import *
import json
from urllib.parse import urlencode
def get(job):
    name,url=job
    p=V/name
    try:
        if not p.exists():
            r=requests.get(url,timeout=36,allow_redirects=False);r.raise_for_status()
            if r.status_code!=200:return
            p.write_bytes(r.content)
        b=p.read_bytes();text=b.decode(errors='replace')
        return [name,url,len(b),hashlib.sha256(b).hexdigest(),text.count('116892')]
    except Exception as e:print(name,str(e)[:60],flush=True)
if __name__=='__main__':
    jobs=[]
    for i,q in enumerate(['apsidal motion binary OGLE galactic bulge','eclipsing binaries OGLE-BLG-ECL-116892','apsidal motion OGLE bulge eclipsing times']):
        jobs.append(('cr'+str(i),'https://api.crossref.org/works?'+urlencode({'query.bibliographic':q,'rows':70,'select':'DOI,title,published'})))
        jobs.append(('arx'+str(i),'https://export.arxiv.org/api/query?'+urlencode(dict(search_query=' AND '.join('all:'+z for z in q.split()[:3]),max_results=45))))
    r=pd.read_csv('bulgetargets.csv',index_col=0)
    for name in ['116892','197919','074538','139689']:
        e=r.loc['OGLE-BLG-ECL-'+name]
        for s,cat in [('vsx','B/vsx/vsx'),('ga','I/355/gaiadr3'),('asas','II/366/catalog'),('var','I/358/veb')]:
            jobs.append((name+'-'+s,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':cat,'-c':f'{e.ra} {e.dec:+}','-c.rs':6,'-out.all':'','-out.max':50})))
        for v in [3,4]:
            jobs.append((name+'-V'+str(v),base+'blg/ecl/phot_ogle'+str(v)+'/V/OGLE-BLG-ECL-'+name+'.dat'))
    with ThreadPoolExecutor(3)as ex:
        u=[a for a in ex.map(get,jobs)if a]
    pd.DataFrame(u,columns='key url bytes hash count116892'.split()).to_csv('blgrefs.csv',index=False)
