"""Search metadata records for Magellanic Cloud studies. Catalog non-matches do not show priority."""
from common import *
import requests, hashlib,time
from urllib.parse import urlencode
queries=['"OGLE-LMC-ECL-17185"','"OGLE-LMC-ELL-02209"','"Magellanic Clouds" "period changes" eclipsing binary OGLE','"Magellanic Clouds" "double eclipsing binaries"','"Magellanic Clouds" transient eclipsing triples OGLE','"orbital period decay" Magellanic Clouds binaries OGLE','"Magellanic Clouds" eclipsing binaries quadruple systems','"Magellanic Clouds" "nodal precession" triples','"Magellanic clouds" rapid period change eclipsing binary precursors','"OGLE" "Magellanic Clouds" triple systems eclipse timing','"OGLE" red nova candidates LMC SMC','"eclipse depth" magellanic OGLE inclination changes binaries']
def look(q):
    return 'https://api.openalex.org/works?'+urlencode({'search':q,'per-page':30,'select':'doi,title,publication_year,id'})
def run(queries,group='lit'):
    rows=[]
    for i,q in enumerate(queries):
        url=look(q);name=group+str(i);f=C/name
        if not f.exists():
            try:
                r=requests.get(url,timeout=25)
                print(name,q,r.status_code,len(r.content),flush=True)
                if r.status_code==429:break
                if r.ok and 'results' in r.json():f.write_bytes(r.content)
            except Exception as e:print(str(e)[:60])
            time.sleep(.8)
        if not f.exists():continue
        v=json.loads(f.read_bytes())
        for x in v['results'] or [{}]:
            rows.append([name,q,v['meta']['count'],x.get('title'),x.get('publication_year'),x.get('doi'),x.get('id'),hashlib.sha256(f.read_bytes()).hexdigest()])
    df=pd.DataFrame(rows,columns=['file','search','count','title','year','doi','identifier','sha256'])
    df.to_csv(C/(group+'.csv'),index=False)
if __name__=='__main__':run(queries)
