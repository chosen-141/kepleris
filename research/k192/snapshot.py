"""Record the delivered subset. Do not publish user-identifying archive metadata."""
from fetch import *
import pandas as pd
from urllib.parse import urlsplit,parse_qs
def make():
    lit=[];index=[]
    for n in sorted(urls):
        u=urls[n]
        if not (root/n).is_file():continue
        raw=(root/n).read_bytes()
        kind='pixels' if n.endswith('gz') else 'catalog'
        if n.startswith('lit'):
            kind='literature'
            d=json.loads(raw)
            for r in d['results'] or [{}]:
                lit.append([n,parse_qs(urlsplit(u).query)['search'][0],d['meta']['count'],r.get('title'),r.get('doi')])
        index.append([n,kind,len(raw),hashlib.sha256(raw).hexdigest(),u])
    pd.DataFrame(index,columns='file use bytes sha256 url'.split()).to_csv('sources.csv',index=False)
    pd.DataFrame(lit,columns='file query hits title doi'.split()).to_csv('papers.csv',index=False)
    s=json.loads((root/'exofop').read_bytes())['stellar_companions'][0]
    pd.DataFrame([{k:s[k] for k in ['sep','sep_e','pa','pa_e','filt','dmag','dmag_e']}]).to_csv('neighbor.csv',index=False)
if __name__=='__main__':make()
