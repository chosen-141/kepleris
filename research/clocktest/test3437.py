from common import catalog
import os
from pathlib import Path
D=Path(os.environ['X'])/'s3437'
D.mkdir(exist_ok=True)
os.environ['V']=os.environ['A']=str(D)
from diskspace import url,fetch,get,json,pd
r=next(catalog().loc[['OGLE-SMC-ECL-03437'],['ra','dec']].itertuples())
k=url(r)
assert fetch(k),k
seq=sorted({int(z['sector'])for z in json.loads((D/k[0]).read_text())['results']})
print(seq,flush=True)
for i in seq:
    try:get((r,i))
    except Exception as exc:print(str(exc)[:100],flush=True)
pd.read_csv(D/'used.tsv',sep='\t',names=['file','url','size','hash']).to_csv('sources3437.csv',index=False)
