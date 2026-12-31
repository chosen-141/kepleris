"""Probe the second SMC match and a rejected LMC clock, sampling at most eight sectors each."""
from common import catalog
import os
from pathlib import Path
D=Path(os.environ['X'])/'paired_test'
D.mkdir(exist_ok=True)
os.environ['V']=os.environ['A']=str(D)
from diskspace import url,fetch,get,json,pd,np
for r in catalog().loc[['OGLE-SMC-ECL-01775','OGLE-LMC-ECL-17823'],['ra','dec']].itertuples():
    k=url(r)
    if not fetch(k):continue
    seq=sorted({int(z['sector'])for z in json.loads((D/k[0]).read_text())['results']})
    print(seq,flush=True)
    for j in np.round(np.linspace(0,len(seq)-1,min(8,len(seq)))).astype(int):
        try:get((r,seq[j]))
        except Exception as exc:print(str(exc)[:100],flush=True)
    pd.read_csv(D/'used.tsv',sep='\t',names=['file','url','size','hash']).to_csv('challenge_receipts.csv',index=False)
