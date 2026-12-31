"""Retrieve every available sector outside the original sample."""
from common import catalog
import os
from pathlib import Path
D=Path(os.environ['X'])/'southern'
D.mkdir(exist_ok=True)
os.environ['V']=os.environ['A']=str(D)
from diskspace import url,fetch,get,ThreadPoolExecutor,json,pd,np
names=['OGLE-LMC-ECL-20642','OGLE-LMC-ECL-05057','OGLE-SMC-ECL-02828']
if __name__=='__main__':
    jobs=[];seen=set(pd.read_csv('initial_south.csv').file)
    for r in catalog().loc[names,['ra','dec']].itertuples():
        k=url(r)
        if not fetch(k):continue
        seq=sorted({int(z['sector'])for z in json.loads((D/k[0]).read_text())['results']},reverse=True)
        print(r.Index,len(seq),seq,flush=True)
        if not seq:continue
        jobs.append([(r,seq[i])for i in np.round(np.linspace(0,len(seq)-1,len(seq))).astype(int)])
    def attempt(job):
        try:get(job)
        except Exception as exc:print(str(exc)[:80],flush=True)
    with ThreadPoolExecutor(2)as pool:list(pool.map(attempt,[a[i]for i in range(max(map(len,jobs),default=0))for a in jobs if i<len(a) and url(*a[i])[0] not in seen]))
    if (D/'used.tsv').exists():pd.read_csv(D/'used.tsv',sep='\t',names=['file','url','size','hash']).to_csv('southern.csv',index=False)
