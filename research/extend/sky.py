"""MAST cutouts for the separate clock sample. Use a dedicated cache."""
import os
from pathlib import Path
D=Path(os.environ["W"])/'sky'
D.mkdir(exist_ok=True)
os.environ['V']=os.environ['A']=str(D)
from diskspace import url,get,fetch,ThreadPoolExecutor,pd,json
def run():
    rows=list(pd.read_csv('gd4_top.csv',index_col='name').query('I<16').head(20).itertuples())
    jobs=[]
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(fetch,[url(r)for r in rows]))
        for r in rows:
            f=D/url(r)[0]
            if not f.exists():continue
            ss=sorted(set(int(q['sector']) for q in json.loads(f.read_bytes())['results']),reverse=True)
            jobs.append([(r,s)for s in ss])
        print(len(jobs),sum(map(len,jobs)),flush=True)
        list(ex.map(get,[v[i]for i in range(200)for v in jobs if i<len(v)]))
    if not (D/'used.tsv').exists():return
    pd.read_csv(D/'used.tsv',sep='\t',names=['file','url','bytes','sha256']).to_csv('sky_sources.csv',index=False)
if __name__=='__main__':run()
