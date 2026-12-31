"""Retry missing fields with a circuit breaker. Keep every recovered sector."""
from sky import D,pd,json,url,get
from pathlib import Path
import time,sys
def run(limit):
    targets=list(pd.read_csv('gd4_top.csv',index_col='name').query('I<16').head(20).itertuples())
    jobs=[]
    for r in targets:
        p=D/url(r)[0]
        if not p.exists():continue
        jobs.append([(r,j) for j in sorted({int(x['sector'])for x in json.loads(p.read_text())['results']},reverse=True)])
    missing=[a[i] for i in range(150) for a in jobs if i<len(a)and not (D/url(*a[i])[0]).with_suffix('.summary').exists()]
    errors=0
    for pair in missing[:limit]:
        get(pair)
        if (D/url(*pair)[0]).with_suffix('.summary').exists():errors=0
        else:errors+=1
        if errors>=3:break
        time.sleep(.35)
    pd.read_csv(D/'used.tsv',sep='\t',names=['file','url','bytes','sha256']).to_csv('sky_sources.csv',index=False)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 160)
