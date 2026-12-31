"""Use a separate, empty V for the validation extension."""
import diskspace
from diskspace import *
import sys
def acquire():
    rows=list(pd.read_csv('gdsplit.csv',index_col=0).iloc[16:].itertuples())
    assert len(rows)==35
    jobs=[]
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch,[url(r) for r in rows]))
        for r in rows:
            f=V/url(r)[0]
            if not f.exists():continue
            ss=sorted(set(int(x['sector']) for x in json.loads(f.read_bytes())['results']))
            print(path(r.Index),ss,flush=True)
            jobs.append([(r,s) for s in ss])
        list(pool.map(get,[a[i] for i in range(200)for a in jobs if i<len(a)]))
if __name__=='__main__':acquire()
