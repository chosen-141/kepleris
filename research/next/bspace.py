import diskspace
from diskspace import *
diskspace.path=lambda n:'B'+n[-6:]
if __name__=='__main__':
    a=pd.read_csv('bulgetargets.csv',index_col=0)
    rows=list(a[a.index.str[-6:].isin('116892 197919 074538 139689'.split())].itertuples())
    jobs=[]
    with ThreadPoolExecutor(2)as pool:
        list(pool.map(fetch,[url(r) for r in rows]))
        for r in rows:
            f=V/url(r)[0]
            if not f.exists():continue
            ss=sorted(set(int(x['sector'])for x in json.loads(f.read_bytes())['results']))
            print(diskspace.path(r.Index),ss,flush=True)
            jobs.extend([(r,s)for s in ss])
        list(pool.map(get,jobs))
