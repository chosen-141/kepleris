from diskspace import *
if __name__=='__main__':
    a=pd.read_csv('gdsplit.csv',index_col=0)
    rows=list(a[~a.index.duplicated()].head(16).itertuples())
    jobs=[]
    with ThreadPoolExecutor(3)as pool:
        list(pool.map(fetch,[url(r) for r in rows]))
        for r in rows:
            f=V/url(r)[0]
            if not f.exists():continue
            ss=sorted(set(int(x['sector'])for x in json.loads(f.read_bytes())['results']))
            print(path(r.Index),ss,flush=True)
            jobs.append([(r,s)for s in ss])
        list(pool.map(get,[a[j] for j in range(200)for a in jobs if j<len(a)]))
