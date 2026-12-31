"""Independent Gaia photometry and TESS image sequences on the three fields."""
import os
from pathlib import Path
X=Path(os.environ['X']);os.environ['W']=str(X)
D=X/'follow';D.mkdir(exist_ok=True)
os.environ['V']=os.environ['A']=str(D)
import gaia,json,pandas as pd,sys
from diskspace import get,fetch,url
from concurrent.futures import ThreadPoolExecutor
def main():
    records=pd.read_csv('deep.csv',index_col=0)
    if 'gaia' in sys.argv:
        with ThreadPoolExecutor(2) as pool:res=list(pool.map(gaia.get,records.reset_index().to_dict('records')))
        gaia.save('follow_requests','key url status size sha256',[a for q,c in res for a in q])
        gaia.save('follow_near','name id sep G color epoch ruwe',[a for q,c in res for a in c])
    if 'tess' in sys.argv:
        jobs=[]
        for r in records.itertuples():
            k=url(r)
            if not fetch(k):continue
            jobs.append([(r,i)for i in sorted({int(z['sector'])for z in json.loads((D/k[0]).read_text())['results']},reverse=True)])
        print([len(q)for q in jobs],flush=True)
        with ThreadPoolExecutor(2)as pool:
            list(pool.map(get,[a[i]for i in range(100)for a in jobs if i<len(a)]))
        if (D/'used.tsv').exists():pd.read_csv(D/'used.tsv',sep='\t',names=['file','url','size','hash']).to_csv('all_cutouts.csv',index=False)
if __name__=='__main__':main()
