"""Older MACHO, OGLE-II and Gaia data for the 10 Cloud transfer leads."""
import os,sys,re,hashlib
from pathlib import Path
X=Path(os.environ['X'])
os.environ['H']=str(X/'macho')
os.environ['W']=str(X)
sys.path.append('../history')
from stream import cut,warsaw,ThreadPoolExecutor,H
from archive_fetch import fetch
from common import catalog,C,pd
import gaia
def targets():
    q=pd.read_csv('cloud_test.csv')
    return q[(q.wave4V<.95*q.linear4V)&(q.wave3I<.95*q.linear3I)].name.tolist()
def acquire(item):
    n,key=item
    try:
        p,url=cut(key) if type(key)==str else fetch(key)
        return [n,p.name,url,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest(),'ok']
    except Exception as e:return [n,str(key),str(e),0,'',type(e).__name__]
if __name__=='__main__':
    d=catalog().loc[targets()]
    jobs=[]
    for l in (C/'lmc_3_ident.dat').read_text().splitlines():
        n=l.split()[0]
        if n in d.index:
            k=re.search(r'\b\d+\.\d+\.\d+\b',l)
            if k:jobs.append((n,k[0]))
    for n,sc,id in [('01775',5,'OGLE004959.15-725720.5')]:
        for b in ['Idia','I','B','V']:
            s='.dat'+('' if b=='Idia'else'.gz')
            jobs.append(('OGLE-SMC-ECL-'+n,(n+b+s,warsaw+f'smc_sc{sc}/phot/{b}/'+id+s)))
    with ThreadPoolExecutor(3)as pool:
        if 'gaia' in sys.argv:
            z=list(pool.map(gaia.get,d.reset_index().to_dict('records')))
            gaia.save('mc_requests','key url status size sha256',[x for a,b in z for x in a])
            gaia.save('mc_near','name id sep G color epoch ruwe',[x for a,b in z for x in b])
        else:
            rows=list(pool.map(acquire,jobs))
            pd.DataFrame(rows,columns='name file url size hash status'.split()).to_csv('vault.csv',index=False)
