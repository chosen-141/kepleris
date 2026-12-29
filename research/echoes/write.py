"""Prepare compact reference tables from the precise delivered archives."""
from comparisons import *
from extend import additional
from urllib.parse import parse_qs,urlsplit
def digest(file):return hashlib.sha256(file.read_bytes()).hexdigest()
def write(d):
    g=collect(); g.to_csv('matches.csv',index=False,float_format='%.12g')
    ev=pd.read_csv(Path(d)/'tce.csv',low_memory=False)
    a=ev.query('kepid in @g.k1 or kepid in @g.k2')
    a=a[['kepid','ra','dec']+['tce_'+s for s in ['plnt_num','period','period_err','time0bk','duration','depth','dikco_mra','dikco_mdec','model_snr']]]
    a.to_csv('alerts.csv',index=False)
    reg=urls(d)|more()|extra()|additional()
    idx=[];lit=[];morev=[]
    for k,u in reg.items():
        f=C/k
        if not f.exists():continue
        kind='catalog'
        if k.endswith('.fits'):kind='Kepler'
        if k.startswith('g') and k[1:].isdigit():kind='Gaia'
        if k.startswith('ztf'):kind='ZTF'
        if k.startswith(('lit','prior')):
            kind='literature'
            a=json.loads(f.read_bytes())
            for r in a['results'] or [{}]:
                lit.append([k,parse_qs(urlsplit(u).query)['search'][0],a['meta']['count'],r.get('title'),r.get('doi')])
        if k.startswith('vsx') and b'#Table' in f.read_bytes():
            q=pd.read_csv(f,sep='\t',comment='#',dtype=str).iloc[2:]
            for r in q.itertuples():morev.append([k,r.Name.strip(),r.RAJ2000,r.DEJ2000,r.Type.strip(),r.Period.strip()])
        idx.append([k,kind,f.stat().st_size,digest(f),u])
    for name,df in [('sources',pd.DataFrame(idx,columns=['file','kind','bytes','sha256','url'])),('searches',pd.DataFrame(lit,columns=['file','query','count','title','doi'])),('vsx',pd.DataFrame(morev,columns=['file','name','ra','dec','type','period']))]:
        df.to_csv(name+'.csv',index=False)
if __name__=='__main__':write(sys.argv[1])
