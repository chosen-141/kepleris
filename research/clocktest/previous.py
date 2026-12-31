"""Inspect numeric orbital solutions in the authors' source archives. Do not execute TeX."""
from pathlib import Path
import os,numpy as np,pandas as pd,tarfile,re,hashlib
X=Path(os.environ['X'])
V=Path(os.environ['V'])
def parse():
    manifest=pd.read_csv('publication.csv').set_index('key')
    sols=[];fig=[];mentions=[]
    for i in [0,1]:
        f=X/('pre'+str(i));assert hashlib.sha256(f.read_bytes()).hexdigest()==manifest.loc[f.name,'sha256']
        with tarfile.open(f) as arc:
            for file in arc.getnames():
                m=re.search(r'(?<!\d)(\d{6})(?!\d)',file)
                if m:fig.append((i,m[1]))
            raw=arc.extractfile(['Hajdu_etal_rev1.tex','ogle2.tex'][i]).read().decode('latin1')
        for j,line in enumerate(raw.splitlines(),1):
            if i==0 and '\\caption{The selected 258' in line:group='A'
            if i==0 and '\\caption{The remaining hierarchical' in line:group='B'
            for id in re.findall(r'(?<![.\d])(\d{6})(?!\d)',line):
                if int(id)<=425193:mentions.append((i,id))
            if i or j<570 or not re.match(r'^\s*\d+\s*&',line):continue
            bits=line.split('\\')[0].strip().split('&')
            try:
                num=[float(x.strip()) for x in bits]
                assert len(num) in (15,17)
                if len(num)==15:num.extend([np.nan]*2)
            except Exception:print('bad',j,line[:88]);continue
            sols.append(['OGLE-BLG-ECL-%06d'%num[0],group,j,*num[1:]])
    q=pd.DataFrame(sols,columns='name list line epoch Pin P2 sP2 a sa e se omega somega tau stau f sf drift sdrift'.split())
    assert not q.name.duplicated().any()
    from stars import cat
    q=q.set_index('name').join(cat('blg'))
    q['delta']=abs(q.P/q.Pin-1)
    print(q.groupby('list').size(),q.delta.describe(),q.isna().sum().to_dict(),flush=True)
    print(q.nlargest(5,'delta')[['P','Pin','delta']])
    q.to_csv(X/'solutions.csv')
    ids=sorted(set('OGLE-BLG-ECL-'+n for _,n in fig+mentions)|set(q.index))
    d=pd.DataFrame(index=pd.Index(ids,name='name'))
    for i in range(2):
        for k,v in [('fig',fig),('text',mentions)]:d[k+str(i)]=d.index.isin(['OGLE-BLG-ECL-'+n for j,n in v if i==j])
    d['list']=q['list']
    d.to_csv('crosswalk.csv')
    print(d.groupby('list').size(),d.sum(numeric_only=True))
if __name__=='__main__':parse()
