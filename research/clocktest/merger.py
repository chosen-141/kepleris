"""Acquire all Hong et al. 2024 merger candidates and reconstruct reported time laws."""
from fetch import *
import tarfile,re
from timing import wave
def info():
    src=tarfile.open(X/'paper1src').extractfile('ms.tex').read().decode('latin1')
    timing=[];models=[]
    for j in [4,5]:
        for l in (X/('final%d'%j)).read_text().splitlines():
            if not l.startswith('ECL-'):continue
            a=l.split()
            timing.append(['OGLE-BLG-'+a[0],*map(float,a[1:6]),float(a[6]) if j==5 else np.nan,a[-2],int(a[-1])])
    d=pd.DataFrame(timing,columns='name t s cycle oc1 oc2 oc3 src pts'.split())
    assert len(d.name.unique())==32
    for l in src.splitlines():
        if not l.strip().startswith('ECL-'):continue
        a=re.sub(r'\([^)]*\)|[ $\\]','',l).strip().split('&')
        if len(a)==5:models.append(['OGLE-BLG-'+a[0][:10],float(a[1]),float(a[3]),0,0,0,0,0])
        elif len(a)==10:models.append(['OGLE-BLG-'+a[0][:10],*map(float,a[1:8])])
    m=pd.DataFrame(models,columns='name P dot years omega e tau au'.split()).set_index('name')
    assert set(d.name)==set(m.index) and len(m)==32
    m['P2']=np.maximum(1.,365.25*m.years)
    m['a']=m.au*149597870.7/695700
    return d,m
if __name__=='__main__':
    d,m=info()
    print(len(d),d.groupby('src').size(),d.t.max(),flush=True)
    download(list(m.index),'merger_input')
