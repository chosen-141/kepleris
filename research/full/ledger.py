"""Count unique product digests and mission identifiers across both releases."""
from pathlib import Path
import pandas as pd,json,re
r=Path('research')
old=pd.read_csv('results/products.csv')
def gettab(f):return pd.read_csv(r/f)
rows=[]
def add(part,sha,star):
    rows.append([part,str(sha),star.replace(' ','')])
for row in old.itertuples():add('initial',row.sha256,row.id)
for f in ['focus/inputs.csv','pulse/products.csv','rotation/controls_manifest.csv','independent/inputs.csv']:
    for x in gettab(f).itertuples():
        if x.filename.endswith('_lc.fits'): add(f.split('/')[0],x.sha256,'TIC'+str(int(x.filename.split('-')[2])))
for f in ['oscillations/quarters.csv','oscillations/controls.csv']:
    for x in gettab(f).itertuples():add('oscillations',x.sha256,'KIC'+str(x.kepid))
for f in ['full/sources.csv','full/systems.csv']:
    for x in gettab(f).itertuples():
        if x.file.endswith('llc.fits') and x.bytes>0:add(f[5:-4],x.sha256,'KIC'+str(int(x.file[4:13])))
d=pd.DataFrame(rows,columns=['study','digest','target'])
assert d.groupby('digest').target.nunique().max()==1
d=d.drop_duplicates('digest')
print(d.groupby('study').target.agg(['count','nunique']))
print(d.groupby(d.target.str[:3]).target.agg(['count','nunique']))
print('total',len(d),d.target.nunique())
print('new',len(d)-994)
print('new TIC',sorted(set(d[d.target.str.startswith('TIC')].target)-set(d[d.study.isin(['initial','focus'])].target)))
print('aliases within tally KIC7515679 = TIC158555987')
d.groupby('study',sort=False).target.agg(['count','nunique']).to_csv(r/'full'/'ledger.csv')
