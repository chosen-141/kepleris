"""Hash-based light-curve ledger for the frontier extension. Run at repository root."""
import runpy,pandas as pd,json, re
from pathlib import Path
R=Path('research')
book=runpy.run_path(str(R/'tally.py'))['book'].copy()
old=set(book)
log=[]
def table(f):return pd.read_csv(R/f)
def add(digest,name,tag):
    assert re.fullmatch('[0-9a-f]{64}',digest)
    if digest in book:
        assert book[digest]==name
        return
    book[digest]=name
    log.append([tag,digest,name])
for a in table('qpp/receipts.csv').itertuples():
    if a.filename.endswith('_fast-lc.fits'):add(a.sha256,'TIC'+str(int(a.filename.split('-')[2])),'rapid')
for n in ['products0','products1','followup']:
    for a in table('newplanets/'+n+'.csv').itertuples():
        if a.file.endswith('.fits') and a.sha256!='failed':
            if a.file.startswith('kplr'):add(a.sha256,'KIC'+str(int(a.file[4:13])),'planet '+n)
            else:add(a.sha256,'TIC'+str(int(a.file.split('-')[2])),'planet '+n)
for a in table('resolve/inputs.csv').itertuples():
    if a.file=='oid727201200026944':add(a.sha256,'ZTF727201200026944','eclipse host')
for a in table('echoes/sources.csv').itertuples():
    if a.kind=='Kepler':add(a.sha256,'KIC'+str(int(a.file[4:13])),'echo Kepler')
    if a.kind=='Gaia':add(a.sha256,'Gaia'+a.file[1:],'echo Gaia')
    if a.kind=='ZTF':add(a.sha256,'ZTFcone5467102','echo ZTF')
for a in table('thirdclock/inputs.csv').itertuples():
    if a.file.endswith('.fits') and a.sha256!='failed':add(a.sha256,'KIC'+str(int(a.file[4:13])),'third clock')
    # The Gaia source in this analysis uses the same visits as the seven above.
f=pd.DataFrame(log,columns=['part','sha256','catalog_label'])
tot={'previous':len(old),'products':len(book),'additional':len(log),'labels':len(set(book.values())),'by_prefix':{prefix:sum(k.startswith(prefix) for k in set(book.values())) for prefix in ['KIC','TIC','Gaia','ZTF']},'additional_by_part':f.groupby('part').size().to_dict()}
print(tot)
(R/'frontier_counts.json').write_text(json.dumps(tot,indent=2)+'\n')
f.to_csv(R/'frontier_products.csv',index=False)
