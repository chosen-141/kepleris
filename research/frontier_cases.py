"""Export a cross-study follow-up list. Each row is a measurement, not a discovery."""
from pathlib import Path
import csv, json
out=Path(__file__).parent
def data(f):
    with (out/f).open() as h:return list(csv.DictReader(h))
cases=[]
def item(key,ra,dec,epoch,clock,p,status,reason,study,table):
    assert (out/table).exists() and (out/study/'README.md').exists()
    cases.append(dict(identifier=key,ra_deg=float(ra),dec_deg=float(dec),reference_time=epoch,clock=clock,trial_days=float(p) if p else None,status=status,limitation=reason,report=f'research/{study}/README.md',evidence='research/'+table))
h=data('resolve/hst.csv')[1]
item('Eclipse near KIC 2569880',h['ra'],h['dec'],'MJD '+h['mjd'],'Kepler fold',.5132316947,'Strongly supported source reassignment','Known binary. Sparse nights and unverified priority.','resolve','resolve/curves.csv')
o=data('ebtiming/orbit.csv')[0]
item('KIC 11295026 / Gaia DR3 '+o['source_id'],o['ra'],o['dec'],'J2016.0','Gaia outer orbit',o['period'],'Independent timing support','Published orbit. Light travel interpretation needs velocity data.','ebtiming','ebtiming/differences.csv')
for x in data('newplanets/fits192.csv'):
    if x['fit']=='profile':
        item('Kepler-192 trial '+x['signal'],287.91791,45.592869,'BKJD '+x['epoch'],'Trial transit',x['days'],'Unverified photometric signal','Selection, stellar variability and unresolved companion','newplanets','newplanets/fits192.csv')
for x in data('qpp/events.csv'):
    item('TIC '+x['tic']+' S'+x['sector'],x['ra_tic'],x['dec_tic'],'BTJD '+x['btjd'],x['signal'],None,'Flare-like event',x['interpretation'],'qpp','qpp/events.csv')
ga={a['k1']:a for a in data('echoes/gaia.csv') if a['sample']=='clean'}
for x in data('echoes/matches.csv'):
    k=x['k1'];a=ga.get(k)
    status='Positional association for review'
    reason='Review published identifications and orbital harmonics.'
    if a:
        status='Check discrepant catalog periods' if float(x['fractional'])>.002 else 'Gaia eclipse period agrees'
        reason='Gaia sampling and aliases. Kepler alerts share observations.'
    item('Gaia DR3 '+x['source']+' / KIC '+k+' + '+x['k2'],x['ra'],x['dec'],'BKJD '+a['BKJD'] if a else 'J2016.0','First Kepler alert',x['p1'],status,reason,'thirdclock' if k=='11455484' else 'echoes','echoes/matches.csv')
(out/'frontier_cases.json').write_text(json.dumps(cases,indent=2,ensure_ascii=False)+'\n')
with (out/'frontier_cases.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=cases[0],lineterminator='\n')
    w.writeheader();w.writerows(cases)
print(len(cases),'follow-up rows')
