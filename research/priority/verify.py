"""Integrity checks for the frozen outputs. No network, no survey cache."""
import csv
from pathlib import Path

def readrows(table):
    with Path(table+'.csv').open() as f:
        return list(csv.DictReader(f))

m=readrows('matches')
assert len(m)==342 and len({r['name'] for r in m})==328
assert len({r['name'] for r in m if r['U']})==23
assert all(float(r['offset_arcsec'])<4 and abs(float(r['P_pub'])/float(r['period'])-1)<.003 for r in m)
assert all(0<float(r['e_pub'])<.95 and 0<float(r['Uerr']) and 0<float(r['U_pub']) for r in m)
p=readrows('photometry')
assert len(p)==24 and all(r['success']=='True' for r in p)
for k in ['2','3']:
    for tag in ['02454','04686','05247']:
        t={r['model']:r for r in p if r['name'].endswith(tag) and r['k']==k and r['subset']=='pre'}
        assert float(t['free']['late_rms'])<float(t['fixed']['late_rms'])
        w={r['model']:r for r in readrows('comparison') if r['name'].endswith(tag) and r['k']==k and r['subset']=='pre' and float(r['inc'])<90}
        assert abs(float(w['free']['fitted_last'])-float(w['free']['observed_last']))<.012
s=readrows('stress')
assert len(s)==15 and all(r['success']=='True' and float(r['free_rms'])<float(r['fixed_rms']) for r in s)
print('All checks passed')
