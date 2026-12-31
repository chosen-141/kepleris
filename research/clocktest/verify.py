"""Offline scientific regression checks. No API calls and no changes to evidence files."""
from pathlib import Path
import json
import numpy as np,pandas as pd
def read(k):return pd.read_csv(k+'.csv')
def verify():
    d=read('counts')
    z=d[(d.field=='all')&(d.source=='all')].iloc[0]
    assert (z.objects,z.series,z.input_points)==(34936,35841,110526691)
    assert d[(d.field=='all')&(d.source!='all')].series.sum()==z.series
    z=read('smc_check')
    assert z.n.sum()==3685 and (z.cycle<z[['quad','line']].min(axis=1)).all()
    assert read('coverage').timings.sum()==37892
    q=pd.concat([read('input_'+str(i))for i in range(3)])
    assert q.name.nunique()==987 and q['count'].sum()==13380165
    assert q.hash.str.len().eq(64).all()
    a=pd.concat([read('results_'+str(i))for i in range(3)])
    assert len(a)==758 and a.name.is_unique
    a=a[~a.extra]
    assert len(a)==739 and (a.orbit<a.line).sum()==443 and (a.train_orbit<a.train_line).sum()==729
    assert len(read('long_test'))==286
    b=read('reconstruction')
    assert len(b)==32 and b.n.sum()==1536 and b.rms.max()<12 and b.end.max()<9600
    h=read('cycle_audit')
    assert len(h)==39 and sum(h.cycle!=h.candidate)==2 and abs(h.after).max()<20
    s=read('stress')
    assert len(s)==32 and sum(s.late>0)==28 and sum(s.mae>s.tangent)==26
    assert (s.Fourier>0).sum()==28
    r=read('recovery')
    assert r.n.sum()==32000 and r.within300.sum()==30850
    p=read('period_change').query('K==5')
    assert len(p)==31 and sum(p.change>p.expected)==28
    for i,value in [('218952',1.4804),('314826',2.391),('151250',1.8436)]:
        assert abs(p[p.name.str.endswith(i)].change.iloc[0]-value)<.001
        q=read('leave');q=q[q.name.str.endswith(i)]
        assert q[q.arc==1].observed.min()>q[q.arc==0].observed.max()
    c=read('contrast').query("method=='paired'").iloc[0]
    assert abs(c.contrast-106.4)<.1 and c.lo>36 and c.chord>225
    assert read('redness').trials.sum()==2000000
    assert read('selection').used.sum()==89
    e=read('all_tess')
    f=read('second_tess')
    assert len(e)==89*4 and len(f)==59*4
    assert not set(zip(f.name,f.sector))&set(zip(read('cloud_tess').name,read('cloud_tess').sector))
    assert not e.duplicated(['name','sector','aperture']).any()
    for n,u,v in [('20642',26,23),('05057',33,29)]:
        z=f[(f.aperture==0)&f.name.str.endswith(n)]
        assert len(z)==u and (z.cycle>z[['line','quad']].max(axis=1)).sum()==v
        q=read('external')
        q=q[q.name.str.endswith(n)&q.band.isin(['g','red','blue'])]
        assert len(q)==3 and (q.cycle<q[['line','quad']].min(axis=1)).all()
    t=read('velocity');t=t[t.name.str.endswith('20642')]
    diff=t['2030']-t['2027']
    assert len(t)==12 and 38.8<diff.min()<39 and 40.5<diff.max()<40.9
    a=read('early_test')
    assert len(a)==30
    j=a[a.name.str.endswith('20642')]
    assert (j.cycle < j[['line','quad']].min(axis=1)).all()
    assert abs(j[j.order==8].cycle.iloc[0]-138.48)<.01
    v=read('wild')
    assert v.draws.sum()==98304
    assert (v[v.name.str.endswith('20642')].vlo>36).all()
    a=read('centers')
    assert len(a)==267 and (np.hypot(a.east,a.north)>10).sum()==1
    a=read('windows')
    assert len(a)==48 and a.elevation_deg.min()>32 and a.moon_sep_deg.min()>45
    a=read('halves')
    assert len(a)==20 and (a.common<a[['opposite','steady']].min(axis=1)).all()
    a=read('short_velocity')
    a=a[a.name.str.endswith('03437')]
    assert len(a)==8 and (a['2027-10-15']-a['2027-01-15']).between(65,69).all()
    assert read('quick').draws.sum()==32768 and len(read('quick_windows'))==8
    a=read('fields')
    assert len(a)==a.name.nunique()==45 and a.name.tolist()==[q['name']for q in json.loads(Path('fields.json').read_text())]
    assert all(Path(f).exists() for f in [*a.figure,*a.evidence])
    print('Frozen tables agree. Tested OGLE, TESS, Gaia, MACHO, model and injection results.')
if __name__=='__main__':verify()
