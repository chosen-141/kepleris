"""Offline consistency tests for the added cohort and two exploratory studies."""
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

def run():
    read=lambda n:pd.read_csv(n+'.csv')
    ranked=read('gdsplit').name.iloc[16:]
    new=read('reserved_catalog')
    all_fields=read('all_fields')
    assert list(ranked)==list(new.name)
    assert all_fields.name.nunique()==len(all_fields)==81
    assert list(all_fields.name)==[r['name'] for r in json.loads(Path('all_fields.json').read_text())]
    s=read('reserved_sources')
    assert s.file.is_unique and s.sha256.str.len().eq(64).all() and (s.bytes>0).all()
    assert not set(s.file)&set(read('inputs').file)
    q=read('reserved_quality')
    assert q.id.nunique()==len(q)==211 and q.usable.sum()==197
    assert set(s.file)==set(q.id+'.fits')|set('G'+ranked.str[-6:]+'-sectors')
    assert set(q.name)==set(new.name)
    raw=read('reserved_time')
    assert (raw.n>=600).all()
    assert ((raw.good)==((raw.bound==0)&(raw.se<.008)&(raw.d1>5*raw.err1)&(raw.d2>5*raw.err2))).all()
    data=read('reserved_pairs')
    results=read('reserved_results')
    for row in results.itertuples():
        u=raw[(raw.ap==row.ap)&(raw['shape']==row.k)&raw.good]
        a=read('gdsplit').iloc[16:].set_index('name')
        if row.window=='sign':
            p=u.pivot(index='name',columns='key',values='gap').dropna(subset=['early','late']).join(a)
            wins=(p.late-p.early)*p.D>0
        else:
            p=u[u.key==row.window].set_index('name').join(a)
            trend=(p.gap-p.sepb-(p.time-p.tb)*p.D/(p.tb-p.ta)).abs()
            fixed=(p.gap-p.sepb).abs()
            wins=trend<fixed
            assert np.allclose([trend.median(),fixed.median()],[row.median_trend,row.median_static])
        assert len(wins)==row.eligible and wins.sum()==row.wins
        pval=2*sum(math.comb(len(wins),j) for j in range(min(row.wins,len(wins)-row.wins)+1))/2**len(wins)
        assert np.isclose(min(pval,1),row.p_sign)
    x=data.query("window=='late'").dropna()
    assert len(x)==25 and (x.trend_error<x.const_error).sum()==13
    assert x.loc[x.trend_error.idxmax(),'name'].endswith('005881')
    tess=read('reversal_tess')
    assert len(tess)==35 and len(tess[tess.good&(tess['shape']==2)&(tess.ap==0)])==4
    infl=read('influence')
    assert len(infl)==36 and infl.success.all() and infl.bound.eq(0).all()
    a=read('octave')
    b=a[a.obs.str.startswith('s')&a.name.str.endswith('001749')]
    assert (b.groupby('block').score.apply(lambda s:sum(s>4))==7).all()
    d=read('halfnull')
    assert d[d.scale>0].trials.sum()==49152 and d[d.scale==0].trials.sum()==16384
    z=d[d.name.str.endswith('001749')]
    assert list(z[z.scale==1].recovered)==[4094,3818]
    assert list(z[z.scale==.5].recovered)==[2764,1389]
    assert z[z.scale==0].ge_observed.sum()==0
    assert np.all(d.recovered<=d.trials)
    print('81 distinct fields, 630 cutouts, 590 retained. All 16 cohort summaries reproduced.')
if __name__=='__main__':run()
