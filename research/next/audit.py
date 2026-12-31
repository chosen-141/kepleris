"""Frozen checks, excluding repeated fits and overlaps. No network or raw data required."""
from pathlib import Path
import pandas as pd,numpy as np,json
def table(name):return pd.read_csv(str(name)+'.csv')
def verify():
    c=table('census');r=c.groupby('sky').last()
    out=dict(ids=int(r.cumulative_two.sum()),periodic_ids=int(r.cumulative_periodic.sum()),series=int(c.two.sum()),periodic_series=int(c.periodic.sum()),accepted=int(c.measurements.sum()),bulge_downloads=len(table('bulgeinputs')),bulge_rows=int(table('bulgeinputs').n.sum()))
    assert out['ids']==1093094
    x=table('inputs');assert x.file.is_unique and x.sha256.str.len().eq(64).all()
    assert (x.bytes>0).all()
    covered=set()
    frames=0;stars=set()
    for s in ['quality','smcquality','bquality','diskquality','gquality']:
        q=table(s)
        if 'id'in q:stems=q.id
        else:stems=(('B'+q.tag.astype(str).str.zfill(6))if 'tag'in q else q.get('target',q.get('name')))+'-s'+q.sector.astype(str)
        assert not (set(stems)&covered)
        covered.update(stems)
        stars.update(a.split('-')[0] for a in stems[q.usable])
        frames+=int(q.usable.sum())
        out[s]=[len(q),int(q.usable.sum())]
    assert set(k[:-5] for k in x.file if k.endswith('.fits'))==covered
    out.update(cutouts=len(covered),retained=frames,tess_ids=len(stars))
    g=table('gdtime');gd=table('gdsplit')
    out.update(gd_comparisons=len(gd),gd_unique=gd.name.nunique(),gd_followup=g.name.nunique(),gd_good=g[(g.ap==0)&(g['shape']==2)&g.good].name.nunique())
    a=table('recovery')
    assert len(a)==256 and a.success.all() and not a.bound.any()
    out['correct']=int(a.correct.sum())
    m=table('seasons');m=m[(m.k==2)&m.name.str.endswith('116892')]
    assert len(m)==14 and m.good.all() and all(np.diff(m.sep)<0)
    b=table('bgap');p=table('bspace')
    z=b[b.ap==0].merge(p[(p.ap==0)&(p.model=='prior')&p.name.str.endswith('116892')],on='sector')
    assert len(z)==3 and max(abs(z.gap-z.prediction))<.001
    out['BLG_gap_hours']=float((m.sep.iloc[0]-z.gap.iloc[-1])*24*1.6273819)
    y=table('contrast');y=y[y.name=='S04686']
    assert len(y)==48 and y.contrast.min()>0
    out['SMC_contrasts']=len(y)
    a=table('grid');assert len(a)==90
    out['resampled_grids']=len(a)*2000
    d=table('disks');assert len(d)==38
    out['converged']=int(d.success.sum())
    h=table('robustness');out['stress_fits']=len(h)
    out['stress_failures']=sum(~h.success|(h.bound!=0))
    e=table('../newworlds/inventory')
    out.update(exoplanet_files=len(e),planet_hosts=e.kic.nunique(),transit_cadences=int(e.n.sum()))
    return out
if __name__=='__main__':
    x=json.dumps(verify(),indent=2,default=int)
    p=Path('audit.json')
    if p.exists():assert json.loads(x)==json.loads(p.read_text())
    else:p.write_text(x+'\n')
    print(x)
