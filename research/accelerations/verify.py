"""Recompute headline counts without a survey cache, network or astronomy software."""
from pathlib import Path
import json,xml.etree.ElementTree as ET
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
def get(k):return pd.read_csv(root/(k+'.csv'))
def parts(k):
    files=sorted((root/'atlas').glob(k+'[0-9]*.csv'))
    a=pd.concat([pd.read_csv(f)for f in files])
    assert a.name.is_unique
    return a.set_index('name')
def run():
    assert __debug__
    for f in root.glob('*.svg'):ET.parse(f)
    for k in ('rotations','priorities','evidence'):
        v=get(k);u=json.loads((root/(k+'.json')).read_text())
        key='name' if 'name'in v else 'target'
        assert v[key].tolist()==[x[key] for x in u]
        assert v[key].is_unique
    x=parts('screen');fit=parts('fit');b=parts('bridge');w=parts('width')
    assert (len(x),len(fit),len(b),len(w))==(28386,2960,931,10557)
    assert set(x[x.status=='kept'].index)==set(b.index)==set(parts('changing').index)
    assert (x.n0+x.n1).sum()==100783715
    assert set(fit.index)==set(x[x.status!='screened'].index)
    assert b.stable.sum()==911
    assert (b.stable&(b.backscore>3)).sum()==477
    assert (b.stable&(b.backscore<-3)).sum()==70
    assert set(b[b.stable&(b.backscore<-3)].index)==set(w[w.reversal].index)
    a=w[~w.reversal]
    for col in ['w','alt']:
        t=a[abs(a[col])>=.04]
        r=get('directions').query("sample=='all' and width==@col and from_epoch=='sep3' and cut=='large'").iloc[0]
        assert len(t)==r.n and sum((t.late-t.sep3)*t[col]<0)==r.hits
    m=get('rotations');v=get('vwidth');g=get('durations').query('k==2')
    assert len(m)==68 and sum(m.vabs<m.vline)==24 and sum(g.width_esin>0)==67
    assert len(v)==47 and sum(v.slope>0)==43
    u=2*np.pi*(11700-6400)/365.25/m.U
    assert np.allclose(.5+m.ec*np.cos(u)+m.es*np.sin(u),m.phase11700,atol=1e-6)
    t=pd.concat([get('forecast_'+k)for k in ('SMC','LMC')]).dropna(subset=['late'])
    assert len(t)==532 and sum(abs(t.late-t.sep4-.5*t.step)<abs(t.late-t.sep4))==384
    for k in ['SMC','LMC']:
        r=parts('rank_'+k).sort_values('rank')
        assert (r.y==(abs(a.loc[r.index].late-a.loc[r.index].early)>=.02)).all()
        assert r.head(100).y.sum()==(82 if k=='SMC'else 85)
    new=parts('test');z=get('priorities')
    assert not set(new.index)&set(w.index)
    assert not set(z.name)&(set(new.index)|set(w.index))
    assert len(z)==100 and (z.late_n<90).all()
    q=new.dropna(subset=['late']).sort_values(['score','name'],ascending=[False,True])
    h=get('transfer').iloc[0]
    y=abs(q.late-q.early)>=.02
    assert (len(q),sum(y),sum(y.iloc[:int(h.top_n)]))==(h.valid,h.changes,h.hits)
    p=get('predictions')
    assert len(p)==92 and sum(p.advantage>0)==88 and p.late.sum()==22 and (p[p.late].advantage>0).all()
    t=get('tess').query('pcs==5 and ap==0')
    assert t[t.group=='all'].n.sum()==485453 and t[t.group=='post'].n.sum()==216499
    assert len(get('population').query("status=='fit'"))==65
    assert len(get('secondaries'))==10 and len(get('waveforms'))==129
    d=get('drift');assert np.isclose(d.sep.iloc[0]-d.sep.iloc[4],.12685284)
    assert np.isclose((d.sep.iloc[0]-d.sep.iloc[4])*1.369465*24,4.169,atol=.002)
    s=get('sources')
    assert len(s)==124 and s.sha256.str.fullmatch('[a-f0-9]{64}').all()
    s=get("sparse_prior").dropna(subset=["old_gap"]);assert len(s)==36 and sum(abs(s.phase-s.old_gap)>=.02)==31
    o=get("outside14013").query("group=='late'").set_index("model")
    assert o.loc["eccentric","rms"]<get("flex").query("group=='late' and outside==1").rms.min()
    assert len(get("sparse_times").query("name=='OGLE-LMC-ECL-14013' and k==2 and good"))==7
    q=get('legacy').query('same and trial1050==trial1050')
    assert len(q)==27 and sum(abs(q.gap_old-q.trial1050)<=.01)==20
    assert sum(abs(abs(q.gap_old-.5)-abs(q.trial1050-.5))<=.01)==26
    a=get('leverage').query("group=='late' and cut==0.14 and alternative=='poly3_k3'")
    assert a.groups.tolist()==[64,33,11] and (a.groups==a.wins).all()
    print('Verified screen, two historical tests, reversals, width, forecast, rankings, TESS controls and release formats.')
    print('Of',len(new),'additional profiles,',int(h.valid),'had later measurements and',int(h.hits),'of the top',int(h.top_n),'passed.')
if __name__=='__main__':run()
