"""Offline verification. Recompute comparisons and enforce separation of the date panels."""
from pathlib import Path
import pandas as pd,numpy as np,json
from summary import collect
def read(n):return pd.read_csv(n+'.csv')
def run():
    c=read('counts')
    assert c.additional_input_rows.sum()==104480792
    assert c.iloc[-1].id_union==433736 and c.additional_series.sum()==436396
    assert c.fitted[:3].sum()==417720
    assert sum(read(n+'_log').tried.iloc[0] for n in ('gd4','gd3','blg3'))==417751
    a=collect('future');b=read('transfer');d=collect('day8150')
    assert len(set(a.name)|set(b.name)|set(d.name))==len(a)+len(b)+len(d)
    assert set(read('early_sample').name).isdisjoint(set(a.name)|set(b.name)|set(d.name))
    assert (a['last']<9400).all() and (a.start>=9400).all() and (a.test>=40).all()
    a['frozen']=collect('trials').frozen
    for u,n,points,f,q in [(a,2402,258358,1370,640),(b,351,143873,226,147),(d,645,83522,163,35)]:
        assert (len(u),u.test.sum(),sum(u.frozen<u.linear),sum(u.quad<u.linear))==(n,points,f,q)
    p=read('pairs').query('arcsec < 2')
    assert len(p)==20 and p.asgood100.sum()==0 and p.gain.min()>.07
    g=read('gaia_scores').drop_duplicates(['name','band'])
    assert g.n.sum()==645 and g.name.nunique()==6
    s=read('sky_inventory')
    assert s.name.nunique()==20 and len(s)==154 and not s.duplicated(['name','sector']).any()
    assert len(read('sky_time'))==4*(s.status=='reduced').sum()
    assert len(read('fields'))==len(json.loads(Path('fields.json').read_text()))==9
    for field in read('fields').itertuples():
        assert Path(field.evidence).exists() and Path(field.figure).exists()
    w=read('waves');assert len(w)==63
    for k,n in [('nullwaves',63),('null_late',61)]:
        v=read(k)
        assert len(v)==4*n and (v.draws==8192).all() and (v.family_ge>=v.local_ge).all()
    assert read('nullwaves').query("name=='OGLE-BLG-ECL-194940'").family_ge.tolist()==[4,5,4,2]
    z=read('orbits').query("test=='all' and eccentric and degree==1")
    assert np.allclose(z.au**3/z.period**2,z.mass_function)
    assert np.allclose(z.period,[5.82709,8.8631],atol=.0001)
    u=read('removals');assert len(u)==66 and u.success.all()
    v=u[u.name=='L07352'];assert len(v)==23 and v.U.between(15.15,15.24).all()
    assert np.isclose(read('common_clock').iloc[0].center,10.986204)
    assert read('../ephemerides/recovery').query('mission_step==0').trials.sum()==4096
    assert len(read('changes'))==69
    rv=read('velocities').pivot(index=['name','degree','eccentric'],columns='july',values='rv_kms')
    pred=read('rvstress').set_index(['name','degree','eccentric']).sort_index()
    assert np.allclose((rv[2030]-rv[2027]).sort_index(),pred.delta)
    assert pred.draws.sum()==4096
    assert (pred.loc['OGLE-BLG-ECL-194940'].delta.between(15.13,15.23)).all()
    split=read('split_fit').query('tag==194940')
    assert len(split)==16 and split.dv_kms.between(14.2,17.2).all() and split.period.between(5.78,5.93).all()
    q=read('halves').query("era=='4I' and name=='OGLE-BLG-ECL-194940'").copy()
    q['year']=np.floor((q.day-50)/365.25)
    r=q.pivot(index='year',columns='half',values='delay')
    assert len(r)==14 and abs(r.corr().iloc[0,1]-.985439)<1.e-5
    from depth import audit
    depths=audit().query("mode=='pdc'")
    assert len(depths)==27 and (depths.Kgt5+depths.Tgt5>0).all()
    assert sum((depths.Kgt5>0)&(depths.Tgt5>0))==24
    assert sum((depths.Kgt5>=2)&(depths.Tgt5>=2))==22
    print('Verified three date panels, timing fits, Gaia checks, blend controls and target records.')
if __name__=='__main__':run()
