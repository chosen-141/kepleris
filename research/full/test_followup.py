"""Offline integrity checks and small folding algorithm regressions."""
from pathlib import Path
import numpy as np
import pandas as pd
import subprocess, shutil, json, pytest, importlib.util
directory=Path(__file__).parent
spec=importlib.util.spec_from_file_location('fullsearch',directory/'search.py')
search=importlib.util.module_from_spec(spec)
spec.loader.exec_module(search)
def read(name):
    return pd.read_csv(directory/(name+'.csv'))

def test_calendars():
    table=read('ephemeris')
    fit=table.query('sample=="both" and hours==2.56 and baseline_order==2').iloc[0]
    assert fit.segments==27 and fit.events==250
    assert fit.period_low < fit.period < fit.period_high
    assert abs(fit.period-5.546085)<.000002
    assert abs(133.50348+2454833-2457000+2033.49652)<1.e-8
    assert read('timings').oc_min.abs().max()<36

def test_disjoint_product_counts():
    x=read('systems')
    assert len(x)==x.sha256.nunique()==569
    assert x.file.str[4:13].nunique()==32
    assert read('ledger')['count'].sum()==1744
    assert (read('sources').bytes>0).all()

def test_forecasts():
    p=read('projection').query('flux=="PDC"').pivot(index='q',columns='model',values='mse')
    assert len(p)==17
    assert (p['orbital+free']<p.orbital).all()
    ext=read('external')
    assert ext.error_free.mean()>ext.error_fixed.mean()
    x=json.loads((directory/'phase.json').read_text())
    assert 540<x['beat_days']<570

def test_spatial():
    p=read('pixels')
    b=p.dropna(subset=['binary_px'])
    assert len(b)==6 and (b.binary_px<b.target_px).all()
    assert p.loc[p.kic==7515679,'events'].sum()==201
    assert read('nightly').n.sum()==40

def test_signed_search_and_recovery():
    a=read('peaks')
    assert set(a.sign)=={-1,1}
    assert a.groupby(['kic','sign']).size().eq(10).all()
    assert a.groupby('kic').first().trials.sum()==13762496
    for v in ('controls','capped'):
        x=read(v)
        assert (x.period_match==(abs(x.found_days/x.koi_days-1)<.01)).all()
        assert (x.also_epoch==(x.period_match&(x.phase_offset_h<x.koi_hours/2))).all()
    assert read('shuffle').groupby('kic').size().eq(32).all()

@pytest.mark.skipif(not shutil.which('g++'),reason='Requires a C++ compiler')
def test_fold_at_noninteger_period(tmp_path):
    lib=tmp_path/'trial.so'
    subprocess.run(['g++','-O2','-fPIC','-shared',str(directory/'fold.cpp'),'-o',str(lib)],check=True)
    t=np.arange(10000); p=28.737
    w=(t%139>12).astype(float)
    transit=abs((t-6+p/2)%p-p/2)<1.5
    y=np.where(transit,-1.,0.)*w
    y-=y.sum()/w.sum()*w
    for sign,col in [(1,1),(-1,4)]:
        a=search.fftsearch(sign*y,w,lib,25,36)
        row=a[a[:,col].argmax()]
        assert abs(row[0]-p)<.01
        assert abs(row[col+1]-6)<1

def test_neighbours():
    x=read('neighbours')
    assert len(x)==511 and x.target.nunique()==482
    assert x.disposition.isna().sum()==79
    assert x.disposition.dropna().str.replace('FALSE POSITIVE','',regex=False).str.strip(',').eq('').all()
    v=read('pair_pixels')
    for _,g in v.groupby('cut'):
        assert len(g)==34 and (g.to_eb_px<g.to_target_px).sum()==33
    assert (read('pairs_files').bytes>0).sum()==34

def test_rule_applied_without_using_period():
    for suffix in ('','2'):
        m=read('combined'+suffix).set_index('kic').sort_index()
        a=read('short'+suffix).set_index('kic').sort_index()
        b=read('capped'+suffix).set_index('kic').sort_index()
        assert np.allclose(m.score,np.maximum(a.score,b.score))
        assert np.allclose(m.found_days,np.where(a.score>b.score,a.found_days,b.found_days))
        assert m.also_epoch.sum()==(27 if suffix else 31)
    assert not set(read('combined').name)&set(read('combined2').name)
    assert read('quick').groupby('kic').first().trials.sum()==13759808
