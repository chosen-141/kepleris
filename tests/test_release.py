"""Invariants for published observational files and diagnostics."""
import json
from pathlib import Path
from xml.etree.ElementTree import parse
import numpy as np
import pandas as pd
from kepleris.validation.triplet import mismatch
from kepleris.validation.nulls import permutation

def test_timing():
    assert np.isclose(mismatch(np.array([1.,2.,3.+1/1440,7.])),1)
    assert np.isclose(mismatch(np.array([0.,1.,3.,6.])),0)

def test_blocks():
    a=permutation(np.arange(23),5,np.random.default_rng(52))
    assert np.array_equal(np.sort(a),np.arange(23))
    assert sum(np.diff(a)==1)>=18

def test_products():
    p=pd.read_csv("results/products.csv")
    f=pd.read_csv("research/focus/inputs.csv")
    fields=set(p.file)
    focus={s for s in f.filename if s.endswith('lc.fits')}
    assert not fields&focus
    assert len(fields)==len(p)
    d=json.loads(Path("docs/data.json").read_text())
    assert d["summary"]["curves"]==len(fields|focus)
    assert d["summary"]["injections"]==len(pd.read_csv("results/injections.csv"))
    assert not set(t['id'] for t in d['targets']) & {"TIC 92631388","TIC 38508792","TIC 469882717"}

def test_results():
    review=pd.read_csv('candidates/catalogue.csv')
    as_json=pd.read_json('candidates/catalogue.json')
    assert list(review.id)==list(as_json.id)
    assert np.allclose(review.period,as_json.period)
    raw=pd.read_csv('results/searches.csv')
    stats=json.loads(Path("results/summary.json").read_text())
    assert len(raw)==sum(stats[key]["curves"] for key in raw.stage.unique())
    assert not review.decision.isna().any()
    assert raw.snr.isna().sum()==stats['zero_noise_rows']
    for path in Path('candidates').glob('*.svg'):
        parse(path)

def test_control():
    df=pd.read_csv("results/control_search.csv")
    subset=df[df['mode']=='clean']
    assert set(subset.quarter)=={2,11}
    assert (abs(subset.tls/5.546083-1)<.001).all()
