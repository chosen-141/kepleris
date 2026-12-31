"""Verify public field counts, time predictions, links and embedded figures offline."""
from pathlib import Path
import json,re
import pandas as pd
import numpy as np
from xml.etree import ElementTree
def run():
    read=lambda n:pd.read_csv(n+'.csv')
    base=Path('../..')
    docs=['NEXT.md','research/priority/README.md','research/newworlds/README.md']+[str(p.relative_to(base)) for p in (base/'research/next').glob('*.md')]
    for f in docs:
        p=base/f
        for link in re.findall(r'\]\(([^)]+)\)',p.read_text()):
            if not link.startswith(('https:','http:','#')):assert (p.parent/link.split('#')[0]).exists(),(f,link)
    fields=read('catalog');data=json.loads(Path('catalog.json').read_text());g=read('track')
    assert len(data)==len(fields)==fields.name.nunique()==46
    assert list(fields.name)==[q['name']for q in data]
    web=json.loads(Path('web.json').read_text())
    assert len(web)==14
    assert Path('web.json').read_text().strip() in (base/'docs/index.html').read_text()
    for q in web:
        z=g[g.name==q['name']]
        assert len(q['points'])==len(z)>2
        assert np.allclose(np.array(q['points'],object)[:,2].astype(float),100*z.gap,atol=.0001)
        assert len(q['curve'][0][1])==128
    for name in ['turns','two','prediction','exercise','reversal']:
        ElementTree.parse(name+'.svg')
    forecast=read('forecast')
    assert len(forecast)==24
    a=forecast.merge(fields[['name','period']])
    assert np.allclose(a.gap,(a.secondary-a.primary)/a.period)
    assert np.all((a.gap>=a.low)&(a.gap<=a.high))
    q=read('robustness').query('block==-1')
    for r in q.itertuples():
        b=a[a.name.str.startswith('OGLE-'+r.name[0])&a.name.str.endswith(r.name[1:])].sort_values('orbit')
        assert np.max(abs(b.gap.values[[1,3]]-np.array([r.pred11700,r.pred12400])))<.0008
    x=read('gdjoint').query('omit and k==2 and floor==.0015')
    assert len(x)==10
    for v in ('guess','line','parabola'):print(v,np.median(abs(x[v]-x.actual)))
    print(len(docs),'documents checked')
if __name__=='__main__':run()
