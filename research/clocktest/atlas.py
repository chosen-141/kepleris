"""Build the prediction section from frozen tables. The atlas runs entirely offline."""
from pathlib import Path
import pandas as pd,json,re
p=Path('../../docs/index.html')
s=p.read_text()
s=re.sub(r'<!-- prediction begin -->.*?<!-- prediction end -->\n','',s,flags=re.S)
s=s.replace('class="skip" href="#archive"','class="skip" href="#prediction"').replace('<nav><a href="#archive">Timing','<nav><a href="#prediction">Timing')
s=s.replace('<h1>When eclipses run early and late</h1>','<h2>When eclipses run early and late</h2>\n<p class="details">Hong et al. (2022) already reported a 9.5-year modulation for BLG-280041. Its recovery here does not establish the cause.</p>')
rows=[]
q=pd.read_csv('merger_full.csv')
k=pd.read_csv('period_change.csv').query('K==5').set_index('name')
t=pd.read_csv('satellite_phase.csv').query('aperture==0 and length==2')
for n in sorted(q.name.unique(),key=lambda n:({'218952':0,'314826':1,'151250':2}.get(n[-6:],3),n)):
    values=[[int(round(r.day)),round(r.residual/60,2),round(r.err/60,2),'I'] for r in q[q.name==n].itertuples()]
    values += [[int(round(r.day)),round(r.measured/60,2),round(r.jack/60,2),r.sector] for r in t[t.name==n].itertuples()]
    rows.append([n[-6:],values,[round(k.loc[n,f],2)for f in ['change','expected']] if n in k.index else []])
block=Path('view.html').read_text().replace('@@records@@',json.dumps(rows,separators=(',',':')))
records=[]
for n in ['20642','05057','02828']:
    a=pd.read_csv('cloud_models.csv').query("model=='cycle'")
    v=a[a.name.str.endswith(n)].iloc[0]
    b=pd.read_csv('smc_seasons.csv' if n=='02828' else 'historical.csv')
    m=b[b.name.str.endswith(n)].groupby('k')[['day','observed']].mean()
    c=pd.read_csv('cloud_shifts.csv').query('half==-1')
    z=c[c.name.str.endswith(n)][['day','phase']]
    records.append([v['T'],*[v[k]*v.P*1440 for k in ['const','slope','cos','sin']],[[int(round(t)),round(y*v.P*1440,3)]for t,y in [*m.values,*z.values]]])
block=block.replace('<div class="links">',Path('ribbon.html').read_text().replace('@@long@@',json.dumps(records))+'<div class="links">')
ph=pd.read_csv('phase_plot.csv')
pts=[[int('LMC' in r.name),r.harmonic,r.sector,round(r.predicted_min,2),round(r.measured_min,2)]for r in ph.itertuples()]
block=block.replace('<div id="orbitTest"',Path('comparison.html').read_text().replace('@@phase@@',json.dumps(pts))+'<div id="orbitTest"')
s=s.replace('<main>\n','<main>\n'+block)
p.write_text(s)
