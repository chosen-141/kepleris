"""Check follow-up tables using only the frozen checkout."""
import numpy as np,pandas as pd
def read(k):return pd.read_csv(k+'.csv')
d=read('tess3437')
assert len(d)==32 and d.sector.nunique()==8
assert (d.cycle>d[['line','quad']].max(axis=1)).all()
assert d.query('aperture==0').n.sum()==49788
b=read('challenge').query('aperture==0')
assert b.n.sum()==86531 and len(b)==14
assert (b.cycle>b[['line','quad']].max(axis=1)).groupby(b.name).sum().tolist()==[5,6]
q=read('unbinned')
assert len(q)==72 and q.converged.all()
t=q.pivot(index=['name','fold'],columns='model',values='median_mmag')
assert (t.circle<t[['steady','quadratic','spot','opposite']].min(axis=1)).all()
p=read('phase_plot')
for (name,h),g in p.groupby(['name','harmonic']):
    x,y=g.predicted_min.values,g.measured_min.values
    r=read('space_compare').query("name==@name and harmonic==@h and aperture==0 and model=='binned'").iloc[0]
    assert abs(x@y/(x@x)-r.scale)<1.e-5
    assert abs(np.std(y-x)*60-r.rms_cycle)<.01
assert read('omit_year').scale.min()>.6
print('Checked image, timing and raw fit comparisons')
