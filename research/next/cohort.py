"""Assemble the independent cohort and illustrate a post hoc follow-up."""
from charts import plt,save,style,blue,red,green,navy,grey,rd,gap
import pandas as pd
import numpy as np

def assemble():
    a=rd('gdsplit').iloc[16:].set_index('name')
    q=rd('reserved_quality')
    u=q[q.usable].copy()
    u['sector']=u.id.str.split('-s').str[-1].astype(int)
    sectors=u.groupby('name').sector.agg(lambda s:' '.join(map(str,sorted(s))))
    pairs=rd('reserved_pairs').query("window=='late'").set_index('name')
    sources=rd('reserved_positions').groupby('name').offset.max()
    x=a[['ra','dec','P']].rename(columns={'P':'period'}).join(sectors).join(pairs).join(sources.rename('max_offset_arcsec'))
    x['sample']='Disk validation'
    x['metric']='Late gap (cycles)'
    x['estimate']=x.gap
    x['status']=np.where(x.gap.isna(),'Failed timing cuts',np.where(x.trend_error<x.const_error,'Trend closer','Constant closer'))
    x['known']='OGLE binary, priority open'
    x['table']='reserved_pairs.csv'
    x['first']=x.ta
    x['last']=x.time
    x['caution']='Selected with OGLE. An unmeasured gap is not evidence of disappearance.'
    x['followup']='Measure both branches in resolved images and test curvature.'
    x.loc['OGLE-GD-ECL-005881','followup']='Test for a new gap below half an orbit with resolved photometry.'
    x.to_csv('reserved_catalog.csv',float_format='%.9g')
    base=rd('catalog')
    y=pd.concat([base,x.reset_index()[base.columns]],ignore_index=True)
    assert len(y)==y.name.nunique()==81
    y.to_json('all_fields.json',orient='records',indent=2,double_precision=10)
    y.to_csv('all_fields.csv',index=False,float_format='%.10g')
    return x

def plot(x):
    fig,(a,b)=plt.subplots(1,2,figsize=(11.7,6),gridspec_kw={'width_ratios':[1,1.35]})
    fig.subplots_adjust(top=.755,bottom=.17,wspace=.36,left=.10,right=.975)
    fig.text(.05,.91,'The biggest forecast error points to a reversal',fontsize=19,weight='bold')
    fig.text(.05,.845,'35 new disk fields   /   25 passed the late timing cuts   /   13 favoured the linear trend',fontsize=11,color=grey)
    s=(100*(x.const_error-x.trend_error)).dropna().sort_values()
    a.set_title('Which forecast was closer?',loc='left')
    a.barh(np.arange(len(s)),s,color=[green if t>0 else red for t in s],height=.75)
    a.set_yticks([0,1,2,3,12,21,22,23,24],[s.index[j][-6:] for j in [0,1,2,3,12,21,22,23,24]],fontsize=8)
    a.axvline(0,c=navy,lw=.9)
    a.set_ylim(-1,len(s))
    a.text(-4.65,19,'Constant\ncloser',color=red,weight='bold')
    a.text(.23,2,'Trend\ncloser',color=green,weight='bold')
    a.set_xlabel('Absolute error saved by trend (% of orbit)')
    b.set_title('OGLE-GD-ECL-005881  /  1.819-day orbit',loc='left')
    style(b)
    r=x.loc['OGLE-GD-ECL-005881']
    b.scatter([r.ta,r.tb],100*np.array([r.sepa,r.sepb]),marker='o',s=42,color=blue,zorder=4,label='OGLE averages')
    b.plot([r.ta,r.time],100*np.array([r.sepa,r.pred]),ls=':',c=grey,lw=1.8,label='Two-point trend')
    h=rd('reversal_models')
    t=np.arange(3600,11801,20)
    for m,c,label in [('base',green,'Full OGLE fit'),('early',red,'Earlier OGLE fit')]:
        z=h[h['mode']==m].iloc[0]
        b.plot(t,100*gap(t,6000,z.e,np.degrees(z.w),z.U,z.i),c=c,lw=2,label=label)
    d=rd('reversal_tess')
    for ok,mark in [(True,'TESS passing'),(False,'TESS flagged')]:
        g=d[(d.ap==0)&(d['shape']==2)&(d.good==ok)]
        b.errorbar(g.t,100*g.gap,yerr=100*g.se,fmt='D',ms=5,mfc=navy if ok else 'white',color=navy,label=mark,elinewidth=1,zorder=4)
    b.set_ylim(39,66)
    b.set_xlabel('Observation day (JD − 2,450,000)')
    b.set_ylabel('Gap between eclipses (% of orbit)')
    b.legend(loc='lower left',ncol=2,fontsize=8.6,frameon=False)
    fig.text(.05,.043,'The seven sector fits are exploratory. The straight line missed by 5.76 hours. The two geometric fits use different OGLE cutoffs.',color=grey,fontsize=9)
    save(fig,'reversal')
if __name__=='__main__':plot(assemble())
