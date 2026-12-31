"""Assemble one record per targeted TESS field and time series for the release."""
from audit import table as read
from project import catalog,code,V
from pathlib import Path
import numpy as np,pandas as pd,json
from joint import gap,clocks
def points():
    rows=[]
    def add(n,kind,t,y,err):
        rows.append([n,kind,float(t),float(y),float(err)])
    for n in ['S04686','L14013','L07352','S02454','S05247']:
        for t,y,s in zip(*clocks(n,2)):add(code(n),'OGLE',t,y,s)
        if n in ['S04686','L14013','L07352']:
            for r in read('grid').query('width==.024 and ap==0').itertuples():
                if r.name==n:add(code(n),'TESS',r.time,r.gap,(r.p84-r.p16)/2)
    for r in read('seasons').query('k==2 and good').itertuples():
        if r.name.endswith(('116892','197919','074538','139689')):add(r.name,'OGLE',r.t,r.sep,r.se)
    for r in read('bgap').query('ap==0').itertuples():add('OGLE-BLG-ECL-116892','TESS',r.time,r.gap,r.se)
    for r in read('gdpoints').query('k==2').itertuples():add(r.name,'TESS' if r.src.startswith('T') else 'OGLE',r.t,r.gap,r.se)
    d=pd.DataFrame(rows,columns='name survey t gap error'.split()).sort_values(['name','t'])
    d.to_csv('track.csv',index=False,float_format='%.8g')
    return d
def records():
    tracks=points()
    astr=catalog()
    table=[]
    def add(n,r,tag,secs,typ,val,unit,prior,source,caveat,action):
        z=tracks[tracks.name==n]
        table.append(dict(name=n,ra=round(float(r.ra),7),dec=round(float(r.dec),7),period=round(float(r.P),8),sector=' '.join(map(str,sorted(map(int,secs)))),sample=typ,metric=unit,estimate=round(float(val),8),status=tag,known=prior,table=source,first=round(z.t.min(),3)if len(z)else np.nan,last=round(z.t.max(),3)if len(z)else np.nan,caution=caveat,followup=action))
    for n in ['116892','197919','074538','139689']:
        name='OGLE-BLG-ECL-'+n
        c=read('bulgetargets').set_index('name').loc[name]
        q=read('bquality');u=read('blgmodel');z=u[(u.tag==int(n))&(u['mode']=='all')].iloc[0]
        add(name,c,'Cross-survey timing' if n=='116892'else 'OGLE lead',q[q.usable&(q.tag==int(n))].sector,'Bulge',z.U,'geometric U (yr)','OGLE binary, priority open','blgmodel.csv','Partial arc, crowding and model degeneracy. Long U values can be virtually unconstrained.','Time both branches with resolved multicolour images.')
    for n,prior in [('S04686','Hong 2015'),('L07352','OGLE binary, MACHO 23.4150.200'),('L14013','Zasche 2020'),('S02454','Hong 2016'),('S05247','Hong 2016'),('L06746','OGLE field with two periods')]:
        q=read('quality').rename(columns={'target':'name'})if n[0]=='L'else read('smcquality')
        status='Period revision test' if n=='S04686'else 'Cross-survey timing' if n in ['L07352','L14013']else 'Ambiguous TESS timing'
        v=read('disks')
        x=v[(v.name==n)&(v.stage=='all')&(v.variant=='default')&(v.fixed==0)]
        add(code(n),astr.loc[code(n)],status,q[q.usable&(q.name==n)].sector,'Clouds',x.U.iloc[0]if len(x)else 1.369465,'geometric U (yr)' if len(x)else 'second period (d)',prior,'disks.csv' if len(x)else 'timing.csv','Blend and profile evolution. Model spread exceeds local fitting precision.','Resolve the field, measure both minima and obtain radial velocities.')
    q=read('gquality')
    for r in read('gdsplit').drop_duplicates('name').head(16).itertuples():
        sub=q[(q.name==r.name)&q.usable].id.str.split('-s').str[-1]
        j=read('gdtime');a=j[(j.name==r.name)&j.good&(j.ap==0)&(j['shape']==2)]
        add(r.name,r,'TESS timing available' if len(a)else 'Weak TESS timing',sub,'Disk timing',r.D,'OGLE gap change (cycles)','OGLE binary, priority open','gdsplit.csv','Uneven phase coverage, period alias or sparse arc.','Repeat measurements on different nights and compare the two eclipse widths.')
    q=read('diskquality');u=read('diskchecks').set_index('name');known=read('known')
    for r in read('second').head(20).itertuples():
        sub=q[(q.name==r.name)&q.usable].id.str.split('-s').str[-1]
        d=u.loc[r.name];prior='Zasche 2019 list' if r.name in set(known.name)else 'OGLE system, second source uncertain'
        ref=pd.Series({'P':1/r.f,'ra':r.ra,'dec':r.dec})
        add(r.name,ref,'Residual screen',sub,'Second frequency',d.best,'trial frequency (/d)',prior,'diskchecks.csv','Daily alias, variable neighbour, pulsation or partial subtraction.','Fit nearby Gaia sources and check the waveform at twice the trial period.')
    d=pd.DataFrame(table)
    assert len(d)==d.name.nunique()==46
    d.to_csv('catalog.csv',index=False)
    Path('catalog.json').write_text(json.dumps(json.loads(d.to_json(orient='records')),indent=2,ensure_ascii=False)+'\n')
    return d
if __name__=='__main__':records()
