"""Conservative counts for the principal new sweeps. Do not add overlapping substudies."""
from bridge import *
def run():
    a=catalog();v=a[a.subtype=='NC'].join(oldcat(),on='old')
    v['dist']=np.linalg.norm(xyz(v.ra,v.dec)-xyz(v.ra0,v.dec0),axis=1)*206264.806
    ids=set(pd.read_csv(C/'split.csv').name)
    counted=[];allrows=0;earlier=set();extrows=0
    for r in v.itertuples():
        t=series(r.Index)[0]
        allrows+=len(t)
        if not np.isfinite(r.P+r.E) or r.P<=0:continue
        if t.searchsorted(7400)>=90:counted.append(r.Index)
        if r.Index in ids and r.dist<1 and r.old not in earlier:
            s=series(r.Index,'3I')[0]
            if len(s)>=150:
                earlier.add(r.old);extrows+=len(s)
    assert set(counted)>=ids
    other=set(pd.read_csv('population.csv').name)|set(pd.read_csv('waveforms.csv').name)
    named=set(counted)|other
    kic={9146018}
    kc=pd.concat([pd.read_csv('../confirm192/inputs/control'+str(i)+'.csv') for i in (0,1)])
    kic.update(kc.kic)
    kepler=0
    for study,table,field,what in [('orbits','manifest','cadence',['LC','SC','TESS']),('k100','inventory','kind',['LC','SC','TESS'])]:
        x=pd.read_csv('../'+study+'/'+table+'.csv')
        kepler+=sum(x[field].isin(what));kic.update(x.kic)
    exposures=pd.read_csv('../confirm192/exposures.csv')
    tess=pd.read_csv('tess.csv')
    cut=int(tess.query("pcs==5 & ap==0 & group=='all'").sectors.sum())
    products=int(kepler+kc.file.nunique()+sum(exposures.status=='used')+cut)
    o=dict(NC=len(v),photometry=allrows,screened_early=len(counted),screened_both=len(ids),old_eligible=len(earlier),old_rows=extrows,other_IV=len(other-set(counted)),OGLE_distinct_IV=len(named),Kepler_distinct=len(kic),space_products=products,total_targets=len(named)+len(kic),minimum_series=len(named)+len(earlier)+products)
    print(o)
    Path('counts.json').write_text(json.dumps(o,indent=2)+'\n')
if __name__=='__main__':run()
