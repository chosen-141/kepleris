"""Cross-study evidence index, one record per interpretation or trial period."""
import pandas as pd,numpy as np
def make():
    rows=[]
    def add(name,ra,dec,status,P,time,band,table,fact,alt,test,extra=''):
        rows.append(dict(target=name,ra_deg=ra,dec_deg=dec,interpretation=status,period_d=P,epoch_or_window=time,data=band,evidence=table,measurement=fact,alternatives=alt,follow_up=test,also=extra))
    sparse=pd.read_csv('sparse_prior.csv').set_index('name')
    checks=pd.read_csv('sparse_stress.csv')
    for target in ['OGLE-LMC-ECL-14013','OGLE-LMC-ECL-01916','OGLE-LMC-ECL-19727']:
        r=sparse.loc[target];d=checks[(checks.name==target)&(checks.k==2)].set_index('block')
        gap=d.loc['gap','sep']
        add(target,r.ra,r.dec,'changing eclipse spacing',r.P,'HJD-2450000 centers %.1f to %.1f'%(r.old_center,d.loc['gap','t']),'OGLE-III and IV, I','SPARSE.md','Broad III, early IV and intermediate IV gaps %.4f, %.4f, %.4f cycles'%(r.old_gap,r.phase,gap),'Apsidal motion, profile evolution or blending','Time both eclipse centers with simultaneous comparison stars',r.old)
    cross=pd.read_csv('cross.csv').set_index('name')
    for r in pd.read_csv('rotations.csv').itertuples():
        add(r.name,r.ra,r.dec,r.classification,r.P,'HJD-2450000 centers %.1f–%.1f'%(r.start_center,r.end_center),r.survey,'rotations.csv','%.3f yr trial, phase at HJD 2461700 %.4f'%(r.U,r.phase11700),r.alternate,r.test,r.old)
    gaia=pd.read_csv('gaia.csv',dtype={'source_id':str}).set_index('target')
    for code,rate in [('S09446',-7952.40),('L45447',-30.94),('L30241',-99.81)]:
        name='OGLE-'+code[0]+'MC-ECL-'+code[-5:];a=cross.loc[name]
        b=pd.read_csv('population.csv').set_index('name').loc[name]
        add(name,a.ra,a.dec,'changing photometric period',b.P,'HJD 2457700','OGLE I,V and TESS sectors in sectors.csv','predictions.csv','%.2f s/yr near reference epoch'%rate,'Shape evolution, true period change, crowding','Time both minima and obtain phase-resolved spectra','Gaia DR3 '+gaia.loc[code].source_id)
    for r in pd.read_csv('secondaries.csv').itertuples():
        important=r.name.endswith('06746')
        add(r.name,r.ra,r.dec,'moving secondary pair' if important else 'secondary clock lead',r.trialP,'HJD %.6f'%(2450000+r.ref),'OGLE-IV, III where available','drift.csv'if important else 'fluxfits.csv','Other catalogue period %.7f days'%r.primary,'Blend, multiple system, alias or structure in the dominant clock','Resolve source and repeat both phase folds',cross.loc[r.name].old)
    add('KOI-972.02',282.000422345,48.5422571461,'known planet candidate',7.82192464025,'BJD 2455723.037737362','Kepler and TESS','../orbits/README.md','54.13 ± 16.15 ppm in TESS','Pulsation, alternative host, correlated noise','Recover on independent pixels at predicted times','KIC 11013201, TIC 48031665')
    add('Kepler-192 peak B',287.91793856,45.59288246,'unverified search peak',33.339248072,'BKJD 128.99013548','Kepler and TESS','../confirm192/README.md','92.3 ppm in original fit','Target-specific noise or blend','Use new high-precision data at frozen phase','KIC 9146018, KOI-584')
    add('KIC 9145984',287.89798,45.56871,'fails randomized-search check',37.998,'BKJD 134.20138675','Kepler','../confirm192/FIELD.md','30 of 33 restored windows positive','Search selection and time-correlated noise','Repeat the full search on new data','Gaia DR3 2130243378695971072')
    add('Kepler-100 dip',291.3861294,41.9901394,'likely detector artifact',None,'BKJD 389.32174','Kepler Q4','../k100/README.md','Wing deficit about 97 ppm relative to a stellar loss','Defect or mixture with smaller stellar component','Use as a saturated-column negative control','KIC 6521045, KOI-41')
    d=pd.DataFrame(rows);d.to_csv('evidence.csv',index=False,float_format='%.12g')
    d.to_json('evidence.json',orient='records',indent=1,double_precision=12)
    print(len(d),d.target.nunique())
if __name__=='__main__':make()
