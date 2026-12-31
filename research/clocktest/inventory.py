"""Deduplicate input series separately from successful tests. Exclude catalogue-only rows."""
from fetch import *
from common import merged
from stars import load,cat
from glob import glob
def main():
    items={}
    def add(n,k,num):
        if num>0:items[n,k]=num
    for f in glob('input_?.csv')+['hong_input.csv','control_input.csv','merger_input.csv','direct.csv','merger_v.csv','direct_v.csv']:
        for r in pd.read_csv(f).itertuples():add(r.name,'4'+r.band,r.count)
    for r in pd.read_csv('long_coverage.csv').itertuples():add(r.name,'3I',r.nIII)
    from stars import curve
    for n in ['OGLE-BLG-ECL-200302','OGLE-BLG-ECL-314826']:
        import older
        data=older.read(n) if n.endswith('314826') else curve(n,3)
        add(n,'3I',len(data[0]))
    di=merged('4')
    for field in ['LMC','SMC','GD']:
        if field=='GD':d=load('gd',4).set_index('name').join(cat('gd'))
        else:d=di[di.index.str.contains(field)].rename(columns={'D1':'A','D2':'B'})
        d=d[(d.band=='I')&(d.n>=(800 if field=='LMC' else 600))&(d.P>=.15)&(d.P<6)&(d.A>.065)&(d.B>.015)&d.E.notna()]
        for n,r in d.iterrows():add(n,'4I',r.n)
        print(field,len(d))
    for r in pd.read_csv('cloud_test.csv').itertuples():
        for b in ['3I','4V']:
            count=getattr(r,'n'+b)
            if count>=42:add(r.name,b,count)
    for f in ['space','forced','all_tess']:
        d=pd.read_csv(f+'.csv')
        for r in d.itertuples():
            if f=='all_tess':add(r.name,'TESSs'+str(r.sector),r.n);continue
            add(r.name,'TESS'+r.band if r.band.startswith('s')else 'Gaia'+r.band,r.n)
    if Path('external.csv').exists():
        for r in pd.concat([pd.read_csv(k+'.csv')for k in ['external','smc_check']]).itertuples():
            if r.band in ('g','bp','rp'):k='Gaia'+r.band
            elif r.band in ('red','blue'):k='MACHO'+r.band
            elif r.band=='3V':k='3V'
            else:k='2'+r.band
            add(r.name,k,r.n)
    a=pd.DataFrame([[n,k,num] for (n,k),num in items.items()],columns=['name','key','rows'])
    a['survey']=a.key.str.replace('TESSs[0-9]+','TESS',regex=True)
    a['region']=a.name.str.split('-').str[1]
    rows=[]
    for reg,g in [*a.groupby('region'),('all',a)]:
        for catname,h in [*g.groupby('survey'),('all',g)]:
            rows.append([reg,catname,h.name.nunique(),len(h),int(h.rows.sum())])
    pd.DataFrame(rows,columns='field source objects series input_points'.split()).to_csv('counts.csv',index=False)
    print([row for row in rows if row[0]=='all' or row[1]=='all'])
    print('new IV panel',pd.read_csv(X/'inputs.csv')['count'].sum())
    print('32',pd.read_csv('merger_input.csv')['count'].sum())
if __name__=='__main__':main()
