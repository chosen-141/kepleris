"""Match fresh watchlists to OGLE-II EB identifiers and published secondary phases."""
from position import *
from bridge import oldremarks
def run():
    ii=[]
    for label in ('lmc','smc'):
        with (gzip.open(D/'lmc2e.gz','rt') if label=='lmc' else (D/'smc2e').open())as f:
            for line in f:
                p=line.split()
                if not p or not p[0].isnumeric():continue
                ii.append((p[2],p[1],coord(p[3])*15,coord(p[4]),float(p[7]),float(p[11]),p[16]))
    g=pd.DataFrame(ii,columns='source field ra dec Pold gap_old type'.split())
    a=pd.concat([pd.read_csv(f) for f in Path('atlas').glob('changing*.csv')]+[pd.read_csv('priorities.csv')]).set_index('name')
    tree=cKDTree(xyz(g.ra,g.dec))
    d,i=tree.query(xyz(a.ra,a.dec))
    h=g.iloc[i].drop(columns=['ra','dec']).set_index(a.index)
    u=a[['old','ra','dec','P','note']].join(h).assign(arcsec=d*206264.806)
    u['III_note']=u.old.map(oldremarks())
    rot=pd.read_csv('rotations.csv').set_index('name')
    advance=(1050-6400)*2*np.pi/(365.25*rot.U)
    u['trial1050']=.5+rot.ec*np.cos(advance)+rot.es*np.sin(advance)
    u['trial_orbit']=rot.U
    u['deltaP']=abs(u.Pold/u.P-1)
    u['same']= (u.arcsec<1)&(u.deltaP<.005)
    u=u[u.same|u.index.isin(rot.index)|u.index.isin(pd.read_csv('priorities.csv').name)].copy()
    cols=['source','field','Pold','type','gap_old','deltaP']
    for c in cols:u.loc[u.arcsec>=1,c]=np.nan
    u.to_csv('legacy.csv',float_format='%.8g')
    print('OGII aligned',sum(u.same),'rotation',sum(u.same&u.trial1050.notna()))
    print(u.loc[u.same&u.trial1050.notna(),['P','source','Pold','gap_old','trial1050']].round(4).head(15).to_string())
    print(u.loc[['OGLE-LMC-ECL-14013','OGLE-LMC-ECL-07352'],['P','source','Pold','gap_old','trial1050','arcsec']])
if __name__=='__main__':run()
