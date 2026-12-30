"""Measure the centroid of the modulated light, check neighbours, and audit coordinates."""
from space import *
from inventory import xyz
from baseline import least_squares
from scipy.spatial import cKDTree
from getmore import paths
import gzip,re
def mapfit(v):
    a=np.load(D/(v+'-proj.npz'))
    files=[];rows=[]
    for p in sorted(D.glob(v+'-s*.fits')):
        with fits.open(p)as h:
            if not np.any((h[1].data['QUALITY']==0)&np.isfinite(h[1].data['FLUX']).all(axis=(1,2))):continue
        files.append(p)
    assert len(files)==len(a['maps'])
    for i,p in enumerate(files):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            W=WCS(fits.getheader(p,2))
        x,y,M=[a[k][i] for k in ['x','y','maps']]
        use=(x*x+y*y)<3.3**2
        def cost(par):
            X,Y,s,amp,base=par
            return (M-base-amp*np.exp(-.5*((x-X)**2+(y-Y)**2)/s**2))[use]
        start=[0,0,.75,max(1,np.max(M[use])),0.]
        sol=least_squares(cost,start,bounds=([-2.2,-2.2,.4,0,-np.inf],[2.2,2.2,1.4,np.inf,np.inf]),loss='soft_l1',f_scale=start[3]*.08)
        u,w,s,amp,base=sol.x
        east,north=W.pixel_scale_matrix@np.array([u,w])*3600
        rows.append(dict(target=v,sector=int(p.name.split('-s')[1].split('.')[0]),east=east,north=north,pixels=np.hypot(u,w),
             peak=amp,sigma=s,rms=np.std(sol.fun),sn=a['num'][i,0]/np.sqrt(a['den'][i,0])))
    return rows
def matches():
    rows=[]
    for name,url in paths():
        if name.startswith('more'):continue
        for line in (D/name).read_text(errors='ignore').splitlines():
            p=line.split()
            if not p or not p[0].startswith('OGLE'):continue
            if name.endswith('-hb'):
                ra=':'.join(p[2:5]);dec=':'.join(p[5:8])
            else:
                m=re.search(r'(\d\d?:\d\d:\d\d\.\d+)\s+([+-]\d\d:\d\d:\d\d\.\d+)',line)
                if not m:continue
                ra,dec=m.groups()
            rows.append((name,p[0],coord(ra)*15,coord(dec)))
    for label in ['lmc','smc']:
        f=gzip.open(D/'lmc2e.gz','rt') if label=='lmc' else (D/'smc2e').open()
        for line in f:
            p=line.split()
            if not p or not p[0].isnumeric():continue
            rows.append((label+'-II',p[2],coord(p[3])*15,coord(p[4])))
    g=pd.DataFrame(rows,columns='group object ra dec'.split())
    a=catalog()
    tree=cKDTree(xyz(g.ra,g.dec))
    d,i=tree.query(xyz(a.ra,a.dec))
    sel=a.assign(other=g.object.to_numpy()[i],sep=d*206264.806)
    n=sel[sel.sep<=1.].groupby(sel.other[sel.sep<=1.].str.split('-').str[2]).size()
    print(len(g),sum(sel.sep<=1.),n.to_dict())
    x=pd.read_csv('../magellanic/additional.csv')
    keys=clocks().index.union(x.name).union([code(v) for v in focus])
    z=sel.loc[keys,['ra','dec','old','other','sep']].copy()
    text=(D/'Zasche.txt').read_text()
    z['Zasche_text']=[any(str(k).replace('OGLE-','OGLE ') in text for k in [name,old] if pd.notna(k))for name,old in zip(z.index,z.old)]
    z.to_csv('cross.csv',float_format='%.8g')
    g.groupby('group').size().to_csv('coverage.csv',header=['n'])
    print('close',z.loc[z.sep<1,['other','sep']].head(5))
def gaia():
    rows=[]
    for v in focus:
        f=D/(v+'-n0')
        if not f.exists():continue
        g=pd.read_csv(f,dtype={'source_id':str})
        r=catalog().loc[code(v)]
        g['dist']=np.hypot((g.ra-r.ra)*np.cos(np.radians(r.dec)),g.dec-r.dec)*3600.
        d=g.nsmallest(2,'dist')
        rows.append(dict(target=v,**d.iloc[0].to_dict(),n10=sum(g.dist<10),next_arcsec=d.dist.iloc[1] if len(d)>1 else np.nan))
    pd.DataFrame(rows).to_csv('gaia.csv',index=False,float_format='%.10g')
if __name__=='__main__':
    a=pd.DataFrame([row for v in focus[:3] for row in mapfit(v)])
    a.to_csv('positions.csv',index=False,float_format='%.8g')
    print(a.groupby('target')[['east','north','pixels','sigma']].median())
    gaia();matches()
