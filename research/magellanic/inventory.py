"""Counts, ranges and adjacent-pair smoothness of all OGLE streams independently."""
from common import *
from numba import njit
from scipy.spatial import cKDTree
@njit(cache=True)
def stats(data,starts,counts):
    out=np.zeros((len(starts),7))
    for i in range(len(starts)):
        a=starts[i];d=data[a:a+counts[i]]
        m=d['m']*1e-3
        s=d['s']*1e-3
        q=(s>0)&(s<=.3)&(m>9)&(m<25)
        m=m[q];n=len(m)
        out[i,0]=n
        if n==0:continue
        med=np.median(m)
        out[i,1]=med;out[i,2]=np.median(np.abs(m-med))
        out[i,3]=np.median(s[q])
        out[i,4]=np.max(m)-np.min(m)
        if n>1:
            out[i,5]=np.mean(np.diff(m)**2)/max(1e-8,np.var(m))
            out[i,6]=np.median(np.abs(np.diff(m)))
    return out
def xyz(ra,dec):
    a,b=np.radians(ra),np.radians(dec)
    return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]).T
def oldcat():
    rows=[]
    for c in ('lmc','smc'):
        for line in (C/(c+'_3_ident.dat')).read_text().splitlines():
            p=line.split()
            z=next(i for i,x in enumerate(p) if ':' in x)
            rows.append([p[0],coord(p[z])*15,coord(p[z+1])])
    return pd.DataFrame(rows,columns=['old','ra0','dec0']).set_index('old')
def match():
    g=catalog()
    j=oldcat()
    b=g.join(j,on='old')
    b['separation']=np.linalg.norm(xyz(g.ra,g.dec)-xyz(b.ra0,b.dec0),axis=1)*206264.806
    d,x=cKDTree(xyz(g.ra,g.dec)).query(xyz(j.ra0,j.dec0))
    h=j.assign(nearest=g.index[x],arcsec=d*206264.806)
    h.to_csv(C/'matches.csv')
    print('direct',len(b),b.old.count(),b.old.nunique(),b.separation.quantile([.5,.95,1]),'exceed',sum(b.separation>1))
    print(len(h),h.arcsec.lt(1).sum(),h.arcsec.lt(2).sum())
    b[['old','separation']].dropna().to_csv(C/'direct.csv')
if __name__=='__main__':
    match()
    for cloud in ('lmc','smc'):
        for k in ['3','4']:
            u=cloud+'_'+k
            a=pd.read_csv(C/(u+'.csv'))
            _,raw=get(u)
            v=stats(raw,a.start.values,a.n.values)
            a['kept median mad sigma range eta scatter'.split()]=v
            a.to_csv(C/(u+'_summary.csv'),index=False,float_format='%.7g')
            print(u,a.assign(valid=a.kept.gt(0),studied=a.kept.gt(1)).groupby('band')[['valid','studied','n','kept']].sum().to_string())
