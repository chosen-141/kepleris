"""Match residual frequencies to known OGLE neighbours and measure mutual leakage."""
from driftsearch import W,cat,pd,np
from stars import curve,V
from scipy.spatial import cKDTree
from second import harmonics
def xyz(ra,dec):
    a,b=np.deg2rad(ra),np.deg2rad(dec)
    return np.column_stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
def coords():
    p=W/'gd_coord.csv'
    if not p.exists():
        d=pd.read_csv(V/'gd_ident.dat',sep=r'\s+',header=None,usecols=[0,2,3],names=['name','ra','dec'])
        def ang(x):
            z=x.str.split(':',expand=True).astype(float)
            return z[0]+np.where(x.str.startswith('-'),-1,1)*(z[1]/60+z[2]/3600)
        d.ra=15*ang(d.ra);d.dec=ang(d.dec);d.to_csv(p,index=False)
    return pd.read_csv(p,index_col=0).join(cat('gd'))
def evaluate(n,b,f):
    t,m,e=curve(n,4)
    if len(t)<30:return len(t),np.nan,np.nan,np.nan
    f1,f2=1/b.loc[n,'P'],f
    w=1/np.hypot(e,np.median(e))
    # Orthogonalize a template at the other binary's period against the target.
    x=harmonics(t,f1,10);x=np.column_stack([np.ones(len(t)),x])
    h=harmonics(t,f2,6)
    def solve(Z):
        beta=np.linalg.lstsq(Z*w[:,None],m*w,rcond=None)[0]
        return np.std(m-Z@beta),beta
    s0,_=solve(x)
    s,beta=solve(np.column_stack([x,h]))
    return len(t),s0,s,np.linalg.norm(beta[[-11,-5]])
def run():
    b=coords()
    X=xyz(b.ra,b.dec)
    tree=cKDTree(X);rows=[];examples=[]
    a=pd.read_csv(W/'verified.csv',index_col=0)
    for n,r in a.iterrows():
        ix=b.index.get_loc(n);ids=tree.query_ball_point(X[ix],30./206264.806)
        ids.remove(ix)
        if not ids:continue
        src=b.iloc[ids];dist=np.linalg.norm(X[ids]-X[ix],axis=1)*206264.806
        for j,d in enumerate(dist):
            other=src.iloc[j];f=r.f
            if not np.isfinite(other.P):continue
            freqs=np.arange(1,9)/other.P
            K=np.arange(-4,5)
            z=abs(f-abs(freqs[:,None]+K*1.002738))
            h,k=np.unravel_index(z.argmin(),z.shape)
            rot=abs(f-2/other.P)
            rows.append([n,other.name,d,r.P,other.P,f,h+1,K[k],z.min(),rot,r['rank'],r.remark])
            if d<5:
                for m,u in [(n,other.name),(other.name,n)]:
                    if (m,u) in [tuple(v[:2]) for v in examples]:continue
                    examples.append([m,u,d,*evaluate(m,b,1/b.loc[u,'P'])])
    d=pd.DataFrame(rows,columns='name neighbour arcsec P P2 f harmonic daily error delta2 rank remark'.split()).sort_values('arcsec')
    d.to_csv('matches.csv',index=False,float_format='%.10g')
    ex=pd.DataFrame(examples,columns='name neighbour arcsec n single_rms both_rms other_amp'.split())
    ex.to_csv('overlap.csv',index=False,float_format='%.9g')
    print(d.head(14).round(5).to_string(index=False))
    print(ex.head(12).round(5).to_string(index=False))
if __name__=='__main__':run()
