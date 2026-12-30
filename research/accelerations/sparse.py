"""Earlier-epoch check and sparse late residuals for the frozen 100 and matched comparisons."""
from forecast import *
from secondary import near
def draw():
    z=pd.read_csv(C/'unmatched.csv').set_index('name')
    z=z[z.late_n<90]
    x=pd.read_csv('priorities.csv')
    rest=z.drop(x.name)
    # Standardized closeness in observability and period, within the same Cloud.
    fields=['I','P','late_n','early_n']
    scales=np.array([.3,.2,7.,.4])
    def feat(d):return np.column_stack((d.I,np.log(d.P),d.late_n,np.log(d.early_n)))/scales
    X=feat(rest);Y=feat(x)
    used=np.zeros(len(rest),bool)
    for j,r in x.iterrows():
        yield j,0,r['name']
        match=(rest.index.str[5:8]==r['name'][5:8])&(rest.old.notna().to_numpy()==pd.notna(r.old))
        d=np.linalg.norm(X-Y[j],axis=1)
        d[~match|used]=np.inf
        ii=[i for i in np.argsort(d)[:5] if np.isfinite(d[i])]
        for k,i in enumerate(ii):
            used[i]=True
            yield j,k+1,rest.index[i]
def compare(job):
    j,k,n=job;r=catalog().loc[n]
    t,m,s=series(n);early=t<7400;late=t>=9000
    d=measure((t[early],m[early],s[early]),r)
    row=dict(rank=j+1,control=k,name=n,ra=r.ra,dec=r.dec,P=r.P,I=r.I,old=r.old,note=r.note,phase=d['sep'],early_se=d['se'],late_n=late.sum())
    if k==0:
        q=near(n,120)
        row['nearest_catalog']=q.index[0] if len(q) else None
        row['nearest_arcsec']=q.dist.min() if len(q) else np.nan
    for h,obs in [('old',series(n,'3I')),('late',(t[late],m[late],s[late]))]:
        tt,mm,ss=obs
        if len(tt)<(150 if h=='old' else 60):continue
        if h=='old' and not index.loc[n,'dist']<1:continue
        z=measure(obs,r)
        if z:
            row[h+'_gap']=z['sep'];row[h+'_se']=z['se']
            row[h+'_contrast']=(z['sep']-d['sep'])/np.sqrt(d['se']**2+z['se']**2+.003**2)
            row[h+'_center']=z['t']
    # The thin folds also admit a check without re-estimating timing. Project the
    # early profile on late flux, allowing an arbitrary baseline and nonnegative scale.
    t,m,s=t[late],m[late],s[late]
    if len(t)>=60:
        x=(t-r.E)/r.P
        Y=1-10**(-.4*(m-np.median(m)))
        w=1/(s**2+np.median(s)**2);w/=w.sum()
        Y=Y-w@Y
        f=d['loss1']*np.exp(-.5*(delta(x-d['p'])/d['wp'])**2)+d['loss2']*np.exp(-.5*(delta(x-d['q'])/d['wq'])**2)
        f-=w@f
        if w@(f*f)>1e-6:
            row['r']=np.dot(Y*w,f)/np.sqrt((w@(Y**2))*(w@(f**2)))
    return row
if __name__=='__main__':
    index=catalog().join(oldcat(),on='old')
    index['dist']=np.linalg.norm(xyz(index.ra,index.dec)-xyz(index.ra0,index.dec0),axis=1)*206264.806
    jobs=list(draw())
    with mp.get_context('fork').Pool(3)as pool:
        x=pd.DataFrame(pool.map(compare,jobs))
    for label,b in [('prior',x[x.control==0]),('control',x[x.control>0])]:
        b.dropna(axis=1,how='all').to_csv('sparse_'+label+'.csv',index=False,float_format='%.8g')
        print(label,len(b),b.r.count(),b.r.median(),b.old.count(),b.old_gap.count(),sum(abs(b.old_gap-b.phase)>=.02),sum(abs(b.old_contrast)>5),b.late_gap.count(),sum(abs(b.late_gap-b.phase)>=.02))
