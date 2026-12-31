"""Per-field cluster bootstrap and a within-late-epochs check for phase recurrence."""
from timing import *
from fetch import V
from glob import glob
def main():
    q=pd.concat(map(pd.read_csv,sorted(glob('results_*.csv'))),ignore_index=True)
    source=pd.read_csv(X/'solutions.csv',index_col=0)
    a=pd.read_csv(X/'inputs.csv')
    for i in range(0,len(a),350):a.iloc[i:i+350].to_csv('input_%d.csv'%(i//350),index=False)
    assert a.name.is_unique and q.name.is_unique
    fields={l.split()[0]:l.split()[4].split('.')[0]for l in (V/'blg_ident.dat').open() if len(l.split())>=5}
    rng=np.random.default_rng(9121)
    def summary(label,d,metric=''):
        u=d[metric+'line'];v=d[metric+'orbit'];w=d[metric+'reverse']
        f=d.name.map(fields)
        assert f.notna().all()
        good=(u+v+w).notna();u,v,w,f=[x[good]for x in (u,v,w,f)]
        wins=(v<u).astype(int)
        z=wins.groupby(f).agg(['sum','size']).values
        draw=z[rng.integers(len(z),size=(10000,len(z)))].sum(axis=1)
        lo,hi=np.quantile(draw[:,0]/draw[:,1],[.025,.975])
        return [label,metric or 'late',len(z),len(u),wins.sum(),wins.mean(),lo,hi,u.median(),v.median(),w.median(),np.median(v/u),sum(v<w),sum(v<.5*u),sum(v>2*u)]
    d=q[~q.extra]
    rows=[summary(label,g,metric)for label,g in [('A',d[d.group=='A']),('B',d[d.group=='B']),('both',d),('parabola',q[q.extra])]for metric in ['train_','mid_','','rms_']]
    for label,g in [('precise',d[d.sP2/d.P2<.05]),('uncertain',d[d.sP2/d.P2>=.05]),('short',d[d.P2<800]),('long',d[d.P2>=800])]:
        rows.append(summary(label,g))
    for h in [2,4,6]:
        if Path('order%d.csv'%h).exists():
            k=pd.read_csv('order%d.csv'%h)
            rows.append(summary('harmonic_%d'%h,k[k.name.isin(source[source.drift.isna()].index)]))
    check=[]
    for n in d.name:
        r=source.loc[n]
        a=pd.read_csv(X/(n+'.timing'))
        a=a[a.start>=7400]
        t=a.day.values
        y=a.observed.values
        p=a.pred.values
        w=1/np.hypot(a.error.values,a.error.median())
        Z=np.column_stack([np.ones(len(t)),(t-8900)/1000])
        Q=np.linalg.qr(w[:,None]*Z)[0]
        def clean(x):
            z=x*w[:,None]
            return z-Q@(Q.T@z)
        o=clean(y[:,None])[:,0];m=clean(p[:,None])[:,0]
        controls=clean(wave(t[:,None]+np.arange(1,100)[None,:]*r.P2/100,r))
        rms=np.linalg.norm
        ratio=rms(o-m)/rms(o)
        check.append([n,fields[n],len(t),o@m/rms(o)/rms(m),o@m/(m@m),ratio,sum(rms(o[:,None]-controls,axis=0)<=rms(o-m))])
    b=pd.DataFrame(check,columns='name field later corr scale error_ratio offsets_better'.split())
    b.to_csv('recurrence.csv',index=False,float_format='%.7g')
    s=pd.DataFrame(rows,columns='panel metric fields N wins fraction lo hi line orbit reverse paired_ratio vs_reverse halved doubled'.split())
    s.to_csv('ensemble.csv',index=False,float_format='%.8g')
    print(s.round(3).to_string(index=False))
    for l,g in b.join(d.set_index('name').group,on='name').groupby('group'):
        print(l,len(g),(g.corr if False else g['corr']).median(),(g.error_ratio<1).sum(),(g.offsets_better<5).sum(),(g.offsets_better==0).sum(),g.scale.median())
if __name__=='__main__':main()
