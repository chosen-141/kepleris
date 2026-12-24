"""Re-run the entire folding search with a common random flux sign per quarter.

Only the two strongest positive event ratios. The null assumes quarter-level
sign symmetry. This is an exploratory check, not a planet probability.
"""
from search import *
root=Path(sys.argv[1])
df=pd.read_csv(out/'peaks.csv')
systems=pd.read_csv(out/'systems.csv')
d=pd.read_csv(root/'koi.csv',low_memory=False)
ids=df[df.sign==1].nlargest(2,'ratio').kic.to_list()
results=[]
for k in ids:
    rng=np.random.default_rng(k)
    files=[root/fn for fn in systems.file if int(fn[4:13])==k]
    tt,yy,aa,qq,sigma=clean(files,d[d.kepid==k])
    qu,qi=np.unique(qq,return_inverse=True)
    for i in range(16):
        signs=rng.choice([-1,1],size=len(qu))
        name=root/f'{k}_{i}.shuffled'
        if not name.exists():
            rr=run(root,k,files,d[d.kepid==k],root/'fold.so',(tt,yy*signs[qi],aa*signs[qi],qq,sigma))
            rr.to_csv(name,index=False)
        else:rr=pd.read_csv(name)
        for sign,g in rr.groupby('sign'):
            b=g.loc[g.ratio.idxmax()]
            results.append([k,i,sign,''.join('+' if p>0 else '-' for p in signs),b.ratio,b.period,g.score.max()])
        print(k,i,flush=True)
    pd.DataFrame(results,columns='kic draw direction signs max_ratio period max_score'.split()).to_csv(out/'shuffle.csv',index=False,float_format='%.8g')
