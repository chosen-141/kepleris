"""Evaluate the time and cross-field test described in FORECAST.md."""
from common import *
def evaluate():
    a=pd.read_csv(C/'front.csv')
    a['cloud']=a.name.str[5:8]
    b=a.dropna(subset=['late'])
    tr=b[b.cloud=='LMC']
    grid=np.arange(201)/100.
    k0=grid[np.argmin(np.mean(abs(tr.late.to_numpy()[:,None]-tr.sep4.to_numpy()[:,None]-grid*tr.step.to_numpy()[:,None]),axis=0))]
    rng=np.random.default_rng(19744)
    rows=[]
    for label,g in [('all',b),*list(b.groupby('cloud'))]:
        x=g.late.to_numpy()-g.sep4.to_numpy()
        u=g.step.to_numpy()
        cells=np.column_stack([np.floor(g.ra*np.cos(np.radians(g.dec.median()))*2),np.floor(g.dec*2),g.cloud=='SMC'])
        block=np.unique(cells,axis=0,return_inverse=True)[1]
        for key,k in [('constant',0.),('half',.5),('unit',1.),('LMCgrid',k0)]:
            err=abs(x-k*u);improvement=abs(x)-err
            row=dict(sample=label,model=key,k=k,targets=len(g),cells=len(set(block)),mean=err.mean(),median=np.median(err),wins=sum(improvement>0),gain=improvement.mean())
            for name,j in [('stars',np.arange(len(g))),('regions',block)]:
                m=np.bincount(j,improvement);n=np.bincount(j)
                draws=rng.integers(0,len(m),size=(8192,len(m)))
                r=m[draws].sum(1)/n[draws].sum(1)
                row[name+'_lo'],row[name+'_hi']=np.quantile(r,[.025,.975])
            rows.append(row)
    z=pd.DataFrame(rows)
    z.to_csv('scores.csv',index=False,float_format='%.9g')
    print(z.round(5).to_string(index=False))
    for i,d in a.groupby('cloud'):
        d.to_csv('forecast_'+i+'.csv',index=False,float_format='%.9g')
if __name__=='__main__':evaluate()
