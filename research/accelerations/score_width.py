"""Evaluate the pre-specified width direction test and sensitivity checks."""
from common import *
def run():
    a=pd.read_csv(C/'width.csv');a=a[~a.reversal]
    rng=np.random.default_rng(637343)
    a['cloud']=a.name.str[5:8]
    cells=pd.DataFrame(dict(c=a.cloud,u=np.floor(a.ra*np.cos(np.radians(a.groupby('cloud').dec.transform('median')))*2),v=np.floor(a.dec*2)))
    a['region']=cells.groupby(['c','u','v']).ngroup()
    rows=[]
    for col in ['w','alt']:
        for ref in ['sep3','early']:
            y=a[a[col].notna()].copy()
            y['success']=np.sign(y[col])==-np.sign(y.late-y[ref])
            for label,b in [('all',y),*list(y.groupby('cloud')),('P<2',y[y.P<2]),('P>=2',y[y.P>=2]),('I<18',y[y.I<18]),('I>=18',y[y.I>=18])]:
                for level,g in [('large',b[abs(b[col])>=.04]),('small',b[abs(b[col])<.04]),('all',b)]:
                    if not len(g):continue
                    t=g.groupby('region').success.agg(['sum','size'])
                    i=rng.integers(0,len(t),size=(4096,len(t)))
                    p=t['sum'].to_numpy()[i].sum(axis=1)/t['size'].to_numpy()[i].sum(axis=1)
                    j=np.quantile(p,[.025,.975])
                    rows.append(dict(sample=label,width=col,from_epoch=ref,cut=level,n=len(g),cells=len(t),hits=g.success.sum(),fraction=g.success.mean(),lo=j[0],hi=j[1],positive_width=sum(g[col]>0),positive_change=sum(g.late>g[ref]),median_change=abs(g.late-g[ref]).median()))
    r=pd.DataFrame(rows);r.to_csv('directions.csv',index=False,float_format='%.8g')
    print(r[((r['sample']=='all')|((r.width=='w')&(r.from_epoch=='sep3')))&(r.cut=='large')].round(4).to_string(index=False))
if __name__=='__main__':run()
