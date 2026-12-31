from galaxy import *
from timing import solve
from detest import sectors
def run(holdout=False):
    a=pd.read_csv('gdsplit.csv',index_col=0);rows=[];stats=[]
    rows_to_test=a.iloc[16:] if holdout else a[~a.index.duplicated()].head(16)
    for r in rows_to_test.itertuples():
        n=r.Index
        for f in sorted(V.glob('G'+n[-6:]+'-s*.summary')):
            stats.append([n,f.stem,*map(float,f.read_text().split(',')),f.with_suffix('.npz').exists()])
        tables=[]
        for j,d in sectors(n):
            t=d['t']
            tables.append(np.column_stack([t,((t-r.E)/r.P)%1,d['Y'],np.tile(1/d['s']**2,(len(t),1))]))
        if not tables:continue
        d=np.vstack(tables);t=d[:,0]
        for key,k in [('early',t<9450),('mid',(t>=9450)&(t<10457)),('late',t>=10457)]:
            if sum(k)<600:continue
            for ap,shape in [(0,2),(0,3),(1,2),(3,2)]:
                u=d[k];weights=u[:,6+ap]
                z=solve(n,u[:,0],u[:,1],u[:,1],u[:,2+ap],weights,form=shape,anchor=r.qb)[0]
                g=z['bound']==0 and z['se']<.008 and min(z['d1']/z['err1'],z['d2']/z['err2'])>5
                rows.append(dict(name=n,key=key,time=np.average(t[k],weights=weights),ap=ap,shape=shape,n=sum(k),good=g,**z))
    p=pd.DataFrame(rows)
    p.to_csv('reserved_time.csv' if holdout else 'gdtime.csv',index=False,float_format='%.8g')
    pd.DataFrame(stats,columns='name id n center field err usable'.split()).to_csv('reserved_quality.csv' if holdout else 'gquality.csv',index=False)
    z=p[(p.ap==0)&(p['shape']==2)&p.good]
    print(z.pivot(index='name',columns='key',values='gap').join(a[~a.index.duplicated()][['P','sepa','sepb']]).round(4).to_string())
if __name__=='__main__':run()
