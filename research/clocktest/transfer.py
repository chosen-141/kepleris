"""Sector-level checks and charts, including correlated groups and rejected products."""
from figures import *
def run():
    first=load('initial_south')
    q=load('all_tess');q=q[q.aperture==0].copy()
    q['key']=['G'+r.name[-5:]+'-s'+str(r.sector)+'.fits' for r in q.itertuples()]
    a=load('southern')
    a=a[a.file.str.endswith('.fits')].copy()
    a['used']=a.file.isin(q.key)
    a['initial']=a.file.isin(first.file)
    a['reason']=np.where(a.used,'used','pixel or cadence filter')
    a[['file','used','initial','reason']].to_csv('selection.csv',index=False)
    print(a[~a.used].file.tolist())
    d=load('second_tess').query('aperture==0').copy()
    d['gain']=d.cycle-d[['line','quad']].max(axis=1)
    d['year']=np.floor((d.day-1544.5)/365.25)+2000
    t=d.groupby(['name','year']).agg(n=('sector','size'),median_gain=('gain','median'),mean_gain=('gain','mean'),wins=('gain',lambda v:sum(v>0)))
    t.to_csv('years.csv',float_format='%.9g')
    print(t)
    for ax,(n,g)in zip(panels(),sorted(d.groupby('name'),reverse=True)):
        g=g.sort_values('sector')
        ax.axhline(0,color=navy,lw=1)
        ax.bar(g.sector,g.gain*100,width=1.45,color=np.where(g.gain>0,green,rust))
        ax.set(title=n+'    /    %d of %d'%(sum(g.gain>0),len(g)),xlabel='Additional TESS sector',ylabel='Correlation gain × 100')
    save('transfer')
    y=load('velocity')
    for ax,n in zip(panels(),['20642','05057']):
        g=y[y.name.str.endswith(n)]
        t=np.arange(2027,2035)
        z=g[list(map(str,t))].values
        ax.fill_between(t,z.min(0),z.max(0),color='#cfe6e2')
        ax.plot(t,np.median(z,axis=0),'o-',color=green)
        ax.axhline(0,color=navy,lw=1)
        ax.set(title='LMC-'+n+'    /    Conditional velocities',xlabel='15 January',ylabel='Relative velocity (km/s)')
        ax.set_xticks(t[::2])
    save('speeds')
if __name__=='__main__':run()
