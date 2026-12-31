"""Control effective period changes for both signs of published change. No phase unwrapping between arcs."""
from comparison import controls
from periods import *
def check(args):
    n,r=args
    if not (X/(n+'-I.gz')).exists():return
    t,y,s=read(n)
    k=(s<3*np.median(s)+.01)&(abs(y-np.median(y))<1.)
    t,y,s=t[k],y[k],s[k]
    w=1/(1+(s/np.median(s))**2)
    row=[n,r.rate]
    for l,h in [(7400,9000),(9600,11000)]:
        j=(t>=l)&(t<h)
        if j.sum()<50 or np.ptp(t[j])<300:return
        tt=t[j]
        d=tt-tt.mean()
        # Linear slope of a quadratic timing drift matches derivative at this effective date.
        day=tt.mean()+.5*(d@d**2)/(d@d)
        ref=r.P+r.rate*(day-r.E)/365.25
        x,err,sc,b=period(tt,y[j]-np.median(y[j]),w[j],ref,4)
        row.extend([sum(j),day,x,err,b])
    return row
if __name__=='__main__':
    with ProcessPoolExecutor(2)as pool:rows=list(pool.map(check,controls().iterrows(),chunksize=5))
    z=pd.DataFrame([r for r in rows if r],columns='name rate n1 d1 off1 se1 bound1 n2 d2 off2 se2 bound2'.split())
    z['expected']=(z.d2-z.d1)*z.rate*86400/365.25
    z['change']=z.off2-z.off1+z.expected
    z['ratio']=z.change/z.expected
    z['edge']=z[['bound1','bound2']].max(axis=1)>.85
    z.to_csv('controls_period.csv',index=False,float_format='%.9g')
    for k,a in [('all',z),('interior',z[~z.edge])]:
        for label,g in a.groupby(a.rate>0):
            print(k,label,len(g),sum(g.ratio<1),sum(g.ratio<0),g.ratio.median(),g.change.median(),g.expected.median())
