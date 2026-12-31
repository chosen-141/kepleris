"""Refit two independent period stretches after deleting each observing season."""
from validate import *
from periods import period
from concurrent.futures import ProcessPoolExecutor
def sub(job):
    n,P=job
    rows=[]
    t,y,s=read(n)
    ok=(s<3*np.median(s)+.01)&(abs(y-np.median(y))<1.)
    t,y,s=t[ok],y[ok],s[ok]
    w=1/(1+(s/np.median(s))**2)
    groups=np.floor((t-9600)/365.25)
    for k,(u,v)in enumerate([(7400,9000),(9600,11000)]):
        a=(t>=u)&(t<v)
        for j in sorted(set(groups[a])):
            b=a&(groups!=j)
            if b.sum()<50 or np.ptp(t[b])<200:continue
            x,se,sc,bd=period(t[b],y[b]-np.median(y[b]),w[b],P,5)
            rows.append([n,k,j,sum(b),x,se,bd])
    return rows
if __name__=='__main__':
    ids=pd.read_csv('deep.csv').name
    jobs=[(n,P) for n,P,clock in models() if n in set(ids)]
    with ProcessPoolExecutor(2)as pool:r=[x for y in pool.map(sub,jobs) for x in y]
    d=pd.DataFrame(r,columns='name arc omitted n observed se bound'.split())
    d.to_csv('leave.csv',index=False,float_format='%.9g')
    for n,g in d.groupby('name'):
        a=g[g.arc==0].observed.values;b=g[g.arc==1].observed.values
        if len(a)*len(b): print(n,len(a),len(b),np.min(b)-np.max(a),np.max(b)-np.min(a),g.bound.max())
