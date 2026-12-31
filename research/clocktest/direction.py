"""Sign test using independent season coefficients. Preserve wrap-ambiguous cases."""
from comparison import *
from validate import getop,arg
from scipy.stats import binomtest
def one(n,r):
    t,y,s=read(n)
    a=(abs(y-np.median(y))<1.)&(s<3*np.median(s)+.01)
    t,y,s=t[a],y[a],s[a]
    c=(t-r.E)/r.P
    for _ in range(3):c=(t-r.E)/r.P-.5*r.rate/365.25*c*c
    p=c%1
    y-=np.median(y)
    w=1/(1+(s/np.median(s))**2)
    groups=np.floor((t-9600)/365.25)
    early=t<7400;late=t>=9600
    if min(sum(early),sum(late))<50:return
    D,L=getop(p[early],w[early])
    beta=L@y[early];ref=arg(beta)
    # Refit an offset and a scale on the early curve via its first four harmonics.
    from timing import measure,template
    v=template(p[early],y[early],w[early],8)
    z,b,sc,se=measure(p[late],y[late],s[late],w[late],v,.24999)
    data=[]
    for k in sorted(set(groups)):
        a=groups==k
        if a.sum()<22:continue
        D,L=getop(p[a],w[a])
        q=L@y[a];amp=np.hypot(q[2],q[6])
        u=y[a]-D@q
        g=(q[2]*L[6]-q[6]*L[2])/(4*np.pi*amp**2)
        se=max(np.linalg.norm(g*u),np.linalg.norm(g*s[a]))
        if amp<.02 or se>.035:continue
        data.append([np.mean(t[a]),((arg(q)-ref+.25)%.5-.25),se])
    if not data:return
    t,phase,se=np.array(data).T
    a=t<7400;b=t>=9600
    if sum(a)<3 or sum(b)<2:return
    x=np.unwrap(phase,period=.5)
    x=x-np.median(x[a])
    gap=np.max(abs(np.diff(x)))
    jump=np.median(x[b])
    expected=.5*r.rate/365.25*((t[b]-7400)/r.P)**2
    direct=np.median(phase[b])
    return [n,r.rate,r.P,sum(a),sum(b),gap,jump,direct,z,jump*r.P*86400,np.median(expected),np.median(abs(x[b])),np.median(abs(x[b]+expected)),gap<.18 and max(abs(x[a]))<.12]
def main():
    rows=[]
    for n,r in controls().iterrows():
        if (X/(n+'-I.gz')).exists():
            a=one(n,r)
            if a:rows.append(a)
    d=pd.DataFrame(rows,columns='name rate P early late gap unwrap wrapped shape delay curvature continuing steady clean'.split())
    d.to_csv('direction.csv',index=False,float_format='%.9g')
    for k,a in [('all',d),('clean',d[d.clean]),('strict',d[d.clean&(d.gap<.10)])]:
        for label,g in a.groupby(a.rate>0):
            count=(g.unwrap*g.rate<0).sum()
            print(k,label,len(g),count,(g.wrapped*g.rate<0).sum(),(g['shape']*g.rate<0).sum(),(g.steady<g.continuing).sum(),round(g.delay.median()),round((-g.unwrap/g.curvature).median(),3))
if __name__=='__main__':main()
