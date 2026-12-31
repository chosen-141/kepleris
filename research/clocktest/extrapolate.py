"""Extrapolate Hong et al. 2024 reported times and check independent late OGLE-IV."""
from merger import *
from timing import template,measure
def reconstruct(d,r):
    c=d.cycle.values
    x=d.t.values
    oc=d.oc2 if r.years==0 else d.oc3
    z=x-oc.values
    # Prescribed Irwin delay has opposite sign convention to Hajdu.
    delay=lambda t:-wave(t,r)/86400
    def fit(y):return np.poly1d(np.polyfit(c,y,2))
    q=fit(z-delay(x))
    b=fit(x-d.oc2)
    res=(z-q(c)-delay(x))*86400
    return q,b,delay,res
def main():
    d,m=info()
    rows=[];checks=[]
    # Audit the machine-readable cycles against both O-C columns.
    g=d[d.name.str.endswith("314826")].copy()
    actual=g.t-g.oc2
    def delta(c):return (actual-(7000.7909+.7990036*c-.5*6.78e-6/365.25*.7990036*c*c))*86400
    g['before']=delta(g.cycle)
    g['candidate']=g.cycle-.5*(g.before<-32000)
    g['after']=delta(g.candidate)
    g['linear_before']=(g.t-g.oc1-7000.7918-.7990017*g.cycle)*86400
    g['linear_after']=(g.t-g.oc1-7000.7918-.7990017*g.candidate)*86400
    assert sum(g.cycle!=g.candidate)==2
    g[['t','cycle','candidate','before','after','linear_before','linear_after']].to_csv('cycle_audit.csv',index=False,float_format='%.10g')
    d['cycle']=d.cycle.astype(float)
    d.loc[g.index,'cycle']=g.candidate
    for n,r in m.iterrows():
        g=d[d.name==n]
        q,b,delay,res=reconstruct(g,r)
        checks.append([n,len(g),g.t.max(),r.years,r['dot'],2*q[2]/q[1]*365.25,q[1],q[0],np.std(res),np.max(abs(res)),np.std((g.t-g.oc2-b(g.cycle))*86400)])
        if not (X/(n+'-I.gz')).exists():continue
        t,y,s=read(n)
        a=(abs(y-np.median(y))<1.5)&(s<3*np.median(s)+.01)
        t,y,s=t[a],y[a],s[a]
        c=(t-q[0])/q[1]
        for _ in range(4):c+=(t-q(c)-delay(t))/q[1]
        p=c%1
        w=1/(1+(s/np.median(s))**2)
        y-=np.median(y)
        a=t<7400
        v=template(p[a],y[a],w[a],10)
        j=np.abs(y-np.interp(p,np.arange(4097)/4096,v))<max(.22,9*np.median(abs(y[a]-np.interp(p[a],np.arange(4097)/4096,v))))
        season=np.floor((t-9600)/365.25)
        end=(9400-q[0])/q[1]
        for h in [-1,0,1]:
            for k in sorted(set(season)):
                a=j&(season==k)
                if h>=0:a&=np.cos(2*np.pi*p)*(-1)**h>=0
                if sum(a)<18:continue
                z,scale,scatter,se=measure(p[a],y[a],s[a],w[a],v,.20)
                delta=z*q[1]*86400
                linear=delta+q[2]*np.mean((c[a]-end)**2)*86400
                only=delta+np.mean(q(c[a])+delay(t[a])-b(c[a]))*86400
                rows.append([n,h,k,t[a].mean(),sum(a),delta,se*q[1]*86400,scale,scatter,linear,only])
    a=pd.DataFrame(checks,columns='name n end years reported reconstructed P epoch rms worst quad_rms'.split())
    a.to_csv('reconstruction.csv',index=False,float_format='%.11g')
    z=pd.DataFrame(rows,columns='name half season day n residual err scale scatter tangent quadratic'.split())
    for h in [-1,0,1]:z[z.half==h].to_csv('merger_%s.csv'%('full' if h<0 else str(h)),index=False,float_format='%.8g')
    print(a[['name','reported','reconstructed','rms','worst','quad_rms']].round({'rms':1,'worst':1,'quad_rms':1}).to_string(index=False))
    test=z[z.season>=0]
    y=test[test.half==-1]
    dev=y.groupby('name')[['residual','tangent','quadratic']].agg(lambda x:np.median(abs(x)))
    print(len(dev),dev.median(),sum(dev.residual<dev.tangent))
    print(test.pivot_table(index='name',columns='half',values='residual',aggfunc='median').join(dev).round(1).sort_values('residual').to_string())
if __name__=='__main__':main()
