"""Assess the leverage of individual visits and groups on the 14013 prediction advantage."""
from orbit14013 import *
def run():
    t,y,s,h=data()
    R=catalog().loc[NAME]
    x=(t-6000)/365.25;phase=((t-R.E)/R.P)%1
    variants={};a=pd.read_csv('orbit14013.csv')
    for _,r in a[a.omit==-2].iterrows():
        z=r['a b e_or_q0 omega_or_slope U sigma1 sigma2 depth1 depth2 baseline3 baseline4'.split()].values.astype(float)
        model={'parallel':'fixed','two_lines':'linear'}.get(r.label,'orbit')
        variants[r.label]=profiles(t,z,model,3 if r.label=='cubic_shape' else 2,r.label!='fixed_width')
    b=pd.read_csv('flex.csv')
    for _,r in b[(b.group=='late')&(b.outside==0)].iterrows():
        z=np.fromstring(r.coefficients,sep=' ')
        n=r.degree+1
        u=np.polyval(z[:n],x);v=np.polyval(z[n:2*n],x)
        variants['poly'+str(r.degree)+'_k'+str(r.k)]=z[-4]*np.exp(-.5*abs(delta(phase-u)/z[-6])**r.k)+z[-3]*np.exp(-.5*abs(delta(phase-v)/z[-5])**r.k)
    base=variants['eccentric']
    rows=[];rng=np.random.default_rng(91886)
    for label,mask in [('late',(t>=9000)&(h==1)),('V',h==2)]:
        for cut in [0.,.14]:
            j=mask&(abs(delta(phase))>cut)
            b=y[j]-base[j]
            for days in [0,15,60]:
                groups=np.unique((t[j]//days).astype(int),return_inverse=True)[1] if days else np.arange(sum(j))
                ng=groups.max()+1
                n=np.bincount(groups)
                mat=rng.multinomial(ng,np.ones(ng)/ng,size=8192)
                def variances(r):
                    u=np.bincount(groups,r)
                    v=np.bincount(groups,r*r)
                    loo=(v.sum()-v)/(n.sum()-n)-((u.sum()-u)/(n.sum()-n))**2
                    boots=(mat@v)/(mat@n)-((mat@u)/(mat@n))**2
                    return np.sqrt(np.maximum(0.,loo)),np.sqrt(np.maximum(0.,boots))
                l0,b0=variances(b)
                for tag,p in variants.items():
                    if tag=='eccentric':continue
                    u=y[j]-p[j];l,f=variances(u)
                    rows.append(dict(group=label,cut=cut,days=days,alternative=tag,n=sum(j),groups=ng,rms=np.std(b),competitor=np.std(u),wins=sum(l0<l),worst_gain=min(l-l0),boot_wins=sum(b0<f),lo=np.quantile(f-b0,.025),hi=np.quantile(f-b0,.975)))
    a=pd.DataFrame(rows)
    a.to_csv('leverage.csv',index=False,float_format='%.9g')
    print(a.query('group=="late" and cut==.14 and alternative in ["poly3_k2","poly3_k3","two_lines"]').round(5).to_string(index=False))
if __name__=='__main__':run()
